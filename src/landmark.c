#include "landmark.h"
#include <time.h>

#define FWD_INDEX(index, w, lid) ((w) * (index)->k + (lid))
#define REV_INDEX(index, w, v)   ((w) * (index)->num_nodes + (v))

static double elapsed_sec(clock_t t0, clock_t t1) {
    return (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
}

/* 简单本地伪随机，避免污染全局 rand() 状态 */
static unsigned int next_rand_u32(unsigned int *state) {
    *state = (*state * 1103515245u + 12345u);
    return *state;
}

static int choose_random_landmarks(
    const Dataset *data,
    int k,
    unsigned int seed,
    int *out_landmark_nodes
) {
    int num_nodes;
    int *candidates = NULL;
    int cand_count = 0;
    int v, i;
    unsigned int state;

    if (data == NULL || out_landmark_nodes == NULL || k <= 0) {
        return -1;
    }

    num_nodes = data->graph.max_user_id + 1;
    if (num_nodes <= 0) {
        return -1;
    }

    candidates = (int *)malloc(sizeof(int) * num_nodes);
    if (candidates == NULL) {
        return -1;
    }

    for (v = 0; v < num_nodes; v++) {
        int out_deg = data->graph.out_start[v + 1] - data->graph.out_start[v];
        int in_deg = data->graph.in_start[v + 1] - data->graph.in_start[v];
        if (out_deg > 0 || in_deg > 0) {
            candidates[cand_count++] = v;
        }
    }

    if (cand_count == 0) {
        for (v = 0; v < num_nodes; v++) {
            candidates[cand_count++] = v;
        }
    }

    if (k > cand_count) {
        k = cand_count;
    }
    if (k <= 0) {
        free(candidates);
        return -1;
    }

    state = seed;
    for (i = cand_count - 1; i > 0; i--) {
        unsigned int r = next_rand_u32(&state);
        int j = (int)(r % (unsigned int)(i + 1));
        int tmp = candidates[i];
        candidates[i] = candidates[j];
        candidates[j] = tmp;
    }

    for (i = 0; i < k; i++) {
        out_landmark_nodes[i] = candidates[i];
    }

    free(candidates);
    return k;
}

static int bfs_forward_live_graph(
    const Dataset *data,
    const SamplingResult *sampling,
    int w,
    int source,
    unsigned char *visited,
    int *queue
) {
    int head = 0, tail = 0;

    memset(visited, 0, sizeof(unsigned char) * (data->graph.max_user_id + 1));

    visited[source] = 1;
    queue[tail++] = source;

    while (head < tail) {
        int u = queue[head++];
        int p;

        for (p = data->graph.out_start[u]; p < data->graph.out_start[u + 1]; p++) {
            int edge_id = data->graph.out_edge_id[p];
            int v = data->graph.out_dst[p];

            if (!sampling->live_mask[w][edge_id]) {
                continue;
            }

            if (!visited[v]) {
                visited[v] = 1;
                queue[tail++] = v;
            }
        }
    }

    return tail; /* 返回 visited 节点数，同时 queue[0..tail-1] 就是节点列表 */
}

static int bfs_reverse_live_graph(
    const Dataset *data,
    const SamplingResult *sampling,
    int w,
    int target,
    unsigned char *visited,
    int *queue
) {
    int head = 0, tail = 0;

    memset(visited, 0, sizeof(unsigned char) * (data->graph.max_user_id + 1));

    visited[target] = 1;
    queue[tail++] = target;

    while (head < tail) {
        int u = queue[head++];
        int p;

        for (p = data->graph.in_start[u]; p < data->graph.in_start[u + 1]; p++) {
            int edge_id = data->graph.in_edge_id[p];
            int pred = data->graph.in_src[p];

            if (!sampling->live_mask[w][edge_id]) {
                continue;
            }

            if (!visited[pred]) {
                visited[pred] = 1;
                queue[tail++] = pred;
            }
        }
    }

    return tail;
}

static int alloc_query_scratch(LandmarkIndex *index) {
    index->stamp = 1;

    index->landmark_seen = (unsigned int *)calloc(index->k, sizeof(unsigned int));
    index->node_seen = (unsigned int *)calloc(index->num_nodes, sizeof(unsigned int));
    index->group_seen = (unsigned int *)calloc(index->num_groups, sizeof(unsigned int));

    index->chosen_landmarks = (int *)malloc(sizeof(int) * index->k);
    index->touched_nodes = (int *)malloc(sizeof(int) * index->num_nodes);
    index->touched_groups = (int *)malloc(sizeof(int) * index->num_groups);
    index->delta_count = (int *)malloc(sizeof(int) * index->num_groups);

    if (index->landmark_seen == NULL || index->node_seen == NULL || index->group_seen == NULL ||
        index->chosen_landmarks == NULL || index->touched_nodes == NULL ||
        index->touched_groups == NULL || index->delta_count == NULL) {
        return -1;
    }

    return 0;
}

int build_landmark_index(
    const Dataset *data,
    const SamplingResult *sampling,
    const LandmarkConfig *config,
    LandmarkIndex *index,
    TimingStats *timing
) {
    int actual_k;
    int num_nodes;
    int num_groups;
    int W;
    int w, lid, v;
    int *fwd_count = NULL;
    int *rev_count = NULL;
    int *fwd_cursor = NULL;
    int *rev_cursor = NULL;
    unsigned char *visited = NULL;
    int *queue = NULL;
    clock_t t0, t1;

    if (data == NULL || sampling == NULL || config == NULL || index == NULL) {
        return -1;
    }

    memset(index, 0, sizeof(LandmarkIndex));

    if (!config->enabled) {
        return 0;
    }

    num_nodes = data->graph.max_user_id + 1;
    num_groups = data->groups.num_groups;
    W = sampling->W;

    if (num_nodes <= 0 || num_groups <= 0 || W <= 0 || config->k <= 0) {
        return -1;
    }

    t0 = clock();

    index->W = W;
    index->num_nodes = num_nodes;
    index->num_groups = num_groups;
    index->k = config->k;

    index->landmark_nodes = (int *)malloc(sizeof(int) * index->k);
    index->node_to_landmark_id = (int *)malloc(sizeof(int) * num_nodes);
    if (index->landmark_nodes == NULL || index->node_to_landmark_id == NULL) {
        free_landmark_index(index);
        return -1;
    }

    for (v = 0; v < num_nodes; v++) {
        index->node_to_landmark_id[v] = -1;
    }

    {
        clock_t ts0, ts1;
        ts0 = clock();
        actual_k = choose_random_landmarks(data, index->k, config->seed, index->landmark_nodes);
        ts1 = clock();
        if (timing != NULL) {
            timing->landmark_select_sec += elapsed_sec(ts0, ts1);
        }

        if (actual_k <= 0) {
            free_landmark_index(index);
            return -1;
        }

        index->k = actual_k;

        for (lid = 0; lid < index->k; lid++) {
            index->node_to_landmark_id[index->landmark_nodes[lid]] = lid;
        }
    }

    visited = (unsigned char *)malloc(sizeof(unsigned char) * num_nodes);
    queue = (int *)malloc(sizeof(int) * num_nodes);
    if (visited == NULL || queue == NULL) {
        free(visited);
        free(queue);
        free_landmark_index(index);
        return -1;
    }

    /* -------- 第一遍：计数 -------- */
    fwd_count = (int *)calloc(W * index->k, sizeof(int));
    rev_count = (int *)calloc(W * num_nodes, sizeof(int));
    if (fwd_count == NULL || rev_count == NULL) {
        free(visited);
        free(queue);
        free(fwd_count);
        free(rev_count);
        free_landmark_index(index);
        return -1;
    }

    {
        clock_t tf0, tf1;
        tf0 = clock();

        for (w = 0; w < W; w++) {
            for (lid = 0; lid < index->k; lid++) {
                int lm_node = index->landmark_nodes[lid];
                int cnt = bfs_forward_live_graph(data, sampling, w, lm_node, visited, queue);
                fwd_count[FWD_INDEX(index, w, lid)] = cnt;
            }
        }

        tf1 = clock();
        if (timing != NULL) {
            timing->landmark_forward_reach_sec += elapsed_sec(tf0, tf1);
        }
    }

    {
        clock_t tr0, tr1;
        tr0 = clock();

        for (w = 0; w < W; w++) {
            for (lid = 0; lid < index->k; lid++) {
                int lm_node = index->landmark_nodes[lid];
                int cnt = bfs_reverse_live_graph(data, sampling, w, lm_node, visited, queue);
                int i;
                for (i = 0; i < cnt; i++) {
                    int u = queue[i];
                    rev_count[REV_INDEX(index, w, u)]++;
                }
            }
        }

        tr1 = clock();
        if (timing != NULL) {
            timing->landmark_reverse_reach_sec += elapsed_sec(tr0, tr1);
        }
    }

    /* prefix sum -> offsets */
    index->fwd_offset = (int *)malloc(sizeof(int) * (W * index->k + 1));
    index->rev_offset = (int *)malloc(sizeof(int) * (W * num_nodes + 1));
    if (index->fwd_offset == NULL || index->rev_offset == NULL) {
        free(visited);
        free(queue);
        free(fwd_count);
        free(rev_count);
        free_landmark_index(index);
        return -1;
    }

    index->fwd_offset[0] = 0;
    for (v = 0; v < W * index->k; v++) {
        index->fwd_offset[v + 1] = index->fwd_offset[v] + fwd_count[v];
    }

    index->rev_offset[0] = 0;
    for (v = 0; v < W * num_nodes; v++) {
        index->rev_offset[v + 1] = index->rev_offset[v] + rev_count[v];
    }

    index->fwd_nodes = (int *)malloc(sizeof(int) * index->fwd_offset[W * index->k]);
    index->rev_landmarks = (int *)malloc(sizeof(int) * index->rev_offset[W * num_nodes]);
    if ((index->fwd_offset[W * index->k] > 0 && index->fwd_nodes == NULL) ||
        (index->rev_offset[W * num_nodes] > 0 && index->rev_landmarks == NULL)) {
        free(visited);
        free(queue);
        free(fwd_count);
        free(rev_count);
        free_landmark_index(index);
        return -1;
    }

    fwd_cursor = (int *)malloc(sizeof(int) * (W * index->k));
    rev_cursor = (int *)malloc(sizeof(int) * (W * num_nodes));
    if (fwd_cursor == NULL || rev_cursor == NULL) {
        free(visited);
        free(queue);
        free(fwd_count);
        free(rev_count);
        free(fwd_cursor);
        free(rev_cursor);
        free_landmark_index(index);
        return -1;
    }

    for (v = 0; v < W * index->k; v++) {
        fwd_cursor[v] = index->fwd_offset[v];
    }
    for (v = 0; v < W * num_nodes; v++) {
        rev_cursor[v] = index->rev_offset[v];
    }

    /* -------- 第二遍：填值 -------- */
    for (w = 0; w < W; w++) {
        for (lid = 0; lid < index->k; lid++) {
            int lm_node = index->landmark_nodes[lid];
            int cnt = bfs_forward_live_graph(data, sampling, w, lm_node, visited, queue);
            int base_idx = FWD_INDEX(index, w, lid);
            int i;

            for (i = 0; i < cnt; i++) {
                index->fwd_nodes[fwd_cursor[base_idx]++] = queue[i];
            }
        }
    }

    for (w = 0; w < W; w++) {
        for (lid = 0; lid < index->k; lid++) {
            int lm_node = index->landmark_nodes[lid];
            int cnt = bfs_reverse_live_graph(data, sampling, w, lm_node, visited, queue);
            int i;

            for (i = 0; i < cnt; i++) {
                int u = queue[i];
                int idx = REV_INDEX(index, w, u);
                index->rev_landmarks[rev_cursor[idx]++] = lid;
            }
        }
    }

    if (alloc_query_scratch(index) != 0) {
        free(visited);
        free(queue);
        free(fwd_count);
        free(rev_count);
        free(fwd_cursor);
        free(rev_cursor);
        free_landmark_index(index);
        return -1;
    }

    free(visited);
    free(queue);
    free(fwd_count);
    free(rev_count);
    free(fwd_cursor);
    free(rev_cursor);

    t1 = clock();
    if (timing != NULL) {
        timing->landmark_build_sec += elapsed_sec(t0, t1);
    }

    return 0;
}

void free_landmark_index(LandmarkIndex *index) {
    if (index == NULL) return;

    free(index->landmark_nodes);
    free(index->node_to_landmark_id);

    free(index->fwd_offset);
    free(index->fwd_nodes);

    free(index->rev_offset);
    free(index->rev_landmarks);

    free(index->landmark_seen);
    free(index->node_seen);
    free(index->group_seen);

    free(index->chosen_landmarks);
    free(index->touched_nodes);
    free(index->touched_groups);
    free(index->delta_count);

    memset(index, 0, sizeof(LandmarkIndex));
}

void print_landmark_summary(
    const LandmarkIndex *index,
    int max_landmarks_to_print
) {
    int i;
    int limit;

    if (index == NULL) return;

    printf("=== Landmark Summary ===\n");
    printf("W: %d\n", index->W);
    printf("num_nodes: %d\n", index->num_nodes);
    printf("k: %d\n", index->k);
    printf("fwd_total: %d\n", (index->fwd_offset ? index->fwd_offset[index->W * index->k] : 0));
    printf("rev_total: %d\n", (index->rev_offset ? index->rev_offset[index->W * index->num_nodes] : 0));

    limit = index->k;
    if (max_landmarks_to_print < limit) {
        limit = max_landmarks_to_print;
    }

    for (i = 0; i < limit; i++) {
        printf("  landmark[%d] = user %d\n", i, index->landmark_nodes[i]);
    }
}