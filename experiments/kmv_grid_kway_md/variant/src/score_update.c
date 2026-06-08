#include "score_update.h"
#include "promotion.h"
#include "kmv_profile.h"
#include "kmv_grid.h"
#include <math.h>
#include <string.h>
#include <time.h>

static double elapsed_sec(clock_t t0, clock_t t1) {
    return (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
}

static unsigned int kmv_mix32(unsigned int x) {
    x ^= x >> 16;
    x *= 0x7feb352du;
    x ^= x >> 15;
    x *= 0x846ca68bu;
    x ^= x >> 16;
    return x;
}

static const uint32_t *g_kmv_priority_cache = NULL;
static int g_kmv_priority_count = 0;

static unsigned int kmv_priority_value(uint16_t x) {
    if (g_kmv_priority_cache != NULL && (int)x < g_kmv_priority_count) {
        return g_kmv_priority_cache[x];
    }
    return kmv_mix32(x);
}

static int kmv_compare_nodes(uint16_t a, uint16_t b) {
    unsigned int hash_a = kmv_priority_value(a);
    unsigned int hash_b = kmv_priority_value(b);

    if (hash_a < hash_b) {
        return -1;
    }
    if (hash_a > hash_b) {
        return 1;
    }
    if (a < b) {
        return -1;
    }
    if (a > b) {
        return 1;
    }
    return 0;
}

static uint16_t kmv_union_sorted(
    const uint16_t *a,
    uint16_t a_size,
    const uint16_t *b,
    uint16_t b_size,
    uint16_t *out,
    int k
) {
    int i = 0;
    int j = 0;
    uint16_t out_size = 0;

    while (out_size < (uint16_t)k && (i < (int)a_size || j < (int)b_size)) {
        uint16_t chosen;

        if (j >= (int)b_size ||
            (i < (int)a_size &&
             kmv_compare_nodes(a[i], b[j]) <= 0)) {
            chosen = a[i++];
            if (j < (int)b_size && chosen == b[j]) {
                j++;
            }
        } else {
            chosen = b[j++];
            if (i < (int)a_size && chosen == a[i]) {
                i++;
            }
        }

        if (out_size == 0 || out[out_size - 1] != chosen) {
            out[out_size++] = chosen;
        }
    }

    return out_size;
}

static uint16_t kmv_concat_if_disjoint(
    const uint16_t *a,
    uint16_t a_size,
    const uint16_t *b,
    uint16_t b_size,
    uint16_t *out,
    int k
) {
    uint16_t out_size;
    uint16_t take_b;
    uint16_t take_a;

    if (a_size == 0 || b_size == 0) {
        return 0;
    }

    if (kmv_compare_nodes(a[a_size - 1], b[0]) < 0) {
        out_size = a_size;
        memcpy(out, a, sizeof(uint16_t) * (size_t)a_size);
        if (out_size >= (uint16_t)k) {
            return out_size;
        }
        take_b = (uint16_t)(((uint16_t)k - out_size < b_size) ? ((uint16_t)k - out_size) : b_size);
        memcpy(out + out_size, b, sizeof(uint16_t) * (size_t)take_b);
        return (uint16_t)(out_size + take_b);
    }

    if (kmv_compare_nodes(b[b_size - 1], a[0]) < 0) {
        take_b = (uint16_t)((b_size < (uint16_t)k) ? b_size : (uint16_t)k);
        memcpy(out, b, sizeof(uint16_t) * (size_t)take_b);
        if (take_b >= (uint16_t)k) {
            return take_b;
        }
        take_a = (uint16_t)(((uint16_t)k - take_b < a_size) ? ((uint16_t)k - take_b) : a_size);
        memcpy(out + take_b, a, sizeof(uint16_t) * (size_t)take_a);
        return (uint16_t)(take_b + take_a);
    }

    return 0;
}

static uint16_t kmv_insert_one_sorted(
    uint16_t *nodes,
    uint16_t size,
    uint16_t node,
    int k
) {
    int pos = 0;

    while (pos < (int)size) {
        int cmp = kmv_compare_nodes(node, nodes[pos]);
        if (cmp == 0) {
            return size;
        }
        if (cmp < 0) {
            break;
        }
        pos++;
    }

    if ((int)size < k) {
        if (pos < (int)size) {
            memmove(
                nodes + pos + 1,
                nodes + pos,
                sizeof(uint16_t) * (size_t)((int)size - pos)
            );
        }
        nodes[pos] = node;
        return (uint16_t)(size + 1);
    }

    if (pos >= k) {
        return size;
    }

    if (pos < k - 1) {
        memmove(
            nodes + pos + 1,
            nodes + pos,
            sizeof(uint16_t) * (size_t)(k - pos - 1)
        );
    }
    nodes[pos] = node;
    return size;
}

static int kmv_contains_node_sorted(
    const uint16_t *nodes,
    uint16_t size,
    uint16_t node
) {
    int lo = 0;
    int hi = (int)size - 1;

    if (nodes == NULL) {
        return 0;
    }

    while (lo <= hi) {
        int mid = lo + (hi - lo) / 2;
        int cmp = kmv_compare_nodes(nodes[mid], node);
        if (cmp == 0) {
            return 1;
        }
        if (cmp < 0) {
            lo = mid + 1;
        } else {
            hi = mid - 1;
        }
    }

    return 0;
}

static int kmv_estimate_size(
    const uint16_t *nodes,
    uint16_t size,
    int k
) {
    double p;
    double est;

    if (nodes == NULL || k <= 0 || size <= 0) {
        return 0;
    }

    if ((int)size < k) {
        return (int)size;
    }

    p = ((double)kmv_priority_value(nodes[k - 1]) + 1.0) / 4294967296.0;
    if (p <= 0.0) {
        return (int)size;
    }

    if (k <= 1) {
        est = 1.0 / p;
    } else {
        est = (double)(k - 1) / p;
    }

    if (est < (double)size) {
        est = (double)size;
    }

    return (int)(est + 0.5);
}

static void kmv_kway_heap_swap(
    uint16_t *heap_nodes,
    int *heap_src,
    uint16_t *heap_pos,
    int a,
    int b
) {
    uint16_t tmp_node = heap_nodes[a];
    int tmp_src = heap_src[a];
    uint16_t tmp_pos = heap_pos[a];

    heap_nodes[a] = heap_nodes[b];
    heap_src[a] = heap_src[b];
    heap_pos[a] = heap_pos[b];
    heap_nodes[b] = tmp_node;
    heap_src[b] = tmp_src;
    heap_pos[b] = tmp_pos;
}

static void kmv_kway_heap_sift_up(
    uint16_t *heap_nodes,
    int *heap_src,
    uint16_t *heap_pos,
    int idx
) {
    while (idx > 0) {
        int parent = (idx - 1) / 2;
        if (kmv_compare_nodes(heap_nodes[parent], heap_nodes[idx]) <= 0) {
            break;
        }
        kmv_kway_heap_swap(heap_nodes, heap_src, heap_pos, parent, idx);
        idx = parent;
    }
}

static void kmv_kway_heap_sift_down(
    uint16_t *heap_nodes,
    int *heap_src,
    uint16_t *heap_pos,
    int heap_size,
    int idx
) {
    while (1) {
        int left = idx * 2 + 1;
        int right = left + 1;
        int best = idx;

        if (left < heap_size &&
            kmv_compare_nodes(heap_nodes[left], heap_nodes[best]) < 0) {
            best = left;
        }
        if (right < heap_size &&
            kmv_compare_nodes(heap_nodes[right], heap_nodes[best]) < 0) {
            best = right;
        }
        if (best == idx) {
            break;
        }
        kmv_kway_heap_swap(heap_nodes, heap_src, heap_pos, idx, best);
        idx = best;
    }
}

static uint16_t kmv_kway_merge_sorted(
    const uint16_t **arrays,
    const uint16_t *lengths,
    int array_count,
    uint16_t *heap_nodes,
    int *heap_src,
    uint16_t *heap_pos,
    uint16_t *out,
    int k
) {
    int heap_size = 0;
    uint16_t out_size = 0;
    int i;

    for (i = 0; i < array_count; i++) {
        if (arrays[i] == NULL || lengths[i] == 0) {
            continue;
        }
        heap_nodes[heap_size] = arrays[i][0];
        heap_src[heap_size] = i;
        heap_pos[heap_size] = 0;
        kmv_kway_heap_sift_up(heap_nodes, heap_src, heap_pos, heap_size);
        heap_size++;
    }

    while (heap_size > 0 && out_size < (uint16_t)k) {
        uint16_t node = heap_nodes[0];
        int src = heap_src[0];
        uint16_t pos = heap_pos[0];
        uint16_t next_pos = (uint16_t)(pos + 1);

        if (out_size == 0 || out[out_size - 1] != node) {
            out[out_size++] = node;
        }

        if (next_pos < lengths[src]) {
            heap_nodes[0] = arrays[src][next_pos];
            heap_pos[0] = next_pos;
        } else {
            heap_size--;
            if (heap_size > 0) {
                heap_nodes[0] = heap_nodes[heap_size];
                heap_src[0] = heap_src[heap_size];
                heap_pos[0] = heap_pos[heap_size];
            }
        }

        if (heap_size > 0) {
            kmv_kway_heap_sift_down(heap_nodes, heap_src, heap_pos, heap_size, 0);
        }
    }

    return out_size;
}

int init_active_state(int W, int num_nodes, int num_groups, ActiveState *state) {
    int w;

    if (state == NULL || W <= 0 || num_nodes <= 0 || num_groups <= 0) {
        return -1;
    }

    state->W = W;
    state->num_nodes = num_nodes;
    state->num_groups = num_groups;
    state->activated = (unsigned char **)malloc(sizeof(unsigned char *) * W);
    state->active_count = (int **)malloc(sizeof(int *) * W);

    if (state->activated == NULL || state->active_count == NULL) {
        free(state->activated);
        free(state->active_count);
        return -1;
    }

    for (w = 0; w < W; w++) {
        state->activated[w] = NULL;
        state->active_count[w] = NULL;
    }

    for (w = 0; w < W; w++) {
        state->activated[w] = (unsigned char *)calloc(num_nodes, sizeof(unsigned char));
        state->active_count[w] = (int *)calloc(num_groups, sizeof(int));

        if (state->activated[w] == NULL || state->active_count[w] == NULL) {
            free_active_state(state);
            return -1;
        }
    }

    return 0;
}

int clone_active_state(const ActiveState *src, ActiveState *dst) {
    int w;

    if (src == NULL || dst == NULL) {
        return -1;
    }

    if (init_active_state(src->W, src->num_nodes, src->num_groups, dst) != 0) {
        return -1;
    }

    for (w = 0; w < src->W; w++) {
        memcpy(dst->activated[w], src->activated[w],
               sizeof(unsigned char) * src->num_nodes);
        memcpy(dst->active_count[w], src->active_count[w],
               sizeof(int) * src->num_groups);
    }

    return 0;
}

int copy_active_state_contents(const ActiveState *src, ActiveState *dst) {
    int w;

    if (src == NULL || dst == NULL) {
        return -1;
    }

    if (src->W != dst->W ||
        src->num_nodes != dst->num_nodes ||
        src->num_groups != dst->num_groups) {
        return -1;
    }

    if (src->activated == NULL || src->active_count == NULL ||
        dst->activated == NULL || dst->active_count == NULL) {
        return -1;
    }

    for (w = 0; w < src->W; w++) {
        if (src->activated[w] == NULL || src->active_count[w] == NULL ||
            dst->activated[w] == NULL || dst->active_count[w] == NULL) {
            return -1;
        }

        memcpy(dst->activated[w], src->activated[w],
               sizeof(unsigned char) * src->num_nodes);
        memcpy(dst->active_count[w], src->active_count[w],
               sizeof(int) * src->num_groups);
    }

    return 0;
}

void free_active_state(ActiveState *state) {
    int w;

    if (state == NULL) return;

    if (state->activated != NULL) {
        for (w = 0; w < state->W; w++) {
            free(state->activated[w]);
        }
        free(state->activated);
    }

    if (state->active_count != NULL) {
        for (w = 0; w < state->W; w++) {
            free(state->active_count[w]);
        }
        free(state->active_count);
    }

    state->activated = NULL;
    state->active_count = NULL;
    state->W = 0;
    state->num_nodes = 0;
    state->num_groups = 0;
}

int init_group_delta_summary(int max_items, GroupDeltaSummary *summary) {
    if (summary == NULL || max_items <= 0) {
        return -1;
    }

    summary->max_items = max_items;
    summary->num_items = 0;
    summary->world_ids = (int *)malloc(sizeof(int) * max_items);
    summary->group_ids = (int *)malloc(sizeof(int) * max_items);
    summary->delta_counts = (int *)malloc(sizeof(int) * max_items);

    if (summary->world_ids == NULL ||
        summary->group_ids == NULL ||
        summary->delta_counts == NULL) {
        free(summary->world_ids);
        free(summary->group_ids);
        free(summary->delta_counts);
        summary->world_ids = NULL;
        summary->group_ids = NULL;
        summary->delta_counts = NULL;
        summary->max_items = 0;
        summary->num_items = 0;
        return -1;
    }

    return 0;
}

void reset_group_delta_summary(GroupDeltaSummary *summary) {
    if (summary == NULL) return;
    summary->num_items = 0;
}

void free_group_delta_summary(GroupDeltaSummary *summary) {
    if (summary == NULL) return;

    free(summary->world_ids);
    free(summary->group_ids);
    free(summary->delta_counts);

    summary->world_ids = NULL;
    summary->group_ids = NULL;
    summary->delta_counts = NULL;
    summary->max_items = 0;
    summary->num_items = 0;
}

static int append_group_delta(
    GroupDeltaSummary *summary,
    int w,
    int g,
    int delta
) {
    int idx;

    if (summary == NULL) return -1;
    if (delta <= 0) return 0;

    if (summary->num_items >= summary->max_items) {
        return -1;
    }

    idx = summary->num_items;
    summary->world_ids[idx] = w;
    summary->group_ids[idx] = g;
    summary->delta_counts[idx] = delta;
    summary->num_items++;

    return 0;
}

static void apply_delta_to_score_and_state(
    const Dataset *data,
    ActiveState *active,
    int w,
    const int *delta_count,
    const int *touched_groups,
    int touched_count,
    double theta,
    int case_no,
    double *score_acc
) {
    int i;

    for (i = 0; i < touched_count; i++) {
        int g = touched_groups[i];
        int group_size = data->groups.meta[g].size;
        int need = (int)ceil(theta * (double)group_size);
        int current_active = active->active_count[w][g];
        int inc_count = delta_count[g];
        int remain;

        if (need < 1) {
            need = 1;
        }

        if (current_active >= need) {
            continue;
        }

        remain = need - current_active;

        if (case_no == CSU_CASE_SCORE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
            double inc_score = inc_count / (double)remain;
            if (inc_score > 1.0) {
                inc_score = 1.0;
            }
            *score_acc += inc_score;
        }

        if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
            active->active_count[w][g] += inc_count;
        }
    }
}

/*
 * BFS 精确版
 */
double compute_score_or_update_bfs(
    const Dataset *data,
    const SamplingResult *sampling,
    ActiveState *active,
    const int *v_set,
    int v_count,
    double theta,
    int case_no
) {
    int w;
    double score = 0.0;

    if (data == NULL || sampling == NULL || active == NULL || v_set == NULL) {
        return 0.0;
    }

    if (sampling->W != active->W) {
        return 0.0;
    }

    for (w = 0; w < sampling->W; w++) {
        unsigned char *visited = NULL;
        int *queue = NULL;
        int head = 0, tail = 0;

        int *delta_count = NULL;
        int *touched_groups = NULL;
        int touched_count = 0;

        int i;

        visited = (unsigned char *)calloc(active->num_nodes, sizeof(unsigned char));
        queue = (int *)malloc(sizeof(int) * active->num_nodes);
        delta_count = (int *)calloc(active->num_groups, sizeof(int));
        touched_groups = (int *)malloc(sizeof(int) * active->num_groups);

        if (visited == NULL || queue == NULL || delta_count == NULL || touched_groups == NULL) {
            free(visited);
            free(queue);
            free(delta_count);
            free(touched_groups);
            return score;
        }

        for (i = 0; i < v_count; i++) {
            int s = v_set[i];

            if (s < 0 || s >= active->num_nodes) {
                continue;
            }

            if (!visited[s]) {
                visited[s] = 1;
                queue[tail++] = s;
            }
        }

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

        for (i = 0; i < tail; i++) {
            int v = queue[i];
            int g;

            if (active->activated[w][v]) {
                continue;
            }

            g = data->groups.node_to_group[v];
            if (g >= 0) {
                if (delta_count[g] == 0) {
                    touched_groups[touched_count++] = g;
                }
                delta_count[g]++;
            }

            if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
                active->activated[w][v] = 1;
            }
        }

        apply_delta_to_score_and_state(
            data,
            active,
            w,
            delta_count,
            touched_groups,
            touched_count,
            theta,
            case_no,
            &score
        );

        free(visited);
        free(queue);
        free(delta_count);
        free(touched_groups);
    }

    return score;
}

/*
 * sparse landmark 版
 */
double compute_score_or_update_landmark(
    const Dataset *data,
    const SamplingResult *sampling,
    LandmarkIndex *index,
    ActiveState *active,
    const int *v_set,
    int v_count,
    double theta,
    int case_no,
    TimingStats *timing
) {
    int w;
    double score = 0.0;
    int profile_score_only = (timing != NULL && case_no == CSU_CASE_SCORE_ONLY);

    (void)sampling;

    if (data == NULL || index == NULL || active == NULL || v_set == NULL) {
        return 0.0;
    }

    if (index->W != active->W || index->num_nodes != active->num_nodes) {
        return 0.0;
    }

    for (w = 0; w < active->W; w++) {
        unsigned int stamp;
        int chosen_count = 0;
        int touched_node_count = 0;
        int touched_group_count = 0;
        int i;
        clock_t reverse_t0 = 0;
        clock_t reverse_t1 = 0;
        clock_t forward_t0 = 0;
        clock_t forward_t1 = 0;
        clock_t group_t0 = 0;
        clock_t group_t1 = 0;
        clock_t apply_t0 = 0;
        clock_t apply_t1 = 0;

        if (profile_score_only) {
            reverse_t0 = clock();
        }

        index->stamp++;
        if (index->stamp == 0) {
            memset(index->landmark_seen, 0, sizeof(unsigned int) * index->k);
            memset(index->node_seen, 0, sizeof(unsigned int) * index->num_nodes);
            memset(index->group_seen, 0, sizeof(unsigned int) * index->num_groups);
            index->stamp = 1;
        }
        stamp = index->stamp;

        /* Step 1: 输入点 -> landmarks */
        for (i = 0; i < v_count; i++) {
            int v = v_set[i];
            int self_lid;
            int begin, end, p;

            if (v < 0 || v >= index->num_nodes) {
                continue;
            }

            self_lid = index->node_to_landmark_id[v];
            if (self_lid >= 0 && index->landmark_seen[self_lid] != stamp) {
                index->landmark_seen[self_lid] = stamp;
                index->chosen_landmarks[chosen_count++] = self_lid;
            }

            begin = index->rev_offset[w * index->num_nodes + v];
            end   = index->rev_offset[w * index->num_nodes + v + 1];
            if (profile_score_only) {
                timing->landmark_rev_entries_scanned += (long long)(end - begin);
            }

            for (p = begin; p < end; p++) {
                int lid = index->rev_landmarks[p];
                if (index->landmark_seen[lid] != stamp) {
                    index->landmark_seen[lid] = stamp;
                    index->chosen_landmarks[chosen_count++] = lid;
                }
            }
        }

        if (profile_score_only) {
            reverse_t1 = clock();
            timing->landmark_score_only_reverse_phase_sec += elapsed_sec(reverse_t0, reverse_t1);
            timing->landmark_score_only_chosen_landmarks_total += (long long)chosen_count;
            forward_t0 = clock();
        }

        /* Step 2: landmarks -> touched nodes */
        for (i = 0; i < chosen_count; i++) {
            int lid = index->chosen_landmarks[i];
            int begin = index->fwd_offset[w * index->k + lid];
            int end   = index->fwd_offset[w * index->k + lid + 1];
            int p;

            if (profile_score_only) {
                timing->landmark_fwd_entries_scanned += (long long)(end - begin);
            }

            for (p = begin; p < end; p++) {
                int u = index->fwd_nodes[p];
                if (index->node_seen[u] != stamp) {
                    index->node_seen[u] = stamp;
                    index->touched_nodes[touched_node_count++] = u;
                }
            }
        }

        if (profile_score_only) {
            forward_t1 = clock();
            timing->landmark_score_only_forward_phase_sec += elapsed_sec(forward_t0, forward_t1);
            timing->landmark_score_only_touched_nodes_total += (long long)touched_node_count;
            group_t0 = clock();
        }

        /* Step 3: touched nodes -> touched groups */
        for (i = 0; i < touched_node_count; i++) {
            int u = index->touched_nodes[i];
            int g;

            if (active->activated[w][u]) {
                continue;
            }

            g = data->groups.node_to_group[u];
            if (g >= 0) {
                if (index->group_seen[g] != stamp) {
                    index->group_seen[g] = stamp;
                    index->touched_groups[touched_group_count++] = g;
                    index->delta_count[g] = 0;
                }
                index->delta_count[g]++;
            }

            if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
                active->activated[w][u] = 1;
            }
        }

        if (profile_score_only) {
            group_t1 = clock();
            timing->landmark_score_only_group_phase_sec += elapsed_sec(group_t0, group_t1);
            timing->landmark_score_only_touched_groups_total += (long long)touched_group_count;
            apply_t0 = clock();
        }

        /* Step 4: touched groups -> score/update */
        apply_delta_to_score_and_state(
            data,
            active,
            w,
            index->delta_count,
            index->touched_groups,
            touched_group_count,
            theta,
            case_no,
            &score
        );

        if (profile_score_only) {
            apply_t1 = clock();
            timing->landmark_score_only_apply_phase_sec += elapsed_sec(apply_t0, apply_t1);
        }
    }

    return score;
}

/* ---------- first-round 增量维护所需：收集 UPDATE_ONLY 影响摘要 ---------- */

static double compute_score_or_update_kmv(
    const Dataset *data,
    const SamplingResult *sampling,
    KmvIndex *index,
    ActiveState *active,
    const int *v_set,
    int v_count,
    double theta,
    int case_no,
    TimingStats *timing
) {
    int w;
    double score = 0.0;
    int profile_score_only = (timing != NULL && case_no == CSU_CASE_SCORE_ONLY);

    (void)sampling;

    if (data == NULL || index == NULL || active == NULL || v_set == NULL) {
        return 0.0;
    }

    if (index->W != active->W || index->num_nodes != active->num_nodes ||
        index->num_groups != active->num_groups) {
        return 0.0;
    }

    g_kmv_priority_cache = index->priority_cache;
    g_kmv_priority_count = index->priority_cache_count;

    if (!index->need_cache_valid || index->need_cache_theta != theta) {
        int g;
        for (g = 0; g < index->num_groups; g++) {
            int need = (int)ceil(theta * (double)data->groups.meta[g].size);
            if (need < 1) {
                need = 1;
            }
            index->need_cache[g] = need;
        }
        index->need_cache_theta = theta;
        index->need_cache_valid = 1;
    }

    for (w = 0; w < active->W; w++) {
        unsigned int stamp;
        int touched_group_count = 0;
        int i;
        clock_t candidate_t0 = 0;
        clock_t candidate_t1 = 0;
        clock_t active_t0 = 0;
        clock_t active_t1 = 0;

        index->candidate_group_stamp++;
        if (index->candidate_group_stamp == 0) {
            memset(index->candidate_group_seen, 0, sizeof(unsigned int) * (size_t)index->num_groups);
            index->candidate_group_stamp = 1;
        }
        stamp = index->candidate_group_stamp;

        if (profile_score_only) {
            candidate_t0 = clock();
        }

        for (i = 0; i < v_count; i++) {
            int s = v_set[i];
            size_t row_idx;
            uint32_t begin;
            uint32_t end;
            uint32_t sample_pos;
            uint32_t p;

            if (s < 0 || s >= index->num_nodes) {
                continue;
            }

            row_idx = (size_t)w * (size_t)index->num_nodes + (size_t)s;
            begin = index->source_offset[row_idx];
            end = index->source_offset[row_idx + 1];
            sample_pos = index->row_sample_offset[row_idx];

            if (profile_score_only) {
                timing->kmv_score_only_group_records_scanned += (long long)(end - begin);
            }

            for (p = begin; p < end; p++) {
                int g = (int)index->group_id[p];
                size_t candidate_base = (size_t)g * (size_t)index->build_k;
                int current_active;
                uint16_t concat_size;
                uint16_t q;

                q = index->group_sample_len[p];
                if (q == 0) {
                    continue;
                }

                if (index->candidate_group_seen[g] != stamp) {
                    current_active = active->active_count[w][g];
                    if (current_active >= index->need_cache[g]) {
                        sample_pos += (uint32_t)q;
                        continue;
                    }

                    index->candidate_group_seen[g] = stamp;
                    index->candidate_size[g] = 0;
                    index->candidate_touched_groups[touched_group_count++] = g;
                }

                if (index->candidate_size[g] == 0) {
                    memcpy(
                        index->candidate_nodes + candidate_base,
                        index->sample_nodes + sample_pos,
                        sizeof(uint16_t) * (size_t)q
                    );
                    index->candidate_size[g] = q;
                    sample_pos += (uint32_t)q;
                    continue;
                }

                if (index->candidate_size[g] == (uint16_t)index->build_k &&
                    kmv_compare_nodes(
                        index->sample_nodes[sample_pos],
                        index->candidate_nodes[candidate_base + (size_t)index->candidate_size[g] - 1]
                    ) >= 0) {
                    sample_pos += (uint32_t)q;
                    continue;
                }

                if (q == 1) {
                    index->candidate_size[g] = kmv_insert_one_sorted(
                        index->candidate_nodes + candidate_base,
                        index->candidate_size[g],
                        index->sample_nodes[sample_pos],
                        index->build_k
                    );
                    sample_pos += 1;
                    continue;
                }

                if (q == 2) {
                    index->candidate_size[g] = kmv_insert_one_sorted(
                        index->candidate_nodes + candidate_base,
                        index->candidate_size[g],
                        index->sample_nodes[sample_pos],
                        index->build_k
                    );
                    index->candidate_size[g] = kmv_insert_one_sorted(
                        index->candidate_nodes + candidate_base,
                        index->candidate_size[g],
                        index->sample_nodes[sample_pos + 1],
                        index->build_k
                    );
                    sample_pos += 2;
                    continue;
                }

                concat_size = kmv_concat_if_disjoint(
                    index->candidate_nodes + candidate_base,
                    index->candidate_size[g],
                    index->sample_nodes + sample_pos,
                    q,
                    index->merge_nodes,
                    index->build_k
                );
                if (concat_size > 0) {
                    index->candidate_size[g] = concat_size;
                    sample_pos += (uint32_t)q;
                    memcpy(
                        index->candidate_nodes + candidate_base,
                        index->merge_nodes,
                        sizeof(uint16_t) * (size_t)concat_size
                    );
                    continue;
                }

                if (profile_score_only) {
                    timing->kmv_candidate_union_calls += 1;
                    timing->kmv_union_input_items +=
                        (long long)index->candidate_size[g] + (long long)q;
                }
                index->candidate_size[g] = kmv_union_sorted(
                    index->candidate_nodes + candidate_base,
                    index->candidate_size[g],
                    index->sample_nodes + sample_pos,
                    q,
                    index->merge_nodes,
                    index->build_k
                );
                sample_pos += (uint32_t)q;
                if (index->candidate_size[g] > 0) {
                    memcpy(
                        index->candidate_nodes + candidate_base,
                        index->merge_nodes,
                        sizeof(uint16_t) * (size_t)index->candidate_size[g]
                    );
                }
            }
        }

        if (profile_score_only) {
            candidate_t1 = clock();
            timing->kmv_score_only_candidate_phase_sec += elapsed_sec(candidate_t0, candidate_t1);
            timing->kmv_score_only_touched_groups_total += (long long)touched_group_count;
            active_t0 = clock();
        }

        for (i = 0; i < touched_group_count; i++) {
            int g = index->candidate_touched_groups[i];
            size_t active_idx = (size_t)w * (size_t)index->num_groups + (size_t)g;
            size_t active_base = active_idx * (size_t)index->build_k;
            size_t candidate_base = (size_t)g * (size_t)index->build_k;
            uint16_t active_size = index->active_size[active_idx];
            uint16_t candidate_size = index->candidate_size[g];
            uint16_t merged_size;
            int merged_est;
            int current_active = active->active_count[w][g];
            int group_size = data->groups.meta[g].size;
            int need = index->need_cache[g];
            int delta;
            int remain;

            index->delta_count[g] = 0;

            if (candidate_size == 0) {
                continue;
            }

            if (active_size == (uint16_t)index->build_k &&
                kmv_compare_nodes(
                    index->candidate_nodes[candidate_base],
                    index->active_nodes[active_base + (size_t)active_size - 1]
                ) >= 0) {
                continue;
            }

            if (active_size == 0) {
                merged_size = candidate_size;
                merged_est = kmv_estimate_size(
                    index->candidate_nodes + candidate_base,
                    candidate_size,
                    index->build_k
                );
                if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
                    index->active_size[active_idx] = merged_size;
                    memcpy(
                        index->active_nodes + active_base,
                        index->candidate_nodes + candidate_base,
                        sizeof(uint16_t) * (size_t)merged_size
                    );
                }
            } else if (candidate_size == 1) {
                memcpy(
                    index->merge_nodes,
                    index->active_nodes + active_base,
                    sizeof(uint16_t) * (size_t)active_size
                );
                merged_size = kmv_insert_one_sorted(
                    index->merge_nodes,
                    active_size,
                    index->candidate_nodes[candidate_base],
                    index->build_k
                );
                merged_est = kmv_estimate_size(index->merge_nodes, merged_size, index->build_k);
                if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
                    index->active_size[active_idx] = merged_size;
                    if (merged_size > 0) {
                        memcpy(
                            index->active_nodes + active_base,
                            index->merge_nodes,
                            sizeof(uint16_t) * (size_t)merged_size
                        );
                    }
                }
            } else if (candidate_size == 2) {
                memcpy(
                    index->merge_nodes,
                    index->active_nodes + active_base,
                    sizeof(uint16_t) * (size_t)active_size
                );
                merged_size = kmv_insert_one_sorted(
                    index->merge_nodes,
                    active_size,
                    index->candidate_nodes[candidate_base],
                    index->build_k
                );
                merged_size = kmv_insert_one_sorted(
                    index->merge_nodes,
                    merged_size,
                    index->candidate_nodes[candidate_base + 1],
                    index->build_k
                );
                merged_est = kmv_estimate_size(index->merge_nodes, merged_size, index->build_k);
                if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
                    index->active_size[active_idx] = merged_size;
                    if (merged_size > 0) {
                        memcpy(
                            index->active_nodes + active_base,
                            index->merge_nodes,
                            sizeof(uint16_t) * (size_t)merged_size
                        );
                    }
                }
            } else {
                merged_size = kmv_concat_if_disjoint(
                    index->active_nodes + active_base,
                    active_size,
                    index->candidate_nodes + candidate_base,
                    candidate_size,
                    index->merge_nodes,
                    index->build_k
                );
                if (merged_size == 0) {
                    if (profile_score_only) {
                        timing->kmv_active_union_calls += 1;
                        timing->kmv_union_input_items +=
                            (long long)active_size + (long long)candidate_size;
                    }
                    merged_size = kmv_union_sorted(
                        index->active_nodes + active_base,
                        active_size,
                        index->candidate_nodes + candidate_base,
                        candidate_size,
                        index->merge_nodes,
                        index->build_k
                    );
                }

                merged_est = kmv_estimate_size(index->merge_nodes, merged_size, index->build_k);
                if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
                    index->active_size[active_idx] = merged_size;
                    if (merged_size > 0) {
                        memcpy(
                            index->active_nodes + active_base,
                            index->merge_nodes,
                            sizeof(uint16_t) * (size_t)merged_size
                        );
                    }
                }
            }

            if (merged_est < current_active) {
                merged_est = current_active;
            }
            if (merged_est > group_size) {
                merged_est = group_size;
            }

            delta = merged_est - current_active;
            if (delta < 0) {
                delta = 0;
            }
            if (delta > group_size - current_active) {
                delta = group_size - current_active;
            }
            index->delta_count[g] = delta;
            if (delta <= 0) {
                continue;
            }

            remain = need - current_active;
            if (remain <= 0) {
                continue;
            }

            if (case_no == CSU_CASE_SCORE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
                double inc_score = delta / (double)remain;
                if (inc_score > 1.0) {
                    inc_score = 1.0;
                }
                score += inc_score;
            }

            if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
                active->active_count[w][g] += delta;
            }
        }

        if (profile_score_only) {
            active_t1 = clock();
            timing->kmv_score_only_active_phase_sec += elapsed_sec(active_t0, active_t1);
        }
    }

    return score;
}

static int kmv_grid_cache_reserve(
    KmvGridPromotionSketchCache *cache,
    uint32_t add_groups,
    uint32_t add_samples
) {
    uint32_t need_groups;
    uint32_t need_samples;
    uint16_t *new_group_id;
    uint16_t *new_group_len;
    uint16_t *new_samples;

    if (cache == NULL) {
        return -1;
    }

    need_groups = cache->total_group_records + add_groups;
    need_samples = cache->total_sample_count + add_samples;

    new_group_id = (uint16_t *)realloc(cache->group_id, sizeof(uint16_t) * (size_t)need_groups);
    if (new_group_id == NULL) {
        return -1;
    }
    cache->group_id = new_group_id;

    new_group_len = (uint16_t *)realloc(cache->group_sample_len, sizeof(uint16_t) * (size_t)need_groups);
    if (new_group_len == NULL) {
        return -1;
    }
    cache->group_sample_len = new_group_len;

    new_samples = (uint16_t *)realloc(cache->sample_nodes, sizeof(uint16_t) * (size_t)need_samples);
    if (new_samples == NULL) {
        return -1;
    }
    cache->sample_nodes = new_samples;

    return 0;
}

static int kmv_grid_capture_world_candidate(
    KmvGridPromotionSketchCache *capture,
    KmvGridIndex *index,
    int w,
    int touched_group_count
) {
    uint32_t group_cursor;
    uint32_t sample_cursor;
    int i;

    if (capture == NULL || index == NULL || w < 0 || w >= capture->W) {
        return -1;
    }

    group_cursor = capture->total_group_records;
    sample_cursor = capture->total_sample_count;
    capture->row_offset[w] = group_cursor;
    capture->row_sample_offset[w] = sample_cursor;

    for (i = 0; i < touched_group_count; i++) {
        int g = index->candidate_touched_groups[i];
        uint16_t sz = index->candidate_size[g];
        size_t base = (size_t)g * (size_t)index->build_k;

        if (sz == 0) {
            continue;
        }

        if (kmv_grid_cache_reserve(capture, 1u, (uint32_t)sz) != 0) {
            return -1;
        }

        capture->group_id[group_cursor] = (uint16_t)g;
        capture->group_sample_len[group_cursor] = sz;
        memcpy(
            capture->sample_nodes + sample_cursor,
            index->candidate_nodes + base,
            sizeof(uint16_t) * (size_t)sz
        );
        group_cursor += 1u;
        sample_cursor += (uint32_t)sz;
    }

    capture->total_group_records = group_cursor;
    capture->total_sample_count = sample_cursor;
    capture->row_offset[w + 1] = group_cursor;
    capture->row_sample_offset[w + 1] = sample_cursor;
    return 0;
}

static double kmv_grid_apply_candidate_group(
    const Dataset *data,
    KmvGridIndex *index,
    ActiveState *active,
    int w,
    int g,
    const uint16_t *candidate_nodes,
    uint16_t candidate_size,
    int case_no,
    TimingStats *timing
) {
    int profile_score_only = (timing != NULL && case_no == CSU_CASE_SCORE_ONLY);
    size_t active_idx;
    size_t active_base;
    uint16_t active_size;
    uint16_t merged_size;
    const uint16_t *merged_nodes;
    int merged_est;
    int current_active;
    int group_size;
    int need;
    int delta;
    int remain;

    if (candidate_nodes == NULL || candidate_size == 0) {
        return 0.0;
    }

    active_idx = (size_t)w * (size_t)index->num_groups + (size_t)g;
    active_base = active_idx * (size_t)index->build_k;
    active_size = index->active_size[active_idx];
    current_active = active->active_count[w][g];
    group_size = data->groups.meta[g].size;
    need = index->need_cache[g];

    if (current_active >= need) {
        if (profile_score_only) {
            timing->kmv_grid_active_need_skips += 1;
        }
        return 0.0;
    }

    if (active_size == (uint16_t)index->build_k &&
        kmv_compare_nodes(
            candidate_nodes[0],
            index->active_nodes[active_base + (size_t)active_size - 1]
    ) >= 0) {
        if (profile_score_only) {
            timing->kmv_grid_active_fullk_skips += 1;
        }
        return 0.0;
    }

    if (active_size > 0 && candidate_size == 1 &&
        kmv_contains_node_sorted(
            index->active_nodes + active_base,
            active_size,
            candidate_nodes[0]
    )) {
        if (profile_score_only) {
            timing->kmv_grid_active_subset_skips += 1;
        }
        return 0.0;
    }

    if (active_size > 0 && candidate_size == 2 &&
        kmv_contains_node_sorted(
            index->active_nodes + active_base,
            active_size,
            candidate_nodes[0]
        ) &&
        kmv_contains_node_sorted(
            index->active_nodes + active_base,
            active_size,
            candidate_nodes[1]
    )) {
        if (profile_score_only) {
            timing->kmv_grid_active_subset_skips += 1;
        }
        return 0.0;
    }

    if (active_size == 0) {
        if (profile_score_only) {
            timing->kmv_grid_active_copy_paths += 1;
        }
        merged_size = candidate_size;
        merged_nodes = candidate_nodes;
        if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
            index->active_size[active_idx] = merged_size;
            memcpy(
                index->active_nodes + active_base,
                candidate_nodes,
                sizeof(uint16_t) * (size_t)merged_size
            );
        }
    } else if (candidate_size == 1) {
        if (profile_score_only) {
            timing->kmv_grid_active_insert1_paths += 1;
        }
        memcpy(
            index->merge_nodes,
            index->active_nodes + active_base,
            sizeof(uint16_t) * (size_t)active_size
        );
        merged_size = kmv_insert_one_sorted(
            index->merge_nodes,
            active_size,
            candidate_nodes[0],
            index->build_k
        );
        merged_nodes = index->merge_nodes;
        if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
            index->active_size[active_idx] = merged_size;
            if (merged_size > 0) {
                memcpy(
                    index->active_nodes + active_base,
                    index->merge_nodes,
                    sizeof(uint16_t) * (size_t)merged_size
                );
            }
        }
    } else if (candidate_size == 2) {
        if (profile_score_only) {
            timing->kmv_grid_active_insert2_paths += 1;
        }
        memcpy(
            index->merge_nodes,
            index->active_nodes + active_base,
            sizeof(uint16_t) * (size_t)active_size
        );
        merged_size = kmv_insert_one_sorted(
            index->merge_nodes,
            active_size,
            candidate_nodes[0],
            index->build_k
        );
        merged_size = kmv_insert_one_sorted(
            index->merge_nodes,
            merged_size,
            candidate_nodes[1],
            index->build_k
        );
        merged_nodes = index->merge_nodes;
        if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
            index->active_size[active_idx] = merged_size;
            if (merged_size > 0) {
                memcpy(
                    index->active_nodes + active_base,
                    index->merge_nodes,
                    sizeof(uint16_t) * (size_t)merged_size
                );
            }
        }
    } else {
        merged_nodes = index->merge_nodes;
        merged_size = kmv_concat_if_disjoint(
            index->active_nodes + active_base,
            active_size,
            candidate_nodes,
            candidate_size,
            index->merge_nodes,
            index->build_k
        );
        if (merged_size == 0) {
            if (profile_score_only) {
                timing->kmv_grid_active_union_calls += 1;
                timing->kmv_grid_union_input_items +=
                    (long long)active_size + (long long)candidate_size;
            }
            merged_size = kmv_union_sorted(
                index->active_nodes + active_base,
                active_size,
                candidate_nodes,
                candidate_size,
                index->merge_nodes,
                index->build_k
            );
        } else if (profile_score_only) {
            timing->kmv_grid_active_concat_paths += 1;
        }
        if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
            index->active_size[active_idx] = merged_size;
            if (merged_size > 0) {
                memcpy(
                    index->active_nodes + active_base,
                    index->merge_nodes,
                    sizeof(uint16_t) * (size_t)merged_size
                );
            }
        }
    }

    merged_est = kmv_estimate_size(merged_nodes, merged_size, index->build_k);
    if (merged_est < current_active) {
        merged_est = current_active;
    }
    if (merged_est > group_size) {
        merged_est = group_size;
    }

    delta = merged_est - current_active;
    if (delta < 0) {
        delta = 0;
    }
    if (delta > group_size - current_active) {
        delta = group_size - current_active;
    }
    if (delta <= 0) {
        return 0.0;
    }

    remain = need - current_active;
    if (remain <= 0) {
        return 0.0;
    }

    if (case_no == CSU_CASE_UPDATE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
        active->active_count[w][g] += delta;
    }

    if (case_no == CSU_CASE_SCORE_ONLY || case_no == CSU_CASE_SCORE_AND_UPDATE) {
        double inc_score = delta / (double)remain;
        if (inc_score > 1.0) {
            inc_score = 1.0;
        }
        return inc_score;
    }
    return 0.0;
}

static double compute_score_or_update_kmv_grid_impl(
    const Dataset *data,
    const SamplingResult *sampling,
    KmvGridIndex *index,
    ActiveState *active,
    const int *v_set,
    int v_count,
    double theta,
    int case_no,
    TimingStats *timing,
    const KmvGridPromotionSketchCache *cached,
    KmvGridPromotionSketchCache *capture
) {
    int w;
    double score = 0.0;
    int profile_score_only = (timing != NULL && case_no == CSU_CASE_SCORE_ONLY);

    (void)sampling;

    if (data == NULL || index == NULL || active == NULL) {
        return 0.0;
    }
    if (index->W != active->W || index->num_groups != active->num_groups) {
        return 0.0;
    }
    if (cached == NULL && v_set == NULL) {
        return 0.0;
    }
    if (cached != NULL && !cached->valid) {
        return 0.0;
    }

    if (capture != NULL) {
        capture->valid = 0;
        capture->total_group_records = 0;
        capture->total_sample_count = 0;
        if (capture->row_offset != NULL) {
            memset(capture->row_offset, 0, sizeof(uint32_t) * (size_t)(capture->W + 1));
        }
        if (capture->row_sample_offset != NULL) {
            memset(capture->row_sample_offset, 0, sizeof(uint32_t) * (size_t)(capture->W + 1));
        }
    }

    g_kmv_priority_cache = index->priority_cache;
    g_kmv_priority_count = index->priority_cache_count;

    if (!index->need_cache_valid || index->need_cache_theta != theta) {
        int g;
        for (g = 0; g < index->num_groups; g++) {
            int need = (int)ceil(theta * (double)data->groups.meta[g].size);
            if (need < 1) {
                need = 1;
            }
            index->need_cache[g] = need;
        }
        index->need_cache_theta = theta;
        index->need_cache_valid = 1;
    }

    for (w = 0; w < active->W; w++) {
        unsigned int stamp;
        int touched_group_count = 0;
        int i;
        clock_t candidate_t0 = 0;
        clock_t candidate_t1 = 0;
        clock_t active_t0 = 0;
        clock_t active_t1 = 0;

        index->candidate_group_stamp++;
        if (index->candidate_group_stamp == 0) {
            memset(index->candidate_group_seen, 0, sizeof(unsigned int) * (size_t)index->num_groups);
            index->candidate_group_stamp = 1;
        }
        stamp = index->candidate_group_stamp;

        if (profile_score_only) {
            candidate_t0 = clock();
        }

        if (cached == NULL) {
            int cursor_count = 0;
            for (i = 0; i < v_count; i++) {
                int grid_id = v_set[i];
                size_t row_idx;
                uint32_t begin;
                uint32_t end;
                uint32_t p;

                if (grid_id < 0 || grid_id >= index->num_grids) {
                    continue;
                }

                row_idx = (size_t)w * (size_t)index->num_grids + (size_t)grid_id;
                begin = index->row_offset[row_idx];
                end = index->row_offset[row_idx + 1];

                if (profile_score_only) {
                    timing->kmv_grid_score_only_group_records_scanned += (long long)(end - begin);
                    for (p = begin; p < end; p++) {
                        timing->kmv_grid_score_only_sample_entries_scanned +=
                            (long long)index->group_sample_len[p];
                    }
                }

                if (begin < end) {
                    index->merge_join_cur[cursor_count] = begin;
                    index->merge_join_end[cursor_count] = end;
                    cursor_count++;
                }
            }

            while (cursor_count > 0) {
                int c;
                int min_g = (int)index->group_id[index->merge_join_cur[0]];
                int collector_count = 0;
                long long total_input_items = 0;
                size_t candidate_base;

                for (c = 1; c < cursor_count; c++) {
                    int g = (int)index->group_id[index->merge_join_cur[c]];
                    if (g < min_g) {
                        min_g = g;
                    }
                }

                for (c = 0; c < cursor_count; ) {
                    uint32_t cur = index->merge_join_cur[c];
                    uint32_t end = index->merge_join_end[c];
                    int g = (int)index->group_id[cur];

                    if (g == min_g) {
                        uint16_t q = index->group_sample_len[cur];
                        if (q > 0) {
                            index->kway_arrays[collector_count] =
                                index->sample_nodes + index->group_sample_offset[cur];
                            index->kway_lengths[collector_count] = q;
                            total_input_items += (long long)q;
                            collector_count++;
                        }

                        cur++;
                        if (cur >= end) {
                            cursor_count--;
                            if (c != cursor_count) {
                                index->merge_join_cur[c] = index->merge_join_cur[cursor_count];
                                index->merge_join_end[c] = index->merge_join_end[cursor_count];
                            }
                            continue;
                        }
                        index->merge_join_cur[c] = cur;
                    }
                    c++;
                }

                if (collector_count == 0 || active->active_count[w][min_g] >= index->need_cache[min_g]) {
                    continue;
                }

                candidate_base = (size_t)min_g * (size_t)index->build_k;
                index->candidate_touched_groups[touched_group_count++] = min_g;

                if (collector_count == 1) {
                    uint16_t merged_size = index->kway_lengths[0];
                    memcpy(
                        index->candidate_nodes + candidate_base,
                        index->kway_arrays[0],
                        sizeof(uint16_t) * (size_t)merged_size
                    );
                    index->candidate_size[min_g] = merged_size;
                    continue;
                }

                if (profile_score_only) {
                    timing->kmv_grid_candidate_union_calls += 1;
                    timing->kmv_grid_union_input_items += total_input_items;
                }

                index->candidate_size[min_g] = kmv_kway_merge_sorted(
                    index->kway_arrays,
                    index->kway_lengths,
                    collector_count,
                    index->kway_heap_nodes,
                    index->kway_heap_src,
                    index->kway_heap_pos,
                    index->candidate_nodes + candidate_base,
                    index->build_k
                );
            }
        } else {
            uint32_t p;
            touched_group_count = (int)(cached->row_offset[w + 1] - cached->row_offset[w]);
            if (profile_score_only) {
                timing->kmv_grid_score_only_group_records_scanned +=
                    (long long)(cached->row_offset[w + 1] - cached->row_offset[w]);
                for (p = cached->row_offset[w]; p < cached->row_offset[w + 1]; p++) {
                    timing->kmv_grid_score_only_sample_entries_scanned +=
                        (long long)cached->group_sample_len[p];
                }
            }
        }

        if (profile_score_only) {
            candidate_t1 = clock();
            timing->kmv_grid_score_only_candidate_phase_sec += elapsed_sec(candidate_t0, candidate_t1);
            timing->kmv_grid_score_only_touched_groups_total += (long long)touched_group_count;
            active_t0 = clock();
        }

        if (cached == NULL) {
            if (capture != NULL) {
                if (kmv_grid_capture_world_candidate(capture, index, w, touched_group_count) != 0) {
                    return -1.0;
                }
            }

            for (i = 0; i < touched_group_count; i++) {
                int g = index->candidate_touched_groups[i];
                size_t candidate_base = (size_t)g * (size_t)index->build_k;
                uint16_t candidate_size = index->candidate_size[g];

                if (candidate_size == 0) {
                    continue;
                }

                score += kmv_grid_apply_candidate_group(
                    data,
                    index,
                    active,
                    w,
                    g,
                    index->candidate_nodes + candidate_base,
                    candidate_size,
                    case_no,
                    timing
                );
            }
        } else {
            uint32_t p;
            uint32_t sample_pos = cached->row_sample_offset[w];

            for (p = cached->row_offset[w]; p < cached->row_offset[w + 1]; p++) {
                int g = (int)cached->group_id[p];
                uint16_t candidate_size = cached->group_sample_len[p];

                if (candidate_size == 0) {
                    continue;
                }

                score += kmv_grid_apply_candidate_group(
                    data,
                    index,
                    active,
                    w,
                    g,
                    cached->sample_nodes + sample_pos,
                    candidate_size,
                    case_no,
                    timing
                );
                sample_pos += (uint32_t)candidate_size;
            }
        }

        if (profile_score_only) {
            active_t1 = clock();
            timing->kmv_grid_score_only_active_phase_sec += elapsed_sec(active_t0, active_t1);
        }
    }

    if (capture != NULL) {
        capture->valid = 1;
    }

    return score;
}

static double compute_score_or_update_kmv_grid(
    const Dataset *data,
    const SamplingResult *sampling,
    KmvGridIndex *index,
    ActiveState *active,
    const int *v_set,
    int v_count,
    double theta,
    int case_no,
    TimingStats *timing
) {
    return compute_score_or_update_kmv_grid_impl(
        data,
        sampling,
        index,
        active,
        v_set,
        v_count,
        theta,
        case_no,
        timing,
        NULL,
        NULL
    );
}

double compute_score_only_kmv_grid_cached(
    const Dataset *data,
    KmvGridIndex *index,
    ActiveState *active,
    const struct KmvGridPromotionSketchCache *cache,
    double theta,
    TimingStats *timing
) {
    clock_t t0 = clock();
    double score = compute_score_or_update_kmv_grid_impl(
        data,
        NULL,
        index,
        active,
        NULL,
        0,
        theta,
        CSU_CASE_SCORE_ONLY,
        timing,
        cache,
        NULL
    );
    clock_t t1 = clock();

    if (timing != NULL) {
        timing->kmv_grid_score_only_sec += elapsed_sec(t0, t1);
        timing->kmv_grid_score_only_calls += 1;
    }
    return score;
}

double compute_score_only_kmv_grid_with_capture(
    const Dataset *data,
    const SamplingResult *sampling,
    KmvGridIndex *index,
    ActiveState *active,
    const int *grid_set,
    int grid_count,
    double theta,
    TimingStats *timing,
    struct KmvGridPromotionSketchCache *capture
) {
    clock_t t0 = clock();
    double score = compute_score_or_update_kmv_grid_impl(
        data,
        sampling,
        index,
        active,
        grid_set,
        grid_count,
        theta,
        CSU_CASE_SCORE_ONLY,
        timing,
        NULL,
        capture
    );
    clock_t t1 = clock();

    if (timing != NULL) {
        timing->kmv_grid_score_only_sec += elapsed_sec(t0, t1);
        timing->kmv_grid_score_only_calls += 1;
    }
    return score;
}

int build_kmv_grid_candidate_cache(
    KmvGridIndex *index,
    const int *grid_set,
    int grid_count,
    struct KmvGridPromotionSketchCache *capture
) {
    int w;

    if (index == NULL || grid_set == NULL || grid_count < 0 || capture == NULL) {
        return -1;
    }

    if (capture->row_offset == NULL || capture->row_sample_offset == NULL || capture->W != index->W) {
        uint32_t *row_offset;
        uint32_t *row_sample_offset;

        free(capture->row_offset);
        free(capture->row_sample_offset);
        capture->row_offset = NULL;
        capture->row_sample_offset = NULL;

        row_offset = (uint32_t *)calloc((size_t)index->W + 1u, sizeof(uint32_t));
        row_sample_offset = (uint32_t *)calloc((size_t)index->W + 1u, sizeof(uint32_t));
        if (row_offset == NULL || row_sample_offset == NULL) {
            free(row_offset);
            free(row_sample_offset);
            return -1;
        }

        capture->row_offset = row_offset;
        capture->row_sample_offset = row_sample_offset;
        capture->W = index->W;
    } else {
        memset(capture->row_offset, 0, sizeof(uint32_t) * (size_t)(index->W + 1));
        memset(capture->row_sample_offset, 0, sizeof(uint32_t) * (size_t)(index->W + 1));
    }

    free(capture->group_id);
    free(capture->group_sample_len);
    free(capture->sample_nodes);
    capture->group_id = NULL;
    capture->group_sample_len = NULL;
    capture->sample_nodes = NULL;
    capture->total_group_records = 0;
    capture->total_sample_count = 0;
    capture->valid = 0;

    g_kmv_priority_cache = index->priority_cache;
    g_kmv_priority_count = index->priority_cache_count;

    for (w = 0; w < index->W; w++) {
        unsigned int stamp;
        int touched_group_count = 0;
        int i;

        index->candidate_group_stamp++;
        if (index->candidate_group_stamp == 0) {
            memset(index->candidate_group_seen, 0, sizeof(unsigned int) * (size_t)index->num_groups);
            index->candidate_group_stamp = 1;
        }
        stamp = index->candidate_group_stamp;

        for (i = 0; i < grid_count; i++) {
            int grid_id = grid_set[i];
            size_t row_idx;
            uint32_t begin;
            uint32_t end;
            uint32_t sample_pos;
            uint32_t p;

            if (grid_id < 0 || grid_id >= index->num_grids) {
                continue;
            }

            row_idx = (size_t)w * (size_t)index->num_grids + (size_t)grid_id;
            begin = index->row_offset[row_idx];
            end = index->row_offset[row_idx + 1];
            sample_pos = index->row_sample_offset[row_idx];

            for (p = begin; p < end; p++) {
                int g = (int)index->group_id[p];
                size_t candidate_base = (size_t)g * (size_t)index->build_k;
                uint16_t q = index->group_sample_len[p];
                uint16_t concat_size;

                if (q == 0) {
                    continue;
                }

                if (index->candidate_group_seen[g] != stamp) {
                    index->candidate_group_seen[g] = stamp;
                    index->candidate_size[g] = 0;
                    index->candidate_touched_groups[touched_group_count++] = g;
                }

                if (index->candidate_size[g] == 0) {
                    memcpy(
                        index->candidate_nodes + candidate_base,
                        index->sample_nodes + sample_pos,
                        sizeof(uint16_t) * (size_t)q
                    );
                    index->candidate_size[g] = q;
                    sample_pos += (uint32_t)q;
                    continue;
                }

                if (index->candidate_size[g] == (uint16_t)index->build_k &&
                    kmv_compare_nodes(
                        index->sample_nodes[sample_pos],
                        index->candidate_nodes[candidate_base + (size_t)index->candidate_size[g] - 1]
                    ) >= 0) {
                    sample_pos += (uint32_t)q;
                    continue;
                }

                if (q == 1) {
                    index->candidate_size[g] = kmv_insert_one_sorted(
                        index->candidate_nodes + candidate_base,
                        index->candidate_size[g],
                        index->sample_nodes[sample_pos],
                        index->build_k
                    );
                    sample_pos += 1;
                    continue;
                }

                if (q == 2) {
                    index->candidate_size[g] = kmv_insert_one_sorted(
                        index->candidate_nodes + candidate_base,
                        index->candidate_size[g],
                        index->sample_nodes[sample_pos],
                        index->build_k
                    );
                    index->candidate_size[g] = kmv_insert_one_sorted(
                        index->candidate_nodes + candidate_base,
                        index->candidate_size[g],
                        index->sample_nodes[sample_pos + 1],
                        index->build_k
                    );
                    sample_pos += 2;
                    continue;
                }

                concat_size = kmv_concat_if_disjoint(
                    index->candidate_nodes + candidate_base,
                    index->candidate_size[g],
                    index->sample_nodes + sample_pos,
                    q,
                    index->merge_nodes,
                    index->build_k
                );
                if (concat_size > 0) {
                    index->candidate_size[g] = concat_size;
                    sample_pos += (uint32_t)q;
                    memcpy(
                        index->candidate_nodes + candidate_base,
                        index->merge_nodes,
                        sizeof(uint16_t) * (size_t)concat_size
                    );
                    continue;
                }

                index->candidate_size[g] = kmv_union_sorted(
                    index->candidate_nodes + candidate_base,
                    index->candidate_size[g],
                    index->sample_nodes + sample_pos,
                    q,
                    index->merge_nodes,
                    index->build_k
                );
                sample_pos += (uint32_t)q;
                if (index->candidate_size[g] > 0) {
                    memcpy(
                        index->candidate_nodes + candidate_base,
                        index->merge_nodes,
                        sizeof(uint16_t) * (size_t)index->candidate_size[g]
                    );
                }
            }
        }

        if (kmv_grid_capture_world_candidate(capture, index, w, touched_group_count) != 0) {
            return -1;
        }
    }

    capture->valid = 1;
    return 0;
}

static int update_only_and_collect_group_deltas_bfs(
    const Dataset *data,
    const SamplingResult *sampling,
    ActiveState *active,
    const int *v_set,
    int v_count,
    GroupDeltaSummary *summary
) {
    int w;

    if (data == NULL || sampling == NULL || active == NULL ||
        v_set == NULL || summary == NULL) {
        return -1;
    }

    if (sampling->W != active->W) {
        return -1;
    }

    reset_group_delta_summary(summary);

    for (w = 0; w < sampling->W; w++) {
        unsigned char *visited = NULL;
        int *queue = NULL;
        int head = 0, tail = 0;

        int *delta_count = NULL;
        int *touched_groups = NULL;
        int touched_count = 0;

        int i;

        visited = (unsigned char *)calloc(active->num_nodes, sizeof(unsigned char));
        queue = (int *)malloc(sizeof(int) * active->num_nodes);
        delta_count = (int *)calloc(active->num_groups, sizeof(int));
        touched_groups = (int *)malloc(sizeof(int) * active->num_groups);

        if (visited == NULL || queue == NULL || delta_count == NULL || touched_groups == NULL) {
            free(visited);
            free(queue);
            free(delta_count);
            free(touched_groups);
            return -1;
        }

        for (i = 0; i < v_count; i++) {
            int s = v_set[i];

            if (s < 0 || s >= active->num_nodes) {
                continue;
            }

            if (!visited[s]) {
                visited[s] = 1;
                queue[tail++] = s;
            }
        }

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

        for (i = 0; i < tail; i++) {
            int u = queue[i];
            int g;

            if (active->activated[w][u]) {
                continue;
            }

            g = data->groups.node_to_group[u];
            if (g >= 0) {
                if (delta_count[g] == 0) {
                    touched_groups[touched_count++] = g;
                }
                delta_count[g]++;
            }

            active->activated[w][u] = 1;
        }

        for (i = 0; i < touched_count; i++) {
            int g = touched_groups[i];
            int delta = delta_count[g];

            if (append_group_delta(summary, w, g, delta) != 0) {
                free(visited);
                free(queue);
                free(delta_count);
                free(touched_groups);
                return -1;
            }

            active->active_count[w][g] += delta;
        }

        free(visited);
        free(queue);
        free(delta_count);
        free(touched_groups);
    }

    return 0;
}

static int update_only_and_collect_group_deltas_landmark(
    const Dataset *data,
    LandmarkIndex *index,
    ActiveState *active,
    const int *v_set,
    int v_count,
    GroupDeltaSummary *summary
) {
    int w;

    if (data == NULL || index == NULL || active == NULL ||
        v_set == NULL || summary == NULL) {
        return -1;
    }

    if (index->W != active->W || index->num_nodes != active->num_nodes) {
        return -1;
    }

    reset_group_delta_summary(summary);

    for (w = 0; w < active->W; w++) {
        unsigned int stamp;
        int chosen_count = 0;
        int touched_node_count = 0;
        int touched_group_count = 0;
        int i;

        index->stamp++;
        if (index->stamp == 0) {
            memset(index->landmark_seen, 0, sizeof(unsigned int) * index->k);
            memset(index->node_seen, 0, sizeof(unsigned int) * index->num_nodes);
            memset(index->group_seen, 0, sizeof(unsigned int) * index->num_groups);
            index->stamp = 1;
        }
        stamp = index->stamp;

        /* Step 1: 输入点 -> landmarks */
        for (i = 0; i < v_count; i++) {
            int v = v_set[i];
            int self_lid;
            int begin, end, p;

            if (v < 0 || v >= index->num_nodes) {
                continue;
            }

            self_lid = index->node_to_landmark_id[v];
            if (self_lid >= 0 && index->landmark_seen[self_lid] != stamp) {
                index->landmark_seen[self_lid] = stamp;
                index->chosen_landmarks[chosen_count++] = self_lid;
            }

            begin = index->rev_offset[w * index->num_nodes + v];
            end   = index->rev_offset[w * index->num_nodes + v + 1];

            for (p = begin; p < end; p++) {
                int lid = index->rev_landmarks[p];
                if (index->landmark_seen[lid] != stamp) {
                    index->landmark_seen[lid] = stamp;
                    index->chosen_landmarks[chosen_count++] = lid;
                }
            }
        }

        /* Step 2: landmarks -> touched nodes */
        for (i = 0; i < chosen_count; i++) {
            int lid = index->chosen_landmarks[i];
            int begin = index->fwd_offset[w * index->k + lid];
            int end   = index->fwd_offset[w * index->k + lid + 1];
            int p;

            for (p = begin; p < end; p++) {
                int u = index->fwd_nodes[p];
                if (index->node_seen[u] != stamp) {
                    index->node_seen[u] = stamp;
                    index->touched_nodes[touched_node_count++] = u;
                }
            }
        }

        /* Step 3: touched nodes -> touched groups，并直接 UPDATE_ONLY */
        for (i = 0; i < touched_node_count; i++) {
            int u = index->touched_nodes[i];
            int g;

            if (active->activated[w][u]) {
                continue;
            }

            g = data->groups.node_to_group[u];
            if (g >= 0) {
                if (index->group_seen[g] != stamp) {
                    index->group_seen[g] = stamp;
                    index->touched_groups[touched_group_count++] = g;
                    index->delta_count[g] = 0;
                }
                index->delta_count[g]++;
            }

            active->activated[w][u] = 1;
        }

        for (i = 0; i < touched_group_count; i++) {
            int g = index->touched_groups[i];
            int delta = index->delta_count[g];

            if (append_group_delta(summary, w, g, delta) != 0) {
                return -1;
            }

            active->active_count[w][g] += delta;
        }
    }

    return 0;
}

int update_only_and_collect_group_deltas(
    const Dataset *data,
    const SamplingResult *sampling,
    const ScoreUpdateConfig *cfg,
    ActiveState *active,
    const int *v_set,
    int v_count,
    double theta,
    GroupDeltaSummary *summary,
    TimingStats *timing
) {
    clock_t t0, t1;
    int rc;

    (void)theta; /* UPDATE_ONLY 路径不直接用 theta，但保留参数方便接口统一 */

    if (data == NULL || sampling == NULL || active == NULL ||
        v_set == NULL || summary == NULL) {
        return -1;
    }

    if (cfg == NULL) {
        t0 = clock();
        rc = update_only_and_collect_group_deltas_bfs(
            data, sampling, active, v_set, v_count, summary
        );
        t1 = clock();

        if (timing != NULL) {
            double dt = elapsed_sec(t0, t1);
            timing->generic_update_only_sec += dt;
            timing->generic_update_only_calls += 1;
        }
        return rc;
    }

    if (cfg->mode == CSU_MODE_BFS) {
        t0 = clock();
        rc = update_only_and_collect_group_deltas_bfs(
            data, sampling, active, v_set, v_count, summary
        );
        t1 = clock();

        if (timing != NULL) {
            double dt = elapsed_sec(t0, t1);
            timing->bfs_update_only_sec += dt;
            timing->bfs_update_only_calls += 1;
        }
        return rc;
    }

    if (cfg->mode == CSU_MODE_KMV || cfg->mode == CSU_MODE_KMV_GRID) {
        return -1;
    }

    t0 = clock();
    rc = update_only_and_collect_group_deltas_landmark(
        data, cfg->landmark, active, v_set, v_count, summary
    );
    t1 = clock();

    if (timing != NULL) {
        double dt = elapsed_sec(t0, t1);
        timing->landmark_update_only_sec += dt;
        timing->landmark_update_only_calls += 1;
    }

    return rc;
}

double compute_score_or_update(
    const Dataset *data,
    const SamplingResult *sampling,
    const ScoreUpdateConfig *cfg,
    ActiveState *active,
    const int *v_set,
    int v_count,
    double theta,
    int case_no,
    TimingStats *timing
) {
    clock_t t0, t1;
    double score;

    if (cfg == NULL) {
        t0 = clock();
        score = compute_score_or_update_bfs(
            data,
            sampling,
            active,
            v_set,
            v_count,
            theta,
            case_no
        );
        t1 = clock();

        if (timing != NULL) {
            double dt = elapsed_sec(t0, t1);
            if (case_no == CSU_CASE_SCORE_ONLY) {
                timing->generic_score_only_sec += dt;
                timing->generic_score_only_calls += 1;
            } else if (case_no == CSU_CASE_UPDATE_ONLY) {
                timing->generic_update_only_sec += dt;
                timing->generic_update_only_calls += 1;
            } else if (case_no == CSU_CASE_SCORE_AND_UPDATE) {
                timing->generic_score_and_update_sec += dt;
                timing->generic_score_and_update_calls += 1;
            }
        }

        return score;
    }

    if (cfg->mode == CSU_MODE_BFS) {
        t0 = clock();
        score = compute_score_or_update_bfs(
            data,
            sampling,
            active,
            v_set,
            v_count,
            theta,
            case_no
        );
        t1 = clock();

        if (timing != NULL) {
            double dt = elapsed_sec(t0, t1);
            if (case_no == CSU_CASE_SCORE_ONLY) {
                timing->bfs_score_only_sec += dt;
                timing->bfs_score_only_calls += 1;
            } else if (case_no == CSU_CASE_UPDATE_ONLY) {
                timing->bfs_update_only_sec += dt;
                timing->bfs_update_only_calls += 1;
            } else if (case_no == CSU_CASE_SCORE_AND_UPDATE) {
                timing->bfs_score_and_update_sec += dt;
                timing->bfs_score_and_update_calls += 1;
            }
        }

        return score;
    }

    if (cfg->mode == CSU_MODE_KMV) {
        t0 = clock();
        score = compute_score_or_update_kmv(
            data,
            sampling,
            cfg->kmv,
            active,
            v_set,
            v_count,
            theta,
            case_no,
            timing
        );
        t1 = clock();

        if (timing != NULL) {
            double dt = elapsed_sec(t0, t1);
            if (case_no == CSU_CASE_SCORE_ONLY) {
                timing->kmv_score_only_sec += dt;
                timing->kmv_score_only_calls += 1;
            } else if (case_no == CSU_CASE_UPDATE_ONLY) {
                timing->kmv_update_only_sec += dt;
                timing->kmv_update_only_calls += 1;
            } else if (case_no == CSU_CASE_SCORE_AND_UPDATE) {
                timing->kmv_score_and_update_sec += dt;
                timing->kmv_score_and_update_calls += 1;
            }
        }

        return score;
    }

    if (cfg->mode == CSU_MODE_KMV_GRID) {
        if (timing != NULL && case_no == CSU_CASE_SCORE_ONLY) {
            timing->kmv_grid_score_only_input_grids_total += (long long)v_count;
        }
        t0 = clock();
        score = compute_score_or_update_kmv_grid(
            data,
            sampling,
            cfg->kmv_grid,
            active,
            v_set,
            v_count,
            theta,
            case_no,
            timing
        );
        t1 = clock();

        if (timing != NULL) {
            double dt = elapsed_sec(t0, t1);
            if (case_no == CSU_CASE_SCORE_ONLY) {
                timing->kmv_grid_score_only_sec += dt;
                timing->kmv_grid_score_only_calls += 1;
            } else if (case_no == CSU_CASE_UPDATE_ONLY) {
                timing->kmv_grid_update_only_sec += dt;
                timing->kmv_grid_update_only_calls += 1;
            } else if (case_no == CSU_CASE_SCORE_AND_UPDATE) {
                timing->kmv_grid_score_and_update_sec += dt;
                timing->kmv_grid_score_and_update_calls += 1;
            }
        }

        return score;
    }

    if (timing != NULL && case_no == CSU_CASE_SCORE_ONLY) {
        timing->landmark_score_only_input_nodes_total += (long long)v_count;
    }
    t0 = clock();
    score = compute_score_or_update_landmark(
        data,
        sampling,
        cfg->landmark,
        active,
        v_set,
        v_count,
        theta,
        case_no,
        timing
    );
    t1 = clock();

    if (timing != NULL) {
        double dt = elapsed_sec(t0, t1);
        if (case_no == CSU_CASE_SCORE_ONLY) {
            timing->landmark_score_only_sec += dt;
            timing->landmark_score_only_calls += 1;
        } else if (case_no == CSU_CASE_UPDATE_ONLY) {
            timing->landmark_update_only_sec += dt;
            timing->landmark_update_only_calls += 1;
        } else if (case_no == CSU_CASE_SCORE_AND_UPDATE) {
            timing->landmark_score_and_update_sec += dt;
            timing->landmark_score_and_update_calls += 1;
        }
    }

    return score;
}
