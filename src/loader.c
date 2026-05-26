#include "loader.h"
#include <time.h>

static int count_data_lines(const char *filename) {
    FILE *fp = fopen(filename, "r");
    char line[MAX_LINE_LEN];
    int count = 0;

    if (fp == NULL) {
        return -1;
    }

    /* 跳过表头 */
    if (fgets(line, sizeof(line), fp) == NULL) {
        fclose(fp);
        return 0;
    }

    while (fgets(line, sizeof(line), fp) != NULL) {
        if (strlen(line) > 1) {
            count++;
        }
    }

    fclose(fp);
    return count;
}

static double elapsed_sec(clock_t t0, clock_t t1) {
    return (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
}

typedef struct {
    int x;
    int y;
    int is_occupied;
    int min_required_radius;
} CenterTemp;

static int abs_int(int x) {
    return (x < 0) ? -x : x;
}

static int cmp_center_temp(const void *a, const void *b) {
    const CenterTemp *pa = (const CenterTemp *)a;
    const CenterTemp *pb = (const CenterTemp *)b;

    if (pa->x != pb->x) return (pa->x < pb->x) ? -1 : 1;
    if (pa->y != pb->y) return (pa->y < pb->y) ? -1 : 1;

    /* 同坐标时，让更小的 min_required_radius 排前面 */
    if (pa->min_required_radius != pb->min_required_radius) {
        return (pa->min_required_radius < pb->min_required_radius) ? -1 : 1;
    }

    /* occupied 优先 */
    if (pa->is_occupied != pb->is_occupied) {
        return (pa->is_occupied > pb->is_occupied) ? -1 : 1;
    }

    return 0;
}

/*
 * 根据 graph->edges 构建按 src 可直接访问的出边索引
 * 同时记录每个 CSR 位置对应的原始边编号 out_edge_id
 */
static int build_graph_out_index(Graph *graph) {
    int i, u;
    int *count = NULL;
    int *cursor = NULL;

    if (graph->max_user_id < 0) {
        graph->out_start = NULL;
        graph->out_dst = NULL;
        graph->out_prob = NULL;
        graph->out_edge_id = NULL;
        return 0;
    }

    count = (int *)calloc(graph->max_user_id + 1, sizeof(int));
    if (count == NULL) return -1;

    for (i = 0; i < graph->num_edges; i++) {
        u = graph->edges[i].src;
        if (u < 0 || u > graph->max_user_id) {
            free(count);
            return -1;
        }
        count[u]++;
    }

    graph->out_start = (int *)malloc(sizeof(int) * (graph->max_user_id + 2));
    graph->out_dst = (int *)malloc(sizeof(int) * graph->num_edges);
    graph->out_prob = (double *)malloc(sizeof(double) * graph->num_edges);
    graph->out_edge_id = (int *)malloc(sizeof(int) * graph->num_edges);

    if (graph->out_start == NULL || graph->out_dst == NULL ||
        graph->out_prob == NULL || graph->out_edge_id == NULL) {
        free(count);
        free(graph->out_start);
        free(graph->out_dst);
        free(graph->out_prob);
        free(graph->out_edge_id);
        graph->out_start = NULL;
        graph->out_dst = NULL;
        graph->out_prob = NULL;
        graph->out_edge_id = NULL;
        return -1;
    }

    graph->out_start[0] = 0;
    for (u = 0; u <= graph->max_user_id; u++) {
        graph->out_start[u + 1] = graph->out_start[u] + count[u];
    }

    cursor = (int *)malloc(sizeof(int) * (graph->max_user_id + 1));
    if (cursor == NULL) {
        free(count);
        return -1;
    }

    for (u = 0; u <= graph->max_user_id; u++) {
        cursor[u] = graph->out_start[u];
    }

    for (i = 0; i < graph->num_edges; i++) {
        int pos;
        u = graph->edges[i].src;
        pos = cursor[u];

        graph->out_dst[pos] = graph->edges[i].dst;
        graph->out_prob[pos] = graph->edges[i].prob;
        graph->out_edge_id[pos] = i;   /* 关键：记录这个邻接位置对应的原始边编号 */
        cursor[u]++;
    }

    free(count);
    free(cursor);
    return 0;
}

/*
 * 根据 graph->edges 构建按 dst 可直接访问的入边索引
 * 同时记录每个 CSR 位置对应的原始边编号 in_edge_id
 *
 * in_start[v] ~ in_start[v+1)-1 表示所有指向 v 的入边
 * in_src[pos] = 这条入边来自哪个前驱节点
 * in_edge_id[pos] = 对应原始边表中的哪条边
 */
static int build_graph_in_index(Graph *graph) {
    int i, v;
    int *count = NULL;
    int *cursor = NULL;

    if (graph->max_user_id < 0) {
        graph->in_start = NULL;
        graph->in_src = NULL;
        graph->in_edge_id = NULL;
        return 0;
    }

    count = (int *)calloc(graph->max_user_id + 1, sizeof(int));
    if (count == NULL) return -1;

    for (i = 0; i < graph->num_edges; i++) {
        v = graph->edges[i].dst;
        if (v < 0 || v > graph->max_user_id) {
            free(count);
            return -1;
        }
        count[v]++;
    }

    graph->in_start = (int *)malloc(sizeof(int) * (graph->max_user_id + 2));
    graph->in_src = (int *)malloc(sizeof(int) * graph->num_edges);
    graph->in_edge_id = (int *)malloc(sizeof(int) * graph->num_edges);

    if (graph->in_start == NULL || graph->in_src == NULL || graph->in_edge_id == NULL) {
        free(count);
        free(graph->in_start);
        free(graph->in_src);
        free(graph->in_edge_id);
        graph->in_start = NULL;
        graph->in_src = NULL;
        graph->in_edge_id = NULL;
        return -1;
    }

    graph->in_start[0] = 0;
    for (v = 0; v <= graph->max_user_id; v++) {
        graph->in_start[v + 1] = graph->in_start[v] + count[v];
    }

    cursor = (int *)malloc(sizeof(int) * (graph->max_user_id + 1));
    if (cursor == NULL) {
        free(count);
        return -1;
    }

    for (v = 0; v <= graph->max_user_id; v++) {
        cursor[v] = graph->in_start[v];
    }

    for (i = 0; i < graph->num_edges; i++) {
        int src = graph->edges[i].src;
        int dst = graph->edges[i].dst;
        int pos = cursor[dst];

        graph->in_src[pos] = src;
        graph->in_edge_id[pos] = i;
        cursor[dst]++;
    }

    free(count);
    free(cursor);
    return 0;
}

int load_graph_edges(const char *filename, Graph *graph) {
    FILE *fp;
    char line[MAX_LINE_LEN];
    int n, i;
    int src, dst;
    double prob;

    n = count_data_lines(filename);
    if (n < 0) return -1;

    graph->num_edges = n;
    graph->edges = (Edge *)malloc(sizeof(Edge) * n);
    graph->max_user_id = -1;

    graph->out_start = NULL;
    graph->out_dst = NULL;
    graph->out_prob = NULL;
    graph->out_edge_id = NULL;

    graph->in_start = NULL;
    graph->in_src = NULL;
    graph->in_edge_id = NULL;

    if (graph->edges == NULL) return -1;

    fp = fopen(filename, "r");
    if (fp == NULL) return -1;

    fgets(line, sizeof(line), fp);

    i = 0;
    while (fgets(line, sizeof(line), fp) != NULL) {
        if (sscanf(line, "%d,%d,%lf", &src, &dst, &prob) == 3) {
            graph->edges[i].src = src;
            graph->edges[i].dst = dst;
            graph->edges[i].prob = prob;

            if (src > graph->max_user_id) graph->max_user_id = src;
            if (dst > graph->max_user_id) graph->max_user_id = dst;
            i++;
        }
    }

    fclose(fp);

    if (build_graph_out_index(graph) != 0) {
        return -1;
    }

    if (build_graph_in_index(graph) != 0) {
        return -1;
    }

    return 0;
}

int load_group_meta(const char *filename, GroupSet *groups) {
    FILE *fp;
    char line[MAX_LINE_LEN];
    int n, i;
    int group_id, size;

    n = count_data_lines(filename);
    if (n < 0) return -1;

    groups->num_groups = n;
    groups->meta = (GroupMeta *)malloc(sizeof(GroupMeta) * n);
    groups->num_members = 0;
    groups->member_start = NULL;
    groups->members_flat = NULL;
    groups->node_to_group = NULL;

    if (groups->meta == NULL) return -1;

    fp = fopen(filename, "r");
    if (fp == NULL) return -1;

    if (fgets(line, sizeof(line), fp) == NULL) {
        fclose(fp);
        return -1;
    }

    i = 0;
    while (fgets(line, sizeof(line), fp) != NULL) {
        if (sscanf(line, "%d,%d", &group_id, &size) == 2) {
            if (group_id != i) {
                fprintf(stderr,
                        "Error: group_meta.csv expects contiguous group_id. "
                        "Found %d at row %d.\n",
                        group_id, i);
                fclose(fp);
                return -1;
            }

            groups->meta[i].group_id = group_id;
            groups->meta[i].size = size;
            i++;
        }
    }

    fclose(fp);
    return 0;
}

int load_group_members(const char *filename, GroupSet *groups, int num_nodes) {
    FILE *fp;
    char line[MAX_LINE_LEN];
    int n, i;
    int gid, uid;

    int *gid_buf = NULL;
    int *uid_buf = NULL;
    int *count = NULL;
    int *cursor = NULL;

    n = count_data_lines(filename);
    if (n < 0) return -1;

    groups->num_members = n;

    gid_buf = (int *)malloc(sizeof(int) * n);
    uid_buf = (int *)malloc(sizeof(int) * n);
    count = (int *)calloc(groups->num_groups, sizeof(int));

    if (gid_buf == NULL || uid_buf == NULL || count == NULL) {
        free(gid_buf);
        free(uid_buf);
        free(count);
        return -1;
    }

    fp = fopen(filename, "r");
    if (fp == NULL) {
        free(gid_buf);
        free(uid_buf);
        free(count);
        return -1;
    }

    fgets(line, sizeof(line), fp);

    i = 0;
    while (fgets(line, sizeof(line), fp) != NULL) {
        if (sscanf(line, "%d,%d", &gid, &uid) == 2) {
            if (gid < 0 || gid >= groups->num_groups) {
                fprintf(stderr,
                        "Error: group_id %d out of range [0, %d).\n",
                        gid, groups->num_groups);
                fclose(fp);
                free(gid_buf);
                free(uid_buf);
                free(count);
                return -1;
            }
            if (uid < 0 || uid >= num_nodes) {
                fprintf(stderr,
                        "Error: user_id %d out of range [0, %d).\n",
                        uid, num_nodes);
                fclose(fp);
                free(gid_buf);
                free(uid_buf);
                free(count);
                return -1;
            }

            gid_buf[i] = gid;
            uid_buf[i] = uid;
            count[gid]++;
            i++;
        }
    }

    fclose(fp);

    groups->member_start = (int *)malloc(sizeof(int) * (groups->num_groups + 1));
    groups->members_flat = (int *)malloc(sizeof(int) * groups->num_members);
    groups->node_to_group = (int *)malloc(sizeof(int) * num_nodes);

    if (groups->member_start == NULL || groups->members_flat == NULL || groups->node_to_group == NULL) {
        free(gid_buf);
        free(uid_buf);
        free(count);
        free(groups->member_start);
        free(groups->members_flat);
        free(groups->node_to_group);
        return -1;
    }

    for (i = 0; i < num_nodes; i++) {
        groups->node_to_group[i] = -1;
    }

    groups->member_start[0] = 0;
    for (i = 0; i < groups->num_groups; i++) {
        groups->member_start[i + 1] = groups->member_start[i] + count[i];
    }

    cursor = (int *)malloc(sizeof(int) * groups->num_groups);
    if (cursor == NULL) {
        free(gid_buf);
        free(uid_buf);
        free(count);
        return -1;
    }

    for (i = 0; i < groups->num_groups; i++) {
        cursor[i] = groups->member_start[i];
    }

    for (i = 0; i < groups->num_members; i++) {
        int pos = cursor[gid_buf[i]];
        int uid_i = uid_buf[i];
        int gid_i = gid_buf[i];

        groups->members_flat[pos] = uid_i;
        cursor[gid_i]++;

        if (groups->node_to_group[uid_i] != -1 && groups->node_to_group[uid_i] != gid_i) {
            fprintf(stderr,
                    "Warning: user %d appears in multiple groups: %d and %d\n",
                    uid_i, groups->node_to_group[uid_i], gid_i);
        }
        groups->node_to_group[uid_i] = gid_i;
    }

    for (i = 0; i < groups->num_groups; i++) {
        if (groups->meta[i].size != count[i]) {
            fprintf(stderr,
                    "Warning: group %d size mismatch: meta=%d, actual=%d\n",
                    i, groups->meta[i].size, count[i]);
        }
    }

    free(gid_buf);
    free(uid_buf);
    free(count);
    free(cursor);

    return 0;
}

int load_grid_meta(const char *filename, GridSet *grids) {
    FILE *fp;
    char line[MAX_LINE_LEN];
    int n, i;

    n = count_data_lines(filename);
    if (n < 0) return -1;

    grids->num_grids = n;
    grids->meta = (GridMeta *)malloc(sizeof(GridMeta) * n);
    grids->num_members = 0;
    grids->member_start = NULL;
    grids->members_flat = NULL;

    if (grids->meta == NULL) return -1;

    fp = fopen(filename, "r");
    if (fp == NULL) return -1;

    fgets(line, sizeof(line), fp);

    i = 0;
    while (fgets(line, sizeof(line), fp) != NULL) {
        if (sscanf(line, "%d,%d,%d,%d",
                   &grids->meta[i].grid_id,
                   &grids->meta[i].grid_x,
                   &grids->meta[i].grid_y,
                   &grids->meta[i].size) == 4) {

            if (grids->meta[i].grid_id != i) {
                fprintf(stderr,
                        "Error: grid_meta.csv expects contiguous grid_id. "
                        "Found %d at row %d.\n",
                        grids->meta[i].grid_id, i);
                fclose(fp);
                return -1;
            }

            i++;
        }
    }

    fclose(fp);
    return 0;
}

int load_grid_members(const char *filename, GridSet *grids) {
    FILE *fp;
    char line[MAX_LINE_LEN];
    int n, i;
    int gid, uid;

    int *gid_buf = NULL;
    int *uid_buf = NULL;
    int *count = NULL;
    int *cursor = NULL;

    n = count_data_lines(filename);
    if (n < 0) return -1;

    grids->num_members = n;

    gid_buf = (int *)malloc(sizeof(int) * n);
    uid_buf = (int *)malloc(sizeof(int) * n);
    count = (int *)calloc(grids->num_grids, sizeof(int));

    if (gid_buf == NULL || uid_buf == NULL || count == NULL) {
        free(gid_buf);
        free(uid_buf);
        free(count);
        return -1;
    }

    fp = fopen(filename, "r");
    if (fp == NULL) {
        free(gid_buf);
        free(uid_buf);
        free(count);
        return -1;
    }

    fgets(line, sizeof(line), fp);

    i = 0;
    while (fgets(line, sizeof(line), fp) != NULL) {
        if (sscanf(line, "%d,%d", &gid, &uid) == 2) {
            if (gid < 0 || gid >= grids->num_grids) {
                fprintf(stderr,
                        "Error: grid_id %d out of range [0, %d).\n",
                        gid, grids->num_grids);
                fclose(fp);
                free(gid_buf);
                free(uid_buf);
                free(count);
                return -1;
            }

            gid_buf[i] = gid;
            uid_buf[i] = uid;
            count[gid]++;
            i++;
        }
    }

    fclose(fp);

    grids->member_start = (int *)malloc(sizeof(int) * (grids->num_grids + 1));
    grids->members_flat = (int *)malloc(sizeof(int) * grids->num_members);

    if (grids->member_start == NULL || grids->members_flat == NULL) {
        free(gid_buf);
        free(uid_buf);
        free(count);
        free(grids->member_start);
        free(grids->members_flat);
        return -1;
    }

    grids->member_start[0] = 0;
    for (i = 0; i < grids->num_grids; i++) {
        grids->member_start[i + 1] = grids->member_start[i] + count[i];
    }

    cursor = (int *)malloc(sizeof(int) * grids->num_grids);
    if (cursor == NULL) {
        free(gid_buf);
        free(uid_buf);
        free(count);
        return -1;
    }

    for (i = 0; i < grids->num_grids; i++) {
        cursor[i] = grids->member_start[i];
    }

    for (i = 0; i < grids->num_members; i++) {
        int pos = cursor[gid_buf[i]];
        grids->members_flat[pos] = uid_buf[i];
        cursor[gid_buf[i]]++;
    }

    for (i = 0; i < grids->num_grids; i++) {
        if (grids->meta[i].size != count[i]) {
            fprintf(stderr,
                    "Warning: grid %d size mismatch: meta=%d, actual=%d\n",
                    i, grids->meta[i].size, count[i]);
        }
    }

    free(gid_buf);
    free(uid_buf);
    free(count);
    free(cursor);

    return 0;
}

int load_dataset(
    const char *graph_file,
    const char *group_meta_file,
    const char *group_members_file,
    const char *grid_meta_file,
    const char *grid_members_file,
    Dataset *data
) {
    int num_nodes;

    memset(data, 0, sizeof(Dataset));

    if (load_graph_edges(graph_file, &data->graph) != 0) return -1;

    num_nodes = data->graph.max_user_id + 1;

    if (load_group_meta(group_meta_file, &data->groups) != 0) return -1;
    if (load_group_members(group_members_file, &data->groups, num_nodes) != 0) return -1;
    if (load_grid_meta(grid_meta_file, &data->grids) != 0) return -1;
    if (load_grid_members(grid_members_file, &data->grids) != 0) return -1;

    return 0;
}

void free_dataset(Dataset *data) {
    if (data->graph.edges) free(data->graph.edges);

    if (data->graph.out_start) free(data->graph.out_start);
    if (data->graph.out_dst) free(data->graph.out_dst);
    if (data->graph.out_prob) free(data->graph.out_prob);
    if (data->graph.out_edge_id) free(data->graph.out_edge_id);

    if (data->graph.in_start) free(data->graph.in_start);
    if (data->graph.in_src) free(data->graph.in_src);
    if (data->graph.in_edge_id) free(data->graph.in_edge_id);

    if (data->groups.meta) free(data->groups.meta);
    if (data->groups.member_start) free(data->groups.member_start);
    if (data->groups.members_flat) free(data->groups.members_flat);
    if (data->groups.node_to_group) free(data->groups.node_to_group);

    if (data->grids.meta) free(data->grids.meta);
    if (data->grids.member_start) free(data->grids.member_start);
    if (data->grids.members_flat) free(data->grids.members_flat);
    
    free_candidate_centers(&data->centers);

    memset(data, 0, sizeof(Dataset));
}

void print_dataset_summary(const Dataset *data) {
    int user0_out_degree = 0;
    int user0_in_degree = 0;

    printf("=== Dataset Summary ===\n");

    printf("[Graph]\n");
    printf("  num_edges: %d\n", data->graph.num_edges);
    printf("  max_user_id: %d\n", data->graph.max_user_id);

    if (data->graph.out_start != NULL && data->graph.max_user_id >= 0) {
        if (0 <= data->graph.max_user_id) {
            user0_out_degree = data->graph.out_start[1] - data->graph.out_start[0];
            printf("  user 0 out_degree(from index): %d\n", user0_out_degree);
        }
    }

    if (data->graph.in_start != NULL && data->graph.max_user_id >= 0) {
        if (0 <= data->graph.max_user_id) {
            user0_in_degree = data->graph.in_start[1] - data->graph.in_start[0];
            printf("  user 0 in_degree(from index): %d\n", user0_in_degree);
        }
    }

    printf("[Groups]\n");
    printf("  num_groups: %d\n", data->groups.num_groups);
    printf("  num_members: %d\n", data->groups.num_members);

    if (data->groups.num_groups > 0) {
        int g = 0;
        int start = data->groups.member_start[g];
        int end = data->groups.member_start[g + 1];
        printf("  group 0 size(from index): %d\n", end - start);
    }

    printf("[Grids]\n");
    printf("  num_grids: %d\n", data->grids.num_grids);
    printf("  num_members: %d\n", data->grids.num_members);

    if (data->grids.num_grids > 0) {
        int grid_id = 0;
        int start = data->grids.member_start[grid_id];
        int end = data->grids.member_start[grid_id + 1];
        printf("  grid 0 size(from index): %d\n", end - start);
    }
}

int build_candidate_centers(
    const GridSet *grids,
    int theoretical_r_max,
    CenterSet *centers,
    TimingStats *timing
) {
    int i, dx, dy;
    int R0;
    int diamond_size;
    int cap;
    int used = 0;
    CenterTemp *tmp = NULL;
    clock_t t0, t1;

    if (grids == NULL || centers == NULL || theoretical_r_max <= 0) {
        return -1;
    }

    memset(centers, 0, sizeof(CenterSet));

    /*
     * 半径 r 覆盖曼哈顿距离 <= r-1
     * 所以最大有效扩张半径是 R0 = theoretical_r_max - 1
     */
    R0 = theoretical_r_max - 1;
    if (R0 < 0) {
        return -1;
    }

    /*
     * 菱形格子数:
     * 1 + 2R(R+1)
     */
    diamond_size = 1 + 2 * R0 * (R0 + 1);
    cap = grids->num_grids * diamond_size;

    tmp = (CenterTemp *)malloc(sizeof(CenterTemp) * cap);
    if (tmp == NULL) {
        return -1;
    }

    t0 = clock();

    /*
     * 对每个 occupied grid 做曼哈顿膨胀。
     * 每个生成出来的格子都先放进 tmp，后面排序去重。
     *
     * min_required_radius = dist + 1
     * occupied 自己对应 dist=0，所以 min_required_radius=1
     */
    for (i = 0; i < grids->num_grids; i++) {
        int x0 = grids->meta[i].grid_x;
        int y0 = grids->meta[i].grid_y;

        for (dx = -R0; dx <= R0; dx++) {
            int rem = R0 - abs_int(dx);
            for (dy = -rem; dy <= rem; dy++) {
                int dist = abs_int(dx) + abs_int(dy);

                tmp[used].x = x0 + dx;
                tmp[used].y = y0 + dy;
                tmp[used].is_occupied = (dist == 0) ? 1 : 0;
                tmp[used].min_required_radius = dist + 1;
                used++;
            }
        }
    }

    qsort(tmp, used, sizeof(CenterTemp), cmp_center_temp);

    /*
     * 去重：同坐标只保留一份
     * - min_required_radius 取最小
     * - 只要有一次是 occupied，就记为 occupied
     */
    centers->meta = (CenterMeta *)malloc(sizeof(CenterMeta) * used);
    if (centers->meta == NULL) {
        free(tmp);
        return -1;
    }

    centers->num_centers = 0;
    centers->num_occupied_centers = 0;
    centers->num_empty_centers = 0;

    for (i = 0; i < used; ) {
        int j = i + 1;
        int best_min_r = tmp[i].min_required_radius;
        int occupied_flag = tmp[i].is_occupied;
        int x = tmp[i].x;
        int y = tmp[i].y;

        while (j < used && tmp[j].x == x && tmp[j].y == y) {
            if (tmp[j].min_required_radius < best_min_r) {
                best_min_r = tmp[j].min_required_radius;
            }
            if (tmp[j].is_occupied) {
                occupied_flag = 1;
            }
            j++;
        }

        centers->meta[centers->num_centers].center_id = centers->num_centers;
        centers->meta[centers->num_centers].grid_x = x;
        centers->meta[centers->num_centers].grid_y = y;
        centers->meta[centers->num_centers].is_occupied = occupied_flag;
        centers->meta[centers->num_centers].min_required_radius = best_min_r;

        centers->num_centers++;
        if (occupied_flag) {
            centers->num_occupied_centers++;
        } else {
            centers->num_empty_centers++;
        }

        i = j;
    }

    t1 = clock();
    if (timing != NULL) {
        timing->center_build_sec += elapsed_sec(t0, t1);
    }

    free(tmp);
    return 0;
}

void free_candidate_centers(CenterSet *centers) {
    if (centers == NULL) return;

    free(centers->meta);
    centers->meta = NULL;
    centers->num_centers = 0;
    centers->num_occupied_centers = 0;
    centers->num_empty_centers = 0;
}

void print_centerset_summary(const CenterSet *centers) {
    if (centers == NULL) return;

    printf("=== CenterSet Summary ===\n");
    printf("  num_centers: %d\n", centers->num_centers);
    printf("  occupied_centers: %d\n", centers->num_occupied_centers);
    printf("  empty_centers: %d\n", centers->num_empty_centers);
}