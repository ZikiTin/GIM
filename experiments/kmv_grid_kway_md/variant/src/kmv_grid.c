#include "kmv_grid.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define GRID_NONE_U16 65535u

static double elapsed_sec(clock_t t0, clock_t t1) {
    return (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
}

static int grid_compare_nodes(const uint32_t *priority_cache, uint16_t a, uint16_t b) {
    uint32_t pa = priority_cache[a];
    uint32_t pb = priority_cache[b];

    if (pa < pb) return -1;
    if (pa > pb) return 1;
    if (a < b) return -1;
    if (a > b) return 1;
    return 0;
}

static uint16_t grid_union_sorted(
    const uint32_t *priority_cache,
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
            (i < (int)a_size && grid_compare_nodes(priority_cache, a[i], b[j]) <= 0)) {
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

static uint16_t grid_insert_one_sorted(
    const uint32_t *priority_cache,
    uint16_t *nodes,
    uint16_t size,
    uint16_t node,
    int k
) {
    int pos = 0;

    while (pos < (int)size) {
        int cmp = grid_compare_nodes(priority_cache, node, nodes[pos]);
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
            memmove(nodes + pos + 1, nodes + pos,
                    sizeof(uint16_t) * (size_t)((int)size - pos));
        }
        nodes[pos] = node;
        return (uint16_t)(size + 1);
    }

    if (pos >= k) {
        return size;
    }

    if (pos < k - 1) {
        memmove(nodes + pos + 1, nodes + pos,
                sizeof(uint16_t) * (size_t)(k - pos - 1));
    }
    nodes[pos] = node;
    return size;
}

static void free_grid_build_buffers(
    unsigned int *group_mark,
    int *touched_groups,
    uint16_t *kmv_size,
    uint16_t *kmv_node,
    uint16_t *merge_nodes
) {
    free(group_mark);
    free(touched_groups);
    free(kmv_size);
    free(kmv_node);
    free(merge_nodes);
}

static int compare_group_id_int(const void *a, const void *b) {
    int ga = *(const int *)a;
    int gb = *(const int *)b;
    if (ga < gb) return -1;
    if (ga > gb) return 1;
    return 0;
}

static int ensure_group_storage_capacity(
    KmvGridIndex *index,
    size_t *group_cap,
    size_t need
) {
    size_t new_cap;
    uint32_t *new_group_sample_offset;
    uint16_t *new_group_id;
    uint16_t *new_group_sample_len;

    if (need <= *group_cap) {
        return 0;
    }

    new_cap = (*group_cap > 0) ? *group_cap : 1024;
    while (new_cap < need) {
        if (new_cap > (SIZE_MAX / 2)) {
            return -1;
        }
        new_cap *= 2;
    }

    new_group_id = (uint16_t *)realloc(index->group_id, sizeof(uint16_t) * new_cap);
    if (new_group_id == NULL) return -1;
    index->group_id = new_group_id;

    new_group_sample_offset = (uint32_t *)realloc(index->group_sample_offset, sizeof(uint32_t) * new_cap);
    if (new_group_sample_offset == NULL) return -1;
    index->group_sample_offset = new_group_sample_offset;

    new_group_sample_len = (uint16_t *)realloc(index->group_sample_len, sizeof(uint16_t) * new_cap);
    if (new_group_sample_len == NULL) return -1;
    index->group_sample_len = new_group_sample_len;

    *group_cap = new_cap;
    return 0;
}

static int ensure_sample_storage_capacity(
    KmvGridIndex *index,
    size_t *sample_cap,
    size_t need
) {
    size_t new_cap;
    uint16_t *new_sample_nodes;

    if (need <= *sample_cap) {
        return 0;
    }

    new_cap = (*sample_cap > 0) ? *sample_cap : 4096;
    while (new_cap < need) {
        if (new_cap > (SIZE_MAX / 2)) {
            return -1;
        }
        new_cap *= 2;
    }

    new_sample_nodes = (uint16_t *)realloc(index->sample_nodes, sizeof(uint16_t) * new_cap);
    if (new_sample_nodes == NULL) {
        return -1;
    }
    index->sample_nodes = new_sample_nodes;
    *sample_cap = new_cap;
    return 0;
}

void free_kmv_grid_index(KmvGridIndex *index) {
    if (index == NULL) {
        return;
    }

    free(index->row_offset);
    free(index->row_sample_offset);
    free(index->group_sample_offset);
    free(index->group_id);
    free(index->group_sample_len);
    free(index->sample_nodes);
    free(index->priority_cache);
    free(index->node_to_grid);
    free(index->active_size);
    free(index->active_nodes);
    free(index->candidate_group_seen);
    free(index->candidate_touched_groups);
    free(index->candidate_size);
    free(index->candidate_nodes);
    free(index->need_cache);
    free(index->delta_count);
    free(index->merge_nodes);
    free(index->merge_join_cur);
    free(index->merge_join_end);
    free(index->kway_arrays);
    free(index->kway_lengths);
    free(index->kway_heap_nodes);
    free(index->kway_heap_src);
    free(index->kway_heap_pos);
    memset(index, 0, sizeof(*index));
}

int build_kmv_grid_index(
    const Dataset *data,
    const KmvIndex *node_index,
    KmvGridIndex *index
) {
    int num_groups;
    int num_grids;
    int total_rows;
    unsigned int *group_mark = NULL;
    unsigned int group_stamp = 0;
    int *touched_groups = NULL;
    uint16_t *kmv_size = NULL;
    uint16_t *kmv_node = NULL;
    uint16_t *merge_nodes = NULL;
    uint16_t *node_to_grid = NULL;
    unsigned long long total_touched_groups = 0;
    unsigned long long total_entries = 0;
    int max_touched_groups = 0;
    size_t group_cap;
    size_t sample_cap;
    size_t peak_dynamic_bytes = 0;
    size_t row_offset_bytes;
    size_t row_sample_offset_bytes;
    size_t group_sample_offset_bytes;
    size_t group_id_bytes;
    size_t group_sample_len_bytes;
    size_t sample_node_bytes;
    size_t priority_cache_bytes;
    size_t node_to_grid_bytes;
    size_t active_size_bytes;
    size_t active_node_bytes;
    size_t candidate_group_seen_bytes;
    size_t candidate_touched_groups_bytes;
    size_t candidate_size_bytes;
    size_t candidate_node_bytes;
    size_t need_cache_bytes;
    size_t delta_count_bytes;
    size_t merge_node_bytes;
    size_t merge_join_cursor_bytes;
    size_t kway_array_bytes;
    size_t kway_length_bytes;
    size_t kway_heap_node_bytes;
    size_t kway_heap_src_bytes;
    size_t kway_heap_pos_bytes;
    size_t persistent_total_bytes;
    size_t scratch_bytes;
    size_t build_peak_total_bytes;
    int w;
    int gid;
    clock_t t0;
    clock_t t1;

    if (data == NULL || node_index == NULL || index == NULL) {
        return -1;
    }

    memset(index, 0, sizeof(*index));

    num_groups = data->groups.num_groups;
    num_grids = data->grids.num_grids;
    total_rows = node_index->W * num_grids;

    row_offset_bytes = sizeof(uint32_t) * (size_t)(total_rows + 1);
    index->row_offset = (uint32_t *)malloc(row_offset_bytes);
    row_sample_offset_bytes = sizeof(uint32_t) * (size_t)(total_rows + 1);
    index->row_sample_offset = (uint32_t *)malloc(row_sample_offset_bytes);
    if (index->row_offset == NULL || index->row_sample_offset == NULL) {
        return -1;
    }

    priority_cache_bytes = sizeof(uint32_t) * (size_t)node_index->priority_cache_count;
    if (node_index->priority_cache_count > 0) {
        index->priority_cache = (uint32_t *)malloc(priority_cache_bytes);
        if (index->priority_cache == NULL) {
            free_kmv_grid_index(index);
            return -1;
        }
        memcpy(index->priority_cache, node_index->priority_cache, priority_cache_bytes);
    }

    node_to_grid_bytes = sizeof(uint16_t) * (size_t)node_index->num_nodes;
    node_to_grid = (uint16_t *)malloc(node_to_grid_bytes);
    if (node_to_grid == NULL) {
        free_kmv_grid_index(index);
        return -1;
    }
    {
        int i;
        for (i = 0; i < node_index->num_nodes; i++) {
            node_to_grid[i] = GRID_NONE_U16;
        }
    }
    for (gid = 0; gid < num_grids; gid++) {
        int begin = data->grids.member_start[gid];
        int end = data->grids.member_start[gid + 1];
        int p;
        for (p = begin; p < end; p++) {
            int u = data->grids.members_flat[p];
            node_to_grid[u] = (uint16_t)gid;
        }
    }
    index->node_to_grid = node_to_grid;

    group_cap = (total_rows > 1024) ? (size_t)total_rows : 1024;
    sample_cap = (size_t)total_rows * (size_t)((node_index->build_k < 4) ? node_index->build_k : 4);
    if (sample_cap < 4096) sample_cap = 4096;

    index->group_id = (uint16_t *)malloc(sizeof(uint16_t) * group_cap);
    index->group_sample_offset = (uint32_t *)malloc(sizeof(uint32_t) * group_cap);
    index->group_sample_len = (uint16_t *)malloc(sizeof(uint16_t) * group_cap);
    index->sample_nodes = (uint16_t *)malloc(sizeof(uint16_t) * sample_cap);
    group_mark = (unsigned int *)calloc((size_t)num_groups, sizeof(unsigned int));
    touched_groups = (int *)malloc(sizeof(int) * (size_t)num_groups);
    kmv_size = (uint16_t *)calloc((size_t)num_groups, sizeof(uint16_t));
    kmv_node = (uint16_t *)malloc(sizeof(uint16_t) * (size_t)num_groups * (size_t)node_index->build_k);
    merge_nodes = (uint16_t *)malloc(sizeof(uint16_t) * (size_t)node_index->build_k);

    if (index->group_id == NULL || index->group_sample_offset == NULL ||
        index->group_sample_len == NULL || index->sample_nodes == NULL ||
        group_mark == NULL || touched_groups == NULL || kmv_size == NULL ||
        kmv_node == NULL || merge_nodes == NULL) {
        free_grid_build_buffers(group_mark, touched_groups, kmv_size, kmv_node, merge_nodes);
        free_kmv_grid_index(index);
        return -1;
    }

    peak_dynamic_bytes =
        sizeof(uint32_t) * group_cap +
        sizeof(uint16_t) * group_cap +
        sizeof(uint16_t) * group_cap +
        sizeof(uint16_t) * sample_cap;

    t0 = clock();
    {
        size_t row_idx = 0;
        size_t group_cursor = 0;
        size_t sample_cursor = 0;

        for (w = 0; w < node_index->W; w++) {
            for (gid = 0; gid < num_grids; gid++, row_idx++) {
                int grid_member_begin = data->grids.member_start[gid];
                int grid_member_end = data->grids.member_start[gid + 1];
                int touched_count = 0;
                int member_pos;

                index->row_offset[row_idx] = (uint32_t)group_cursor;
                index->row_sample_offset[row_idx] = (uint32_t)sample_cursor;

                group_stamp++;
                if (group_stamp == 0) {
                    memset(group_mark, 0, sizeof(unsigned int) * (size_t)num_groups);
                    group_stamp = 1;
                }

                for (member_pos = grid_member_begin; member_pos < grid_member_end; member_pos++) {
                    int u = data->grids.members_flat[member_pos];
                    size_t node_row = (size_t)w * (size_t)node_index->num_nodes + (size_t)u;
                    uint32_t begin = node_index->source_offset[node_row];
                    uint32_t end = node_index->source_offset[node_row + 1];
                    uint32_t sample_pos = node_index->row_sample_offset[node_row];
                    uint32_t p;

                    for (p = begin; p < end; p++) {
                        int g = (int)node_index->group_id[p];
                        int base = g * node_index->build_k;
                        uint16_t q = node_index->group_sample_len[p];

                        if (q == 0) {
                            continue;
                        }

                        if (group_mark[g] != group_stamp) {
                            group_mark[g] = group_stamp;
                            kmv_size[g] = 0;
                            touched_groups[touched_count++] = g;
                        }

                        if (kmv_size[g] == 0) {
                            memcpy(kmv_node + base,
                                   node_index->sample_nodes + sample_pos,
                                   sizeof(uint16_t) * (size_t)q);
                            kmv_size[g] = q;
                            sample_pos += q;
                            continue;
                        }

                        if (kmv_size[g] == (uint16_t)node_index->build_k &&
                            grid_compare_nodes(index->priority_cache,
                                               node_index->sample_nodes[sample_pos],
                                               kmv_node[base + (size_t)kmv_size[g] - 1]) >= 0) {
                            sample_pos += q;
                            continue;
                        }

                        if (q == 1) {
                            kmv_size[g] = grid_insert_one_sorted(
                                index->priority_cache,
                                kmv_node + base,
                                kmv_size[g],
                                node_index->sample_nodes[sample_pos],
                                node_index->build_k
                            );
                            sample_pos += 1;
                            continue;
                        }

                        if (q == 2) {
                            kmv_size[g] = grid_insert_one_sorted(
                                index->priority_cache,
                                kmv_node + base,
                                kmv_size[g],
                                node_index->sample_nodes[sample_pos],
                                node_index->build_k
                            );
                            kmv_size[g] = grid_insert_one_sorted(
                                index->priority_cache,
                                kmv_node + base,
                                kmv_size[g],
                                node_index->sample_nodes[sample_pos + 1],
                                node_index->build_k
                            );
                            sample_pos += 2;
                            continue;
                        }

                        kmv_size[g] = grid_union_sorted(
                            index->priority_cache,
                            kmv_node + base,
                            kmv_size[g],
                            node_index->sample_nodes + sample_pos,
                            q,
                            merge_nodes,
                            node_index->build_k
                        );
                        memcpy(kmv_node + base, merge_nodes,
                               sizeof(uint16_t) * (size_t)kmv_size[g]);
                        sample_pos += q;
                    }
                }

                total_touched_groups += (unsigned long long)touched_count;
                if (touched_count > max_touched_groups) {
                    max_touched_groups = touched_count;
                }

                if (ensure_group_storage_capacity(index, &group_cap, group_cursor + (size_t)touched_count) != 0) {
                    free_grid_build_buffers(group_mark, touched_groups, kmv_size, kmv_node, merge_nodes);
                    free_kmv_grid_index(index);
                    return -1;
                }

                if (peak_dynamic_bytes <
                    (sizeof(uint32_t) * group_cap +
                     sizeof(uint16_t) * group_cap +
                     sizeof(uint16_t) * group_cap +
                     sizeof(uint16_t) * sample_cap)) {
                    peak_dynamic_bytes =
                        sizeof(uint32_t) * group_cap +
                        sizeof(uint16_t) * group_cap +
                        sizeof(uint16_t) * group_cap +
                        sizeof(uint16_t) * sample_cap;
                }

                {
                    int i;
                    qsort(touched_groups, (size_t)touched_count, sizeof(int), compare_group_id_int);
                    for (i = 0; i < touched_count; i++) {
                        int g = touched_groups[i];
                        int base = g * node_index->build_k;
                        uint16_t sz = kmv_size[g];
                        int t;

                        total_entries += (unsigned long long)sz;
                        if (ensure_sample_storage_capacity(index, &sample_cap, sample_cursor + (size_t)sz) != 0) {
                            free_grid_build_buffers(group_mark, touched_groups, kmv_size, kmv_node, merge_nodes);
                            free_kmv_grid_index(index);
                            return -1;
                        }

                        if (peak_dynamic_bytes <
                            (sizeof(uint32_t) * group_cap +
                             sizeof(uint16_t) * group_cap +
                             sizeof(uint16_t) * group_cap +
                             sizeof(uint16_t) * sample_cap)) {
                            peak_dynamic_bytes =
                                sizeof(uint32_t) * group_cap +
                                sizeof(uint16_t) * group_cap +
                                sizeof(uint16_t) * group_cap +
                                sizeof(uint16_t) * sample_cap;
                        }

                        index->group_sample_offset[group_cursor] = (uint32_t)sample_cursor;
                        index->group_id[group_cursor] = (uint16_t)g;
                        index->group_sample_len[group_cursor] = sz;
                        for (t = 0; t < (int)sz; t++) {
                            index->sample_nodes[sample_cursor++] = kmv_node[base + t];
                        }
                        group_cursor++;
                    }
                }
            }
        }

        index->row_offset[row_idx] = (uint32_t)group_cursor;
        index->row_sample_offset[row_idx] = (uint32_t)sample_cursor;
        index->profile.materialized_group_count = group_cursor;
        index->profile.materialized_sample_count = sample_cursor;
    }
    t1 = clock();

    group_sample_offset_bytes = sizeof(uint32_t) * (size_t)index->profile.materialized_group_count;
    group_id_bytes = sizeof(uint16_t) * (size_t)index->profile.materialized_group_count;
    group_sample_len_bytes = sizeof(uint16_t) * (size_t)index->profile.materialized_group_count;
    sample_node_bytes = sizeof(uint16_t) * (size_t)index->profile.materialized_sample_count;

    if (index->profile.materialized_group_count > 0) {
        uint32_t *new_group_sample_offset = (uint32_t *)realloc(index->group_sample_offset, group_sample_offset_bytes);
        uint16_t *new_group_id = (uint16_t *)realloc(index->group_id, group_id_bytes);
        uint16_t *new_group_sample_len = (uint16_t *)realloc(index->group_sample_len, group_sample_len_bytes);
        if (new_group_sample_offset != NULL) index->group_sample_offset = new_group_sample_offset;
        if (new_group_id != NULL) index->group_id = new_group_id;
        if (new_group_sample_len != NULL) index->group_sample_len = new_group_sample_len;
    }
    if (index->profile.materialized_sample_count > 0) {
        uint16_t *new_sample_nodes = (uint16_t *)realloc(index->sample_nodes, sample_node_bytes);
        if (new_sample_nodes != NULL) index->sample_nodes = new_sample_nodes;
    }

    free_grid_build_buffers(group_mark, touched_groups, kmv_size, kmv_node, merge_nodes);

    active_size_bytes = sizeof(uint16_t) * (size_t)node_index->W * (size_t)num_groups;
    active_node_bytes = sizeof(uint16_t) * (size_t)node_index->W * (size_t)num_groups * (size_t)node_index->build_k;
    candidate_group_seen_bytes = sizeof(unsigned int) * (size_t)num_groups;
    candidate_touched_groups_bytes = sizeof(int) * (size_t)num_groups;
    candidate_size_bytes = sizeof(uint16_t) * (size_t)num_groups;
    candidate_node_bytes = sizeof(uint16_t) * (size_t)num_groups * (size_t)node_index->build_k;
    need_cache_bytes = sizeof(int) * (size_t)num_groups;
    delta_count_bytes = sizeof(int) * (size_t)num_groups;
    merge_node_bytes = sizeof(uint16_t) * (size_t)node_index->build_k;
    merge_join_cursor_bytes = sizeof(uint32_t) * (size_t)num_grids * 2u;
    kway_array_bytes = sizeof(uint16_t *) * (size_t)num_grids;
    kway_length_bytes = sizeof(uint16_t) * (size_t)num_grids;
    kway_heap_node_bytes = sizeof(uint16_t) * (size_t)num_grids;
    kway_heap_src_bytes = sizeof(int) * (size_t)num_grids;
    kway_heap_pos_bytes = sizeof(uint16_t) * (size_t)num_grids;
    index->active_size = (uint16_t *)calloc((size_t)node_index->W * (size_t)num_groups, sizeof(uint16_t));
    index->active_nodes = (uint16_t *)calloc((size_t)node_index->W * (size_t)num_groups * (size_t)node_index->build_k, sizeof(uint16_t));
    index->candidate_group_seen = (unsigned int *)calloc((size_t)num_groups, sizeof(unsigned int));
    index->candidate_touched_groups = (int *)malloc(sizeof(int) * (size_t)num_groups);
    index->candidate_size = (uint16_t *)calloc((size_t)num_groups, sizeof(uint16_t));
    index->candidate_nodes = (uint16_t *)malloc(sizeof(uint16_t) * (size_t)num_groups * (size_t)node_index->build_k);
    index->need_cache = (int *)malloc(sizeof(int) * (size_t)num_groups);
    index->delta_count = (int *)malloc(sizeof(int) * (size_t)num_groups);
    index->merge_nodes = (uint16_t *)malloc(sizeof(uint16_t) * (size_t)node_index->build_k);
    index->merge_join_cur = (uint32_t *)malloc(sizeof(uint32_t) * (size_t)num_grids);
    index->merge_join_end = (uint32_t *)malloc(sizeof(uint32_t) * (size_t)num_grids);
    index->kway_arrays = (const uint16_t **)malloc(sizeof(uint16_t *) * (size_t)num_grids);
    index->kway_lengths = (uint16_t *)malloc(sizeof(uint16_t) * (size_t)num_grids);
    index->kway_heap_nodes = (uint16_t *)malloc(sizeof(uint16_t) * (size_t)num_grids);
    index->kway_heap_src = (int *)malloc(sizeof(int) * (size_t)num_grids);
    index->kway_heap_pos = (uint16_t *)malloc(sizeof(uint16_t) * (size_t)num_grids);
    if (index->active_size == NULL || index->active_nodes == NULL ||
        index->candidate_group_seen == NULL || index->candidate_touched_groups == NULL ||
        index->candidate_size == NULL || index->candidate_nodes == NULL ||
        index->need_cache == NULL || index->delta_count == NULL || index->merge_nodes == NULL ||
        index->merge_join_cur == NULL || index->merge_join_end == NULL ||
        index->kway_arrays == NULL || index->kway_lengths == NULL ||
        index->kway_heap_nodes == NULL || index->kway_heap_src == NULL ||
        index->kway_heap_pos == NULL) {
        free_kmv_grid_index(index);
        return -1;
    }

    scratch_bytes =
        sizeof(unsigned int) * (size_t)num_groups +
        sizeof(int) * (size_t)num_groups +
        sizeof(uint16_t) * (size_t)num_groups +
        sizeof(uint16_t) * (size_t)num_groups * (size_t)node_index->build_k +
        sizeof(uint16_t) * (size_t)node_index->build_k +
        merge_join_cursor_bytes +
        kway_array_bytes +
        kway_length_bytes +
        kway_heap_node_bytes +
        kway_heap_src_bytes +
        kway_heap_pos_bytes;

    persistent_total_bytes =
        row_offset_bytes +
        row_sample_offset_bytes +
        group_sample_offset_bytes +
        group_id_bytes +
        group_sample_len_bytes +
        sample_node_bytes +
        priority_cache_bytes +
        node_to_grid_bytes +
        active_size_bytes +
        active_node_bytes +
        candidate_group_seen_bytes +
        candidate_touched_groups_bytes +
        candidate_size_bytes +
        candidate_node_bytes +
        need_cache_bytes +
        delta_count_bytes +
        merge_node_bytes +
        merge_join_cursor_bytes +
        kway_array_bytes +
        kway_length_bytes +
        kway_heap_node_bytes +
        kway_heap_src_bytes +
        kway_heap_pos_bytes;

    build_peak_total_bytes =
        row_offset_bytes + priority_cache_bytes + node_to_grid_bytes + peak_dynamic_bytes + scratch_bytes;
    if (persistent_total_bytes > build_peak_total_bytes) {
        build_peak_total_bytes = persistent_total_bytes;
    }

    index->build_k = node_index->build_k;
    index->W = node_index->W;
    index->num_grids = num_grids;
    index->num_groups = num_groups;
    index->total_rows = total_rows;
    index->priority_cache_count = node_index->priority_cache_count;
    index->need_cache_theta = 0.0;
    index->need_cache_valid = 0;

    index->profile.build_k = node_index->build_k;
    index->profile.W = node_index->W;
    index->profile.num_grids = num_grids;
    index->profile.num_groups = num_groups;
    index->profile.total_rows = total_rows;
    index->profile.total_touched_groups = total_touched_groups;
    index->profile.total_entries = total_entries;
    index->profile.max_touched_groups_per_row = max_touched_groups;
    index->profile.avg_touched_groups_per_row = (double)total_touched_groups / (double)total_rows;
    index->profile.base_node_build_sec = node_index->profile.build_total_sec;
    index->profile.aggregate_runtime_sec = elapsed_sec(t0, t1);
    index->profile.build_total_sec = index->profile.base_node_build_sec + index->profile.aggregate_runtime_sec;
    index->profile.row_offset_bytes = row_offset_bytes;
    index->profile.row_sample_offset_bytes = row_sample_offset_bytes;
    index->profile.group_sample_offset_bytes = group_sample_offset_bytes;
    index->profile.group_id_bytes = group_id_bytes;
    index->profile.group_sample_len_bytes = group_sample_len_bytes;
    index->profile.sample_node_bytes = sample_node_bytes;
    index->profile.priority_cache_bytes = priority_cache_bytes;
    index->profile.node_to_grid_bytes = node_to_grid_bytes;
    index->profile.active_size_bytes = active_size_bytes;
    index->profile.active_node_bytes = active_node_bytes;
    index->profile.candidate_group_seen_bytes = candidate_group_seen_bytes;
    index->profile.candidate_touched_groups_bytes = candidate_touched_groups_bytes;
    index->profile.candidate_size_bytes = candidate_size_bytes;
    index->profile.candidate_node_bytes = candidate_node_bytes;
    index->profile.need_cache_bytes = need_cache_bytes;
    index->profile.delta_count_bytes = delta_count_bytes;
    index->profile.merge_node_bytes = merge_node_bytes;
    index->profile.merge_join_cursor_bytes = merge_join_cursor_bytes;
    index->profile.kway_array_bytes = kway_array_bytes;
    index->profile.kway_length_bytes = kway_length_bytes;
    index->profile.kway_heap_node_bytes = kway_heap_node_bytes;
    index->profile.kway_heap_src_bytes = kway_heap_src_bytes;
    index->profile.kway_heap_pos_bytes = kway_heap_pos_bytes;
    index->profile.persistent_total_bytes = persistent_total_bytes;
    index->profile.scratch_bytes = scratch_bytes;
    index->profile.build_peak_total_bytes = build_peak_total_bytes;

    return 0;
}
