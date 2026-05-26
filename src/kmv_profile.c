#include "kmv_profile.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double elapsed_sec(clock_t t0, clock_t t1) {
    return (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
}

static uint32_t mix32(uint32_t x) {
    x ^= x >> 16;
    x *= 0x7feb352du;
    x ^= x >> 15;
    x *= 0x846ca68bu;
    x ^= x >> 16;
    return x;
}

static void sort_kmv_pairs(uint32_t *hashes, uint16_t *nodes, uint16_t size) {
    int i;

    for (i = 1; i < (int)size; i++) {
        uint32_t cur_hash = hashes[i];
        uint16_t cur_node = nodes[i];
        int j = i - 1;

        while (j >= 0 &&
               (hashes[j] > cur_hash ||
                (hashes[j] == cur_hash && nodes[j] > cur_node))) {
            hashes[j + 1] = hashes[j];
            nodes[j + 1] = nodes[j];
            j--;
        }

        hashes[j + 1] = cur_hash;
        nodes[j + 1] = cur_node;
    }
}

static void free_build_buffers(
    unsigned int *visited_mark,
    unsigned int *group_mark,
    int *queue,
    int *group_count,
    int *touched_groups,
    uint16_t *kmv_size,
    uint32_t *kmv_hash,
    uint16_t *kmv_node,
    uint16_t *node_local_index
) {
    free(visited_mark);
    free(group_mark);
    free(queue);
    free(group_count);
    free(touched_groups);
    free(kmv_size);
    free(kmv_hash);
    free(kmv_node);
    free(node_local_index);
}

static size_t kmv_dynamic_storage_bytes(size_t group_cap, size_t sample_cap) {
    return sizeof(uint16_t) * group_cap +
           sizeof(uint16_t) * group_cap +
           sizeof(uint16_t) * sample_cap;
}

static int ensure_group_storage_capacity(
    KmvIndex *index,
    size_t *group_cap,
    size_t sample_cap,
    size_t need
) {
    size_t new_cap;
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
    if (new_group_id == NULL) {
        return -1;
    }
    index->group_id = new_group_id;

    new_group_sample_len = (uint16_t *)realloc(index->group_sample_len, sizeof(uint16_t) * new_cap);
    if (new_group_sample_len == NULL) {
        return -1;
    }
    index->group_sample_len = new_group_sample_len;

    (void)sample_cap;
    *group_cap = new_cap;
    return 0;
}

static int ensure_sample_storage_capacity(
    KmvIndex *index,
    size_t group_cap,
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

    (void)group_cap;
    *sample_cap = new_cap;
    return 0;
}

static void bfs_group_kmv_world_source(
    const Dataset *data,
    const SamplingResult *sampling,
    int w,
    int source,
    unsigned int *visited_mark,
    unsigned int *visit_stamp,
    int *queue,
    unsigned int *group_mark,
    unsigned int *group_stamp,
    int *group_count,
    int *touched_groups,
    uint16_t *kmv_size,
    uint32_t *kmv_hash,
    uint16_t *kmv_node,
    const uint16_t *node_local_index,
    int build_k,
    int *touched_count_out,
    unsigned long long *group_node_hits_out
) {
    int head = 0;
    int tail = 0;
    int touched_count = 0;
    unsigned long long group_node_hits = 0;

    (*visit_stamp)++;
    if (*visit_stamp == 0) {
        memset(visited_mark, 0, sizeof(unsigned int) * (size_t)(data->graph.max_user_id + 1));
        *visit_stamp = 1;
    }

    (*group_stamp)++;
    if (*group_stamp == 0) {
        memset(group_mark, 0, sizeof(unsigned int) * (size_t)data->groups.num_groups);
        *group_stamp = 1;
    }

    visited_mark[source] = *visit_stamp;
    queue[tail++] = source;

    while (head < tail) {
        int u = queue[head++];
        int g = data->groups.node_to_group[u];
        int p;

        if (g >= 0) {
            uint16_t local_id = node_local_index[u];
            uint32_t h = mix32((uint32_t)local_id);
            int base = g * build_k;
            uint16_t sz;

            if (group_mark[g] != *group_stamp) {
                group_mark[g] = *group_stamp;
                group_count[g] = 0;
                kmv_size[g] = 0;
                touched_groups[touched_count++] = g;
            }
            group_count[g] += 1;
            group_node_hits += 1;

            sz = kmv_size[g];
            if (sz < build_k) {
                kmv_hash[base + sz] = h;
                kmv_node[base + sz] = local_id;
                kmv_size[g] = (uint16_t)(sz + 1);
            } else {
                int max_pos = 0;
                uint32_t max_hash = kmv_hash[base];
                int t;

                for (t = 1; t < build_k; t++) {
                    uint32_t cur = kmv_hash[base + t];
                    if (cur > max_hash) {
                        max_hash = cur;
                        max_pos = t;
                    }
                }

                if (h < max_hash) {
                    kmv_hash[base + max_pos] = h;
                    kmv_node[base + max_pos] = local_id;
                }
            }
        }

        for (p = data->graph.out_start[u]; p < data->graph.out_start[u + 1]; p++) {
            int edge_id = data->graph.out_edge_id[p];
            int v = data->graph.out_dst[p];

            if (!sampling->live_mask[w][edge_id]) {
                continue;
            }

            if (visited_mark[v] != *visit_stamp) {
                visited_mark[v] = *visit_stamp;
                queue[tail++] = v;
            }
        }
    }

    *touched_count_out = touched_count;
    *group_node_hits_out = group_node_hits;
}

void free_kmv_index(KmvIndex *index) {
    if (index == NULL) {
        return;
    }

    free(index->source_offset);
    free(index->group_id);
    free(index->row_sample_offset);
    free(index->group_sample_len);
    free(index->sample_nodes);
    free(index->priority_cache);
    free(index->active_size);
    free(index->active_nodes);
    free(index->candidate_group_seen);
    free(index->candidate_touched_groups);
    free(index->candidate_size);
    free(index->candidate_nodes);
    free(index->need_cache);
    free(index->delta_count);
    free(index->merge_nodes);

    memset(index, 0, sizeof(*index));
}

int build_kmv_index(
    const Dataset *data,
    const SamplingResult *sampling,
    int build_k,
    KmvIndex *index
) {
    int num_nodes;
    int num_groups;
    int total_rows;
    int priority_cache_count = 0;

    unsigned int *visited_mark = NULL;
    unsigned int *group_mark = NULL;
    unsigned int visit_stamp = 0;
    unsigned int group_stamp = 0;
    int *queue = NULL;
    int *group_count = NULL;
    int *touched_groups = NULL;
    uint16_t *kmv_size = NULL;
    uint32_t *kmv_hash = NULL;
    uint16_t *kmv_node = NULL;
    uint16_t *node_local_index = NULL;

    unsigned long long total_touched_groups = 0;
    unsigned long long total_group_node_hits = 0;
    unsigned long long total_entries = 0;

    int max_touched_groups = 0;
    unsigned long long max_group_node_hits = 0;

    int w;
    int source;
    clock_t t0;
    clock_t t1;
    clock_t t2;
    clock_t t3;

    size_t group_cap;
    size_t sample_cap;
    size_t peak_dynamic_bytes = 0;
    size_t source_offset_bytes;
    size_t row_sample_offset_bytes;
    size_t group_id_bytes;
    size_t group_sample_len_bytes;
    size_t sample_node_bytes;
    size_t priority_cache_bytes;
    size_t active_size_bytes;
    size_t active_node_bytes;
    size_t candidate_group_seen_bytes;
    size_t candidate_touched_groups_bytes;
    size_t candidate_size_bytes;
    size_t candidate_node_bytes;
    size_t need_cache_bytes;
    size_t delta_count_bytes;
    size_t merge_node_bytes;
    size_t persistent_total_bytes;
    size_t scratch_bytes;
    size_t build_peak_total_bytes;

    if (data == NULL || sampling == NULL || index == NULL || build_k <= 0 || build_k > 65535) {
        return -1;
    }

    memset(index, 0, sizeof(*index));

    num_nodes = data->graph.max_user_id + 1;
    num_groups = data->groups.num_groups;
    total_rows = sampling->W * num_nodes;

    source_offset_bytes = sizeof(uint32_t) * (size_t)(total_rows + 1);
    index->source_offset = (uint32_t *)malloc(source_offset_bytes);
    row_sample_offset_bytes = sizeof(uint32_t) * (size_t)(total_rows + 1);
    index->row_sample_offset = (uint32_t *)malloc(row_sample_offset_bytes);
    if (index->source_offset == NULL || index->row_sample_offset == NULL) {
        return -1;
    }

    group_cap = (total_rows > 1024) ? (size_t)total_rows : 1024;
    sample_cap = (size_t)total_rows * (size_t)((build_k < 4) ? build_k : 4);
    if (sample_cap < 4096) {
        sample_cap = 4096;
    }

    index->group_id = (uint16_t *)malloc(sizeof(uint16_t) * group_cap);
    index->group_sample_len = (uint16_t *)malloc(sizeof(uint16_t) * group_cap);
    index->sample_nodes = (uint16_t *)malloc(sizeof(uint16_t) * sample_cap);

    visited_mark = (unsigned int *)calloc((size_t)num_nodes, sizeof(unsigned int));
    group_mark = (unsigned int *)calloc((size_t)num_groups, sizeof(unsigned int));
    queue = (int *)malloc(sizeof(int) * (size_t)num_nodes);
    group_count = (int *)malloc(sizeof(int) * (size_t)num_groups);
    touched_groups = (int *)malloc(sizeof(int) * (size_t)num_groups);
    kmv_size = (uint16_t *)calloc((size_t)num_groups, sizeof(uint16_t));
    kmv_hash = (uint32_t *)malloc(sizeof(uint32_t) * (size_t)num_groups * (size_t)build_k);
    kmv_node = (uint16_t *)malloc(sizeof(uint16_t) * (size_t)num_groups * (size_t)build_k);
    node_local_index = (uint16_t *)malloc(sizeof(uint16_t) * (size_t)num_nodes);

    if (node_local_index != NULL) {
        int g;
        for (g = 0; g < num_groups; g++) {
            int begin = data->groups.member_start[g];
            int end = data->groups.member_start[g + 1];
            int size = end - begin;
            int pos;

            if (size > 65535) {
                free_build_buffers(visited_mark, group_mark, queue, group_count, touched_groups,
                                   kmv_size, kmv_hash, kmv_node, node_local_index);
                free_kmv_index(index);
                return -1;
            }

            if (size > priority_cache_count) {
                priority_cache_count = size;
            }

            for (pos = 0; pos < size; pos++) {
                int node = data->groups.members_flat[begin + pos];
                node_local_index[node] = (uint16_t)pos;
            }
        }
    }

    priority_cache_bytes = sizeof(uint32_t) * (size_t)priority_cache_count;
    if (priority_cache_count > 0) {
        int i;
        index->priority_cache = (uint32_t *)malloc(priority_cache_bytes);
        if (index->priority_cache == NULL) {
            free_build_buffers(visited_mark, group_mark, queue, group_count, touched_groups,
                               kmv_size, kmv_hash, kmv_node, node_local_index);
            free_kmv_index(index);
            return -1;
        }
        for (i = 0; i < priority_cache_count; i++) {
            index->priority_cache[i] = mix32((uint32_t)i);
        }
    }

    if (index->group_id == NULL || index->group_sample_len == NULL || index->sample_nodes == NULL ||
        visited_mark == NULL || group_mark == NULL || queue == NULL ||
        group_count == NULL || touched_groups == NULL ||
        kmv_size == NULL || kmv_hash == NULL || kmv_node == NULL || node_local_index == NULL) {
        free_build_buffers(visited_mark, group_mark, queue, group_count, touched_groups,
                           kmv_size, kmv_hash, kmv_node, node_local_index);
        free_kmv_index(index);
        return -1;
    }

    peak_dynamic_bytes = kmv_dynamic_storage_bytes(group_cap, sample_cap);

    t0 = clock();

    {
        size_t row_idx = 0;
        size_t group_cursor = 0;
        size_t sample_cursor = 0;

        for (w = 0; w < sampling->W; w++) {
            for (source = 0; source < num_nodes; source++, row_idx++) {
                int touched_count = 0;
                unsigned long long group_node_hits = 0;
                int i;

                index->source_offset[row_idx] = (uint32_t)group_cursor;
                index->row_sample_offset[row_idx] = (uint32_t)sample_cursor;

                bfs_group_kmv_world_source(
                    data,
                    sampling,
                    w,
                    source,
                    visited_mark,
                    &visit_stamp,
                    queue,
                    group_mark,
                    &group_stamp,
                    group_count,
                    touched_groups,
                    kmv_size,
                    kmv_hash,
                    kmv_node,
                    node_local_index,
                    build_k,
                    &touched_count,
                    &group_node_hits
                );

                total_touched_groups += (unsigned long long)touched_count;
                total_group_node_hits += group_node_hits;

                if (touched_count > max_touched_groups) {
                    max_touched_groups = touched_count;
                }
                if (group_node_hits > max_group_node_hits) {
                    max_group_node_hits = group_node_hits;
                }

                if (ensure_group_storage_capacity(
                        index,
                        &group_cap,
                        sample_cap,
                        group_cursor + (size_t)touched_count) != 0) {
                    free_build_buffers(visited_mark, group_mark, queue, group_count, touched_groups,
                                       kmv_size, kmv_hash, kmv_node, node_local_index);
                    free_kmv_index(index);
                    return -1;
                }

                if (peak_dynamic_bytes < kmv_dynamic_storage_bytes(group_cap, sample_cap)) {
                    peak_dynamic_bytes = kmv_dynamic_storage_bytes(group_cap, sample_cap);
                }

                for (i = 0; i < touched_count; i++) {
                    int g = touched_groups[i];
                    int sz = kmv_size[g];
                    int base = g * build_k;
                    int t;

                    total_entries += (unsigned long long)sz;

                    if (ensure_sample_storage_capacity(
                            index,
                            group_cap,
                            &sample_cap,
                            sample_cursor + (size_t)sz) != 0) {
                        free_build_buffers(visited_mark, group_mark, queue, group_count, touched_groups,
                                           kmv_size, kmv_hash, kmv_node, node_local_index);
                        free_kmv_index(index);
                        return -1;
                    }

                    if (peak_dynamic_bytes < kmv_dynamic_storage_bytes(group_cap, sample_cap)) {
                        peak_dynamic_bytes = kmv_dynamic_storage_bytes(group_cap, sample_cap);
                    }

                    if (sz > 1) {
                        sort_kmv_pairs(kmv_hash + base, kmv_node + base, (uint16_t)sz);
                    }

                    index->group_id[group_cursor] = (uint16_t)g;
                    index->group_sample_len[group_cursor] = (uint16_t)sz;

                    for (t = 0; t < sz; t++) {
                        index->sample_nodes[sample_cursor++] = kmv_node[base + t];
                    }

                    group_cursor++;
                }
            }
        }

        index->source_offset[row_idx] = (uint32_t)group_cursor;
        index->row_sample_offset[row_idx] = (uint32_t)sample_cursor;
        index->profile.materialized_group_count = group_cursor;
        index->profile.materialized_sample_count = sample_cursor;
    }

    t1 = clock();

    t2 = clock();

    group_id_bytes = sizeof(uint16_t) * (size_t)index->profile.materialized_group_count;
    group_sample_len_bytes = sizeof(uint16_t) * (size_t)index->profile.materialized_group_count;
    sample_node_bytes = sizeof(uint16_t) * (size_t)index->profile.materialized_sample_count;

    if (index->profile.materialized_group_count > 0) {
        uint16_t *new_group_id =
            (uint16_t *)realloc(index->group_id, group_id_bytes);
        uint16_t *new_group_sample_len =
            (uint16_t *)realloc(index->group_sample_len, group_sample_len_bytes);
        if (new_group_id != NULL) {
            index->group_id = new_group_id;
        }
        if (new_group_sample_len != NULL) {
            index->group_sample_len = new_group_sample_len;
        }
    }

    if (index->profile.materialized_sample_count > 0) {
        uint16_t *new_sample_nodes =
            (uint16_t *)realloc(index->sample_nodes, sample_node_bytes);
        if (new_sample_nodes != NULL) {
            index->sample_nodes = new_sample_nodes;
        }
    }

    free_build_buffers(visited_mark, group_mark, queue, group_count, touched_groups,
                       kmv_size, kmv_hash, kmv_node, node_local_index);
    visited_mark = NULL;
    group_mark = NULL;
    queue = NULL;
    group_count = NULL;
    touched_groups = NULL;
    kmv_size = NULL;
    kmv_hash = NULL;
    kmv_node = NULL;
    node_local_index = NULL;

    active_size_bytes = sizeof(uint16_t) * (size_t)sampling->W * (size_t)num_groups;
    active_node_bytes = sizeof(uint16_t) * (size_t)sampling->W * (size_t)num_groups * (size_t)build_k;
    candidate_group_seen_bytes = sizeof(unsigned int) * (size_t)num_groups;
    candidate_touched_groups_bytes = sizeof(int) * (size_t)num_groups;
    candidate_size_bytes = sizeof(uint16_t) * (size_t)num_groups;
    candidate_node_bytes = sizeof(uint16_t) * (size_t)num_groups * (size_t)build_k;
    need_cache_bytes = sizeof(int) * (size_t)num_groups;
    delta_count_bytes = sizeof(int) * (size_t)num_groups;
    merge_node_bytes = sizeof(uint16_t) * (size_t)build_k;

    index->active_size = (uint16_t *)calloc((size_t)sampling->W * (size_t)num_groups, sizeof(uint16_t));
    index->active_nodes = (uint16_t *)calloc((size_t)sampling->W * (size_t)num_groups * (size_t)build_k, sizeof(uint16_t));
    index->candidate_group_seen = (unsigned int *)calloc((size_t)num_groups, sizeof(unsigned int));
    index->candidate_touched_groups = (int *)malloc(sizeof(int) * (size_t)num_groups);
    index->candidate_size = (uint16_t *)calloc((size_t)num_groups, sizeof(uint16_t));
    index->candidate_nodes = (uint16_t *)malloc(sizeof(uint16_t) * (size_t)num_groups * (size_t)build_k);
    index->need_cache = (int *)malloc(sizeof(int) * (size_t)num_groups);
    index->delta_count = (int *)malloc(sizeof(int) * (size_t)num_groups);
    index->merge_nodes = (uint16_t *)malloc(sizeof(uint16_t) * (size_t)build_k);

    if (index->active_size == NULL || index->active_nodes == NULL ||
        index->candidate_group_seen == NULL || index->candidate_touched_groups == NULL ||
        index->candidate_size == NULL || index->candidate_nodes == NULL ||
        index->need_cache == NULL ||
        index->delta_count == NULL || index->merge_nodes == NULL) {
        free_kmv_index(index);
        return -1;
    }

    t3 = clock();

    scratch_bytes =
        sizeof(unsigned int) * (size_t)num_nodes +
        sizeof(unsigned int) * (size_t)num_groups +
        sizeof(int) * (size_t)num_nodes +
        sizeof(int) * (size_t)num_groups +
        sizeof(int) * (size_t)num_groups +
        sizeof(uint16_t) * (size_t)num_groups +
        sizeof(uint32_t) * (size_t)num_groups * (size_t)build_k +
        sizeof(uint16_t) * (size_t)num_groups * (size_t)build_k +
        sizeof(uint16_t) * (size_t)num_nodes;

    persistent_total_bytes =
        source_offset_bytes +
        row_sample_offset_bytes +
        group_id_bytes +
        group_sample_len_bytes +
        sample_node_bytes +
        priority_cache_bytes +
        active_size_bytes +
        active_node_bytes +
        candidate_group_seen_bytes +
        candidate_touched_groups_bytes +
        candidate_size_bytes +
        candidate_node_bytes +
        need_cache_bytes +
        delta_count_bytes +
        merge_node_bytes;

    build_peak_total_bytes = source_offset_bytes + row_sample_offset_bytes + peak_dynamic_bytes + scratch_bytes;
    if (persistent_total_bytes > build_peak_total_bytes) {
        build_peak_total_bytes = persistent_total_bytes;
    }

    index->build_k = build_k;
    index->W = sampling->W;
    index->num_nodes = num_nodes;
    index->num_groups = num_groups;
    index->total_rows = total_rows;
    index->priority_cache_count = priority_cache_count;
    index->need_cache_theta = 0.0;
    index->need_cache_valid = 0;

    index->profile.build_k = build_k;
    index->profile.W = sampling->W;
    index->profile.num_nodes = num_nodes;
    index->profile.num_groups = num_groups;
    index->profile.total_rows = total_rows;
    index->profile.total_touched_groups = total_touched_groups;
    index->profile.total_group_node_hits = total_group_node_hits;
    index->profile.total_entries = total_entries;
    index->profile.max_touched_groups_per_row = max_touched_groups;
    index->profile.max_group_node_hits_per_row = max_group_node_hits;
    index->profile.avg_touched_groups_per_row =
        (double)total_touched_groups / (double)total_rows;
    index->profile.avg_group_node_hits_per_row =
        (double)total_group_node_hits / (double)total_rows;
    index->profile.profile_runtime_sec = elapsed_sec(t0, t1);
    index->profile.materialize_runtime_sec = elapsed_sec(t2, t3);
    index->profile.build_total_sec =
        index->profile.profile_runtime_sec + index->profile.materialize_runtime_sec;
    index->profile.source_offset_bytes = source_offset_bytes;
    index->profile.row_sample_offset_bytes = row_sample_offset_bytes;
    index->profile.group_id_bytes = group_id_bytes;
    index->profile.group_sample_len_bytes = group_sample_len_bytes;
    index->profile.sample_node_bytes = sample_node_bytes;
    index->profile.priority_cache_bytes = priority_cache_bytes;
    index->profile.active_size_bytes = active_size_bytes;
    index->profile.active_node_bytes = active_node_bytes;
    index->profile.candidate_group_seen_bytes = candidate_group_seen_bytes;
    index->profile.candidate_touched_groups_bytes = candidate_touched_groups_bytes;
    index->profile.candidate_size_bytes = candidate_size_bytes;
    index->profile.candidate_node_bytes = candidate_node_bytes;
    index->profile.need_cache_bytes = need_cache_bytes;
    index->profile.delta_count_bytes = delta_count_bytes;
    index->profile.merge_node_bytes = merge_node_bytes;
    index->profile.persistent_total_bytes = persistent_total_bytes;
    index->profile.scratch_bytes = scratch_bytes;
    index->profile.build_peak_total_bytes = build_peak_total_bytes;

    return 0;
}
