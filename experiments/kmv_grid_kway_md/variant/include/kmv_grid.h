#ifndef KMV_GRID_H
#define KMV_GRID_H

#include "types.h"
#include "kmv_profile.h"
#include <stddef.h>
#include <stdint.h>

typedef struct {
    int build_k;
    int W;
    int num_grids;
    int num_groups;
    int total_rows;

    unsigned long long total_touched_groups;
    unsigned long long total_entries;
    int max_touched_groups_per_row;
    double avg_touched_groups_per_row;

    double base_node_build_sec;
    double aggregate_runtime_sec;
    double build_total_sec;

    unsigned long long materialized_group_count;
    unsigned long long materialized_sample_count;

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
} KmvGridProfile;

struct KmvGridIndex {
    KmvGridProfile profile;

    int build_k;
    int W;
    int num_grids;
    int num_groups;
    int total_rows;

    uint32_t *row_offset;
    uint32_t *row_sample_offset;
    uint32_t *group_sample_offset;
    uint16_t *group_id;
    uint16_t *group_sample_len;
    uint16_t *sample_nodes;
    uint32_t *priority_cache;
    int priority_cache_count;
    uint16_t *node_to_grid;

    uint16_t *active_size;
    uint16_t *active_nodes;

    unsigned int candidate_group_stamp;
    unsigned int *candidate_group_seen;
    int *candidate_touched_groups;
    uint16_t *candidate_size;
    uint16_t *candidate_nodes;
    int *need_cache;
    double need_cache_theta;
    int need_cache_valid;

    int *delta_count;
    uint16_t *merge_nodes;
    uint32_t *merge_join_cur;
    uint32_t *merge_join_end;
    const uint16_t **kway_arrays;
    uint16_t *kway_lengths;
    uint16_t *kway_heap_nodes;
    int *kway_heap_src;
    uint16_t *kway_heap_pos;
};

typedef struct KmvGridIndex KmvGridIndex;

int build_kmv_grid_index(
    const Dataset *data,
    const KmvIndex *node_index,
    KmvGridIndex *index
);

void free_kmv_grid_index(KmvGridIndex *index);

#endif
