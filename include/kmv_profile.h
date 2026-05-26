#ifndef KMV_PROFILE_H
#define KMV_PROFILE_H

#include "types.h"
#include <stddef.h>
#include <stdint.h>

typedef struct {
    int build_k;
    int W;
    int num_nodes;
    int num_groups;
    int total_rows;

    unsigned long long total_touched_groups;
    unsigned long long total_group_node_hits;
    unsigned long long total_entries;

    int max_touched_groups_per_row;
    unsigned long long max_group_node_hits_per_row;

    double avg_touched_groups_per_row;
    double avg_group_node_hits_per_row;

    double profile_runtime_sec;
    double materialize_runtime_sec;
    double build_total_sec;

    unsigned long long materialized_group_count;
    unsigned long long materialized_sample_count;

    size_t source_offset_bytes;
    size_t group_id_bytes;
    size_t row_sample_offset_bytes;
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
} KmvSparseGroupProfile;

struct KmvIndex {
    KmvSparseGroupProfile profile;

    int build_k;
    int W;
    int num_nodes;
    int num_groups;
    int total_rows;

    uint32_t *source_offset;
    uint16_t *group_id;
    uint32_t *row_sample_offset;
    uint16_t *group_sample_len;
    uint16_t *sample_nodes;
    uint32_t *priority_cache;
    int priority_cache_count;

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
};

int build_kmv_index(
    const Dataset *data,
    const SamplingResult *sampling,
    int build_k,
    KmvIndex *index
);

void free_kmv_index(KmvIndex *index);

#endif
