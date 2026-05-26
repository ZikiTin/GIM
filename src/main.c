#include "loader.h"
#include "sampling.h"
#include "algorithm.h"
#include "landmark.h"
#include "kmv_profile.h"
#include "kmv_grid.h"
#include <time.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

typedef struct {
    long long actual_fwd_entries;
    long long actual_rev_entries;

    size_t landmark_nodes_bytes;
    size_t node_to_landmark_id_bytes;
    size_t fwd_offset_bytes;
    size_t fwd_nodes_bytes;
    size_t rev_offset_bytes;
    size_t rev_landmarks_bytes;

    size_t landmark_seen_bytes;
    size_t node_seen_bytes;
    size_t group_seen_bytes;
    size_t chosen_landmarks_bytes;
    size_t touched_nodes_bytes;
    size_t touched_groups_bytes;
    size_t delta_count_bytes;

    size_t persistent_total_bytes;
    size_t build_temp_bytes;
    size_t build_peak_total_bytes;
} LandmarkSpaceSummary;

static double elapsed_sec(clock_t t0, clock_t t1) {
    return (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
}

static double bytes_to_mb(size_t bytes) {
    return (double)bytes / (1024.0 * 1024.0);
}

static void print_search_flow_summary(const TimingStats *timing) {
    double querying_sec;
    double accounted_sec;
    double other_sec;

    if (timing == NULL) {
        return;
    }

    querying_sec = timing->algorithm_total_sec;
    accounted_sec =
        timing->search_pool_init_sec +
        timing->first_round_eval_sec +
        timing->later_refresh_sec +
        timing->apply_update_sec;
    other_sec = querying_sec - accounted_sec;
    if (other_sec < 0.0 && other_sec > -1e-9) {
        other_sec = 0.0;
    }

    printf("querying_sec: %.6f\n", querying_sec);
    printf("  search_pool_init_sec: %.6f\n", timing->search_pool_init_sec);
    printf("  first_selection_sec: %.6f\n", timing->first_round_eval_sec);
    printf("    first_selection_candidates: %lld\n", timing->first_round_total_candidates);
    printf("    first_selection_exact_evals: %lld\n", timing->first_round_exact_evals);
    printf("  later_selection_sec: %.6f\n", timing->later_refresh_sec);
    printf("    later_selection_calls: %lld\n", timing->later_refresh_calls);
    printf("  selected_update_commit_sec: %.6f\n", timing->apply_update_sec);
    printf("  search_other_sec: %.6f\n", other_sec);
}

static void print_radius_hist_nonzero(
    const char *label,
    const long long *hist
) {
    int r;
    int printed = 0;

    if (label == NULL || hist == NULL) {
        return;
    }

    printf("    %s:", label);
    for (r = 0; r < KMV_RADIUS_HIST_BINS; r++) {
        if (hist[r] == 0) {
            continue;
        }
        if (!printed) {
            printf(" ");
            printed = 1;
        } else {
            printf(", ");
        }
        if (r == KMV_RADIUS_HIST_BINS - 1) {
            printf(">=%d=%lld", r, hist[r]);
        } else {
            printf("r=%d=%lld", r, hist[r]);
        }
    }
    if (!printed) {
        printf(" none");
    }
    printf("\n");
}

static void print_report_header(const char *title) {
    printf("\n=== %s ===\n", title);
}

static int budget_r_max_for_build(int budget, int c_value) {
    int r = 1;
    int best = 0;

    while (1) {
        int cost = 2 * r * r - 2 * r + 1 + c_value;
        if (cost > budget) {
            break;
        }
        best = r;
        r++;
    }

    return best;
}

static int grid_r_max_global_for_build(const GridSet *grids) {
    int i;
    int max_sum, min_sum, max_diff, min_diff;
    int diameter1, diameter2, diameter;

    if (grids == NULL || grids->num_grids <= 0) {
        return 0;
    }

    max_sum = min_sum = grids->meta[0].grid_x + grids->meta[0].grid_y;
    max_diff = min_diff = grids->meta[0].grid_x - grids->meta[0].grid_y;

    for (i = 1; i < grids->num_grids; i++) {
        int x = grids->meta[i].grid_x;
        int y = grids->meta[i].grid_y;
        int s = x + y;
        int d = x - y;

        if (s > max_sum) max_sum = s;
        if (s < min_sum) min_sum = s;
        if (d > max_diff) max_diff = d;
        if (d < min_diff) min_diff = d;
    }

    diameter1 = max_sum - min_sum;
    diameter2 = max_diff - min_diff;
    diameter = (diameter1 > diameter2) ? diameter1 : diameter2;

    return diameter + 1;
}

static int initial_theoretical_r_max(
    const Dataset *data,
    int budget,
    int c_value,
    int r_cap
) {
    int r_budget;
    int r_grid;
    int r_eff;

    if (data == NULL) {
        return 0;
    }

    r_budget = budget_r_max_for_build(budget, c_value);
    r_grid = grid_r_max_global_for_build(&data->grids);

    r_eff = r_budget;
    if (r_grid < r_eff) {
        r_eff = r_grid;
    }

    if (r_cap > 0 && r_cap < r_eff) {
        r_eff = r_cap;
    }

    return r_eff;
}

static void compute_landmark_space_summary(
    const LandmarkIndex *index,
    LandmarkSpaceSummary *summary
) {
    int wk;
    int wn;

    if (index == NULL || summary == NULL) {
        return;
    }

    memset(summary, 0, sizeof(*summary));

    wk = index->W * index->k;
    wn = index->W * index->num_nodes;

    summary->actual_fwd_entries =
        (index->fwd_offset != NULL) ? (long long)index->fwd_offset[wk] : 0;
    summary->actual_rev_entries =
        (index->rev_offset != NULL) ? (long long)index->rev_offset[wn] : 0;

    summary->landmark_nodes_bytes = sizeof(int) * (size_t)index->k;
    summary->node_to_landmark_id_bytes = sizeof(int) * (size_t)index->num_nodes;
    summary->fwd_offset_bytes = sizeof(int) * (size_t)(wk + 1);
    summary->fwd_nodes_bytes = sizeof(int) * (size_t)summary->actual_fwd_entries;
    summary->rev_offset_bytes = sizeof(int) * (size_t)(wn + 1);
    summary->rev_landmarks_bytes = sizeof(int) * (size_t)summary->actual_rev_entries;

    summary->landmark_seen_bytes = sizeof(unsigned int) * (size_t)index->k;
    summary->node_seen_bytes = sizeof(unsigned int) * (size_t)index->num_nodes;
    summary->group_seen_bytes = sizeof(unsigned int) * (size_t)index->num_groups;
    summary->chosen_landmarks_bytes = sizeof(int) * (size_t)index->k;
    summary->touched_nodes_bytes = sizeof(int) * (size_t)index->num_nodes;
    summary->touched_groups_bytes = sizeof(int) * (size_t)index->num_groups;
    summary->delta_count_bytes = sizeof(int) * (size_t)index->num_groups;

    summary->persistent_total_bytes =
        summary->landmark_nodes_bytes +
        summary->node_to_landmark_id_bytes +
        summary->fwd_offset_bytes +
        summary->fwd_nodes_bytes +
        summary->rev_offset_bytes +
        summary->rev_landmarks_bytes +
        summary->landmark_seen_bytes +
        summary->node_seen_bytes +
        summary->group_seen_bytes +
        summary->chosen_landmarks_bytes +
        summary->touched_nodes_bytes +
        summary->touched_groups_bytes +
        summary->delta_count_bytes;

    summary->build_temp_bytes =
        sizeof(int) * (size_t)(2 * wk) +
        sizeof(int) * (size_t)(2 * wn) +
        sizeof(unsigned char) * (size_t)index->num_nodes +
        sizeof(int) * (size_t)index->num_nodes;

    summary->build_peak_total_bytes =
        summary->persistent_total_bytes + summary->build_temp_bytes;
}

static void print_landmark_space_summary(const LandmarkSpaceSummary *summary) {
    if (summary == NULL) return;

    printf("=== Space Summary ===\n");
    printf("mode: landmark\n");
    printf("actual_fwd_entries: %lld\n", summary->actual_fwd_entries);
    printf("actual_rev_entries: %lld\n", summary->actual_rev_entries);
    printf("  landmark_nodes_bytes: %zu (%.3f MB)\n",
           summary->landmark_nodes_bytes, bytes_to_mb(summary->landmark_nodes_bytes));
    printf("  node_to_landmark_id_bytes: %zu (%.3f MB)\n",
           summary->node_to_landmark_id_bytes, bytes_to_mb(summary->node_to_landmark_id_bytes));
    printf("  fwd_offset_bytes: %zu (%.3f MB)\n",
           summary->fwd_offset_bytes, bytes_to_mb(summary->fwd_offset_bytes));
    printf("  fwd_nodes_bytes: %zu (%.3f MB)\n",
           summary->fwd_nodes_bytes, bytes_to_mb(summary->fwd_nodes_bytes));
    printf("  rev_offset_bytes: %zu (%.3f MB)\n",
           summary->rev_offset_bytes, bytes_to_mb(summary->rev_offset_bytes));
    printf("  rev_landmarks_bytes: %zu (%.3f MB)\n",
           summary->rev_landmarks_bytes, bytes_to_mb(summary->rev_landmarks_bytes));
    printf("  landmark_seen_bytes: %zu (%.3f MB)\n",
           summary->landmark_seen_bytes, bytes_to_mb(summary->landmark_seen_bytes));
    printf("  node_seen_bytes: %zu (%.3f MB)\n",
           summary->node_seen_bytes, bytes_to_mb(summary->node_seen_bytes));
    printf("  group_seen_bytes: %zu (%.3f MB)\n",
           summary->group_seen_bytes, bytes_to_mb(summary->group_seen_bytes));
    printf("  chosen_landmarks_bytes: %zu (%.3f MB)\n",
           summary->chosen_landmarks_bytes, bytes_to_mb(summary->chosen_landmarks_bytes));
    printf("  touched_nodes_bytes: %zu (%.3f MB)\n",
           summary->touched_nodes_bytes, bytes_to_mb(summary->touched_nodes_bytes));
    printf("  touched_groups_bytes: %zu (%.3f MB)\n",
           summary->touched_groups_bytes, bytes_to_mb(summary->touched_groups_bytes));
    printf("  delta_count_bytes: %zu (%.3f MB)\n",
           summary->delta_count_bytes, bytes_to_mb(summary->delta_count_bytes));
    printf("persistent_total_bytes: %zu (%.3f MB)\n",
           summary->persistent_total_bytes, bytes_to_mb(summary->persistent_total_bytes));
    printf("build_temp_bytes: %zu (%.3f MB)\n",
           summary->build_temp_bytes, bytes_to_mb(summary->build_temp_bytes));
    printf("build_peak_total_bytes: %zu (%.3f MB)\n",
           summary->build_peak_total_bytes, bytes_to_mb(summary->build_peak_total_bytes));
}

static void print_landmark_timing_summary(const TimingStats *timing) {
    double indexing_sec;
    double kernel_sec;

    if (timing == NULL) return;

    indexing_sec =
        timing->load_dataset_sec +
        timing->sampling_sec +
        timing->landmark_build_sec +
        timing->center_build_sec;
    kernel_sec =
        timing->landmark_score_only_sec +
        timing->landmark_update_only_sec +
        timing->landmark_score_and_update_sec;

    printf("=== Timing Summary (seconds) ===\n");

    printf("indexing_sec: %.6f\n", indexing_sec);
    printf("  load_dataset_sec: %.6f\n", timing->load_dataset_sec);
    printf("  sampling_sec: %.6f\n", timing->sampling_sec);
    printf("    sampling_alloc_sec: %.6f\n", timing->sampling_alloc_sec);
    printf("    sampling_edge_loop_sec: %.6f\n", timing->sampling_edge_loop_sec);
    printf("  landmark_build_sec: %.6f\n", timing->landmark_build_sec);
    printf("    landmark_select_sec: %.6f\n", timing->landmark_select_sec);
    printf("    landmark_forward_reach_sec: %.6f\n", timing->landmark_forward_reach_sec);
    printf("    landmark_reverse_reach_sec: %.6f\n", timing->landmark_reverse_reach_sec);
    printf("  center_build_sec: %.6f\n", timing->center_build_sec);

    print_search_flow_summary(timing);

    printf("exact_query_kernel_sec: %.6f\n", kernel_sec);
    printf("  score_only_sec: %.6f (calls=%lld)\n",
           timing->landmark_score_only_sec,
           timing->landmark_score_only_calls);
    printf("    reverse_phase_sec: %.6f\n", timing->landmark_score_only_reverse_phase_sec);
    printf("    forward_phase_sec: %.6f\n", timing->landmark_score_only_forward_phase_sec);
    printf("    group_phase_sec: %.6f\n", timing->landmark_score_only_group_phase_sec);
    printf("    apply_phase_sec: %.6f\n", timing->landmark_score_only_apply_phase_sec);
    printf("    input_nodes_total: %lld\n", timing->landmark_score_only_input_nodes_total);
    printf("    chosen_landmarks_total: %lld\n", timing->landmark_score_only_chosen_landmarks_total);
    printf("    touched_nodes_total: %lld\n", timing->landmark_score_only_touched_nodes_total);
    printf("    touched_groups_total: %lld\n", timing->landmark_score_only_touched_groups_total);
    if (timing->landmark_update_only_sec > 0.0 || timing->landmark_update_only_calls > 0) {
        printf("  update_only_sec: %.6f (calls=%lld)\n",
               timing->landmark_update_only_sec,
               timing->landmark_update_only_calls);
    }
    printf("  score_and_update_sec: %.6f (calls=%lld)\n",
           timing->landmark_score_and_update_sec,
           timing->landmark_score_and_update_calls);
    printf("  rev_entries_scanned: %lld\n", timing->landmark_rev_entries_scanned);
    printf("  fwd_entries_scanned: %lld\n", timing->landmark_fwd_entries_scanned);

    printf("total_program_sec: %.6f\n", timing->total_program_sec);
}

#if 0
static void print_kmv_timing_summary(
    const TimingStats *timing,
    const KmvSparseGroupProfile *profile
) {
    double indexing_sec;
    double querying_sec;

    if (timing == NULL || profile == NULL) return;

    indexing_sec =
        timing->load_dataset_sec +
        timing->sampling_sec +
        profile->build_total_sec +
        timing->center_build_sec;

    querying_sec = timing->algorithm_total_sec;

    printf("=== Timing Summary (seconds) ===\n");
    printf("indexing_sec: %.6f\n", indexing_sec);
    printf("  load_dataset_sec: %.6f\n", timing->load_dataset_sec);
    printf("  sampling_sec: %.6f\n", timing->sampling_sec);
    printf("    sampling_alloc_sec: %.6f\n", timing->sampling_alloc_sec);
    printf("    sampling_edge_loop_sec: %.6f\n", timing->sampling_edge_loop_sec);
    printf("  kmv_build_sec: %.6f\n", profile->build_total_sec);
    printf("    kmv_profile_pass_sec: %.6f\n", profile->profile_runtime_sec);
    printf("    kmv_materialize_sec: %.6f\n", profile->materialize_runtime_sec);
    printf("  center_build_sec: %.6f\n", timing->center_build_sec);

    printf("querying_sec: %.6f\n", querying_sec);
    printf("  first_round_eval_sec: %.6f\n", timing->first_round_eval_sec);
    printf("    first_round_clone_active_sec: %.6f\n", timing->first_round_clone_active_sec);
    printf("    first_round_clone_init_sec: %.6f\n", timing->first_round_clone_init_sec);
    printf("    first_round_clone_memcpy_sec: %.6f\n", timing->first_round_clone_memcpy_sec);
    printf("    first_round_collect_added_users_sec: %.6f\n", timing->first_round_collect_added_users_sec);
    printf("    first_round_update_only_sec: %.6f\n", timing->first_round_update_only_sec);
    printf("    first_round_recompute_score_sec: %.6f\n", timing->first_round_recompute_score_sec);
    printf("    first_round_centers: %lld\n", timing->first_round_centers);
    printf("    first_round_radius_evals: %lld\n", timing->first_round_radius_evals);
    printf("    first_round_total_candidates: %lld\n", timing->first_round_total_candidates);
    printf("    first_round_exact_evals: %lld\n", timing->first_round_exact_evals);
    printf("  later_refresh_sec: %.6f\n", timing->later_refresh_sec);
    printf("    later_refresh_collect_users_sec: %.6f\n", timing->later_refresh_collect_users_sec);
    printf("    later_refresh_score_only_sec: %.6f\n", timing->later_refresh_score_only_sec);
    printf("    later_refresh_calls: %lld\n", timing->later_refresh_calls);

    printf("  apply_update_sec: %.6f\n", timing->apply_update_sec);
    printf("    apply_collect_users_sec: %.6f\n", timing->apply_collect_users_sec);
    printf("    apply_score_and_update_sec: %.6f\n", timing->apply_score_and_update_sec);

    printf("  kmv_score_only_sec: %.6f\n", timing->kmv_score_only_sec);
    printf("    kmv_score_only_calls: %lld\n", timing->kmv_score_only_calls);
    printf("    kmv_score_only_candidate_phase_sec: %.6f\n", timing->kmv_score_only_candidate_phase_sec);
    printf("    kmv_score_only_active_phase_sec: %.6f\n", timing->kmv_score_only_active_phase_sec);
    printf("    kmv_score_only_group_records_scanned: %lld\n", timing->kmv_score_only_group_records_scanned);
    printf("    kmv_score_only_touched_groups_total: %lld\n", timing->kmv_score_only_touched_groups_total);
    printf("  kmv_update_only_sec: %.6f\n", timing->kmv_update_only_sec);
    printf("    kmv_update_only_calls: %lld\n", timing->kmv_update_only_calls);
    printf("  kmv_score_and_update_sec: %.6f\n", timing->kmv_score_and_update_sec);
    printf("    kmv_score_and_update_calls: %lld\n", timing->kmv_score_and_update_calls);
    printf("    kmv_candidate_union_calls: %lld\n", timing->kmv_candidate_union_calls);
    printf("    kmv_active_union_calls: %lld\n", timing->kmv_active_union_calls);
    printf("    kmv_union_input_items: %lld\n", timing->kmv_union_input_items);

    printf("  bfs_score_only_sec: %.6f\n", timing->bfs_score_only_sec);
    printf("    bfs_score_only_calls: %lld\n", timing->bfs_score_only_calls);
    printf("  bfs_update_only_sec: %.6f\n", timing->bfs_update_only_sec);
    printf("    bfs_update_only_calls: %lld\n", timing->bfs_update_only_calls);
    printf("  bfs_score_and_update_sec: %.6f\n", timing->bfs_score_and_update_sec);
    printf("    bfs_score_and_update_calls: %lld\n", timing->bfs_score_and_update_calls);

    printf("  generic_score_only_sec: %.6f\n", timing->generic_score_only_sec);
    printf("    generic_score_only_calls: %lld\n", timing->generic_score_only_calls);
    printf("  generic_update_only_sec: %.6f\n", timing->generic_update_only_sec);
    printf("    generic_update_only_calls: %lld\n", timing->generic_update_only_calls);
    printf("  generic_score_and_update_sec: %.6f\n", timing->generic_score_and_update_sec);
    printf("    generic_score_and_update_calls: %lld\n", timing->generic_score_and_update_calls);

    printf("  heap_ops_sec: %.6f\n", timing->heap_ops_sec);
    printf("total_program_sec: %.6f\n", timing->total_program_sec);
}

static void print_kmv_space_summary(const KmvSparseGroupProfile *profile) {
    if (profile == NULL) return;

    printf("=== Space Summary ===\n");
    printf("mode: kmv_sparse_per_group\n");
    printf("kmv_k: %d\n", profile->build_k);
    printf("total_rows: %d\n", profile->total_rows);
    printf("total_touched_groups: %llu\n", profile->total_touched_groups);
    printf("total_group_node_hits: %llu\n", profile->total_group_node_hits);
    printf("total_entries: %llu\n", profile->total_entries);
    printf("avg_touched_groups_per_row: %.6f\n", profile->avg_touched_groups_per_row);
    printf("avg_group_node_hits_per_row: %.6f\n", profile->avg_group_node_hits_per_row);
    printf("max_touched_groups_per_row: %d\n", profile->max_touched_groups_per_row);
    printf("max_group_node_hits_per_row: %llu\n", profile->max_group_node_hits_per_row);
    printf("materialized_group_count: %llu\n", profile->materialized_group_count);
    printf("materialized_sample_count: %llu\n", profile->materialized_sample_count);
    printf("  source_offset_bytes: %zu (%.3f MB)\n",
           profile->source_offset_bytes, bytes_to_mb(profile->source_offset_bytes));
    printf("  group_id_bytes: %zu (%.3f MB)\n",
           profile->group_id_bytes, bytes_to_mb(profile->group_id_bytes));
    printf("  row_sample_offset_bytes: %zu (%.3f MB)\n",
           profile->row_sample_offset_bytes, bytes_to_mb(profile->row_sample_offset_bytes));
    printf("  group_sample_len_bytes: %zu (%.3f MB)\n",
           profile->group_sample_len_bytes, bytes_to_mb(profile->group_sample_len_bytes));
    printf("  sample_node_bytes: %zu (%.3f MB)\n",
           profile->sample_node_bytes, bytes_to_mb(profile->sample_node_bytes));
    printf("  priority_cache_bytes: %zu (%.3f MB)\n",
           profile->priority_cache_bytes, bytes_to_mb(profile->priority_cache_bytes));
    printf("  active_size_bytes: %zu (%.3f MB)\n",
           profile->active_size_bytes, bytes_to_mb(profile->active_size_bytes));
    printf("  active_node_bytes: %zu (%.3f MB)\n",
           profile->active_node_bytes, bytes_to_mb(profile->active_node_bytes));
    printf("  candidate_group_seen_bytes: %zu (%.3f MB)\n",
           profile->candidate_group_seen_bytes, bytes_to_mb(profile->candidate_group_seen_bytes));
    printf("  candidate_touched_groups_bytes: %zu (%.3f MB)\n",
           profile->candidate_touched_groups_bytes, bytes_to_mb(profile->candidate_touched_groups_bytes));
    printf("  candidate_size_bytes: %zu (%.3f MB)\n",
           profile->candidate_size_bytes, bytes_to_mb(profile->candidate_size_bytes));
    printf("  candidate_node_bytes: %zu (%.3f MB)\n",
           profile->candidate_node_bytes, bytes_to_mb(profile->candidate_node_bytes));
    printf("  need_cache_bytes: %zu (%.3f MB)\n",
           profile->need_cache_bytes, bytes_to_mb(profile->need_cache_bytes));
    printf("  delta_count_bytes: %zu (%.3f MB)\n",
           profile->delta_count_bytes, bytes_to_mb(profile->delta_count_bytes));
    printf("  merge_node_bytes: %zu (%.3f MB)\n",
           profile->merge_node_bytes, bytes_to_mb(profile->merge_node_bytes));
    printf("persistent_total_bytes: %zu (%.3f MB)\n",
           profile->persistent_total_bytes, bytes_to_mb(profile->persistent_total_bytes));
    printf("scratch_bytes: %zu (%.3f MB)\n",
           profile->scratch_bytes, bytes_to_mb(profile->scratch_bytes));
    printf("build_peak_total_bytes: %zu (%.3f MB)\n",
           profile->build_peak_total_bytes, bytes_to_mb(profile->build_peak_total_bytes));
}
#endif

static void print_kmv_grid_timing_summary(
    const TimingStats *timing,
    const KmvGridProfile *profile
) {
    double indexing_sec;
    double kernel_sec;

    if (timing == NULL || profile == NULL) return;

    indexing_sec =
        timing->load_dataset_sec +
        timing->sampling_sec +
        profile->build_total_sec +
        timing->center_build_sec;
    kernel_sec =
        timing->kmv_grid_score_only_sec +
        timing->kmv_grid_update_only_sec +
        timing->kmv_grid_score_and_update_sec;

    printf("=== Timing Summary (seconds) ===\n");
    printf("indexing_sec: %.6f\n", indexing_sec);
    printf("  load_dataset_sec: %.6f\n", timing->load_dataset_sec);
    printf("  sampling_sec: %.6f\n", timing->sampling_sec);
    printf("    sampling_alloc_sec: %.6f\n", timing->sampling_alloc_sec);
    printf("    sampling_edge_loop_sec: %.6f\n", timing->sampling_edge_loop_sec);
    printf("  kmv_grid_build_sec: %.6f\n", profile->build_total_sec);
    printf("    kmv_grid_base_node_build_sec: %.6f\n", profile->base_node_build_sec);
    printf("    kmv_grid_aggregate_sec: %.6f\n", profile->aggregate_runtime_sec);
    printf("  center_build_sec: %.6f\n", timing->center_build_sec);

    print_search_flow_summary(timing);

    printf("exact_query_kernel_sec: %.6f\n", kernel_sec);
    printf("  score_only_sec: %.6f (calls=%lld)\n",
           timing->kmv_grid_score_only_sec,
           timing->kmv_grid_score_only_calls);
    printf("    candidate_phase_sec: %.6f\n", timing->kmv_grid_score_only_candidate_phase_sec);
    printf("    active_phase_sec: %.6f\n", timing->kmv_grid_score_only_active_phase_sec);
    printf("    group_records_scanned: %lld\n", timing->kmv_grid_score_only_group_records_scanned);
    printf("    sample_entries_scanned: %lld\n", timing->kmv_grid_score_only_sample_entries_scanned);
    printf("    touched_groups_total: %lld\n", timing->kmv_grid_score_only_touched_groups_total);
    printf("    candidate_first_touches: %lld\n", timing->kmv_grid_candidate_first_touches);
    printf("    candidate_copy_paths: %lld\n", timing->kmv_grid_candidate_copy_paths);
    printf("    candidate_fullk_skips: %lld\n", timing->kmv_grid_candidate_fullk_skips);
    printf("    candidate_insert1_paths: %lld\n", timing->kmv_grid_candidate_insert1_paths);
    printf("    candidate_insert2_paths: %lld\n", timing->kmv_grid_candidate_insert2_paths);
    printf("    candidate_concat_paths: %lld\n", timing->kmv_grid_candidate_concat_paths);
    if (timing->kmv_grid_update_only_sec > 0.0 || timing->kmv_grid_update_only_calls > 0) {
        printf("  update_only_sec: %.6f (calls=%lld)\n",
               timing->kmv_grid_update_only_sec,
               timing->kmv_grid_update_only_calls);
    }
    printf("  score_and_update_sec: %.6f (calls=%lld)\n",
           timing->kmv_grid_score_and_update_sec,
           timing->kmv_grid_score_and_update_calls);
    printf("  candidate_union_calls: %lld\n", timing->kmv_grid_candidate_union_calls);
    printf("  active_union_calls: %lld\n", timing->kmv_grid_active_union_calls);
    printf("  union_input_items: %lld\n", timing->kmv_grid_union_input_items);
    printf("  active_copy_paths: %lld\n", timing->kmv_grid_active_copy_paths);
    printf("  active_insert1_paths: %lld\n", timing->kmv_grid_active_insert1_paths);
    printf("  active_insert2_paths: %lld\n", timing->kmv_grid_active_insert2_paths);
    printf("  active_concat_paths: %lld\n", timing->kmv_grid_active_concat_paths);
    printf("  active_fullk_skips: %lld\n", timing->kmv_grid_active_fullk_skips);
    printf("  active_need_skips: %lld\n", timing->kmv_grid_active_need_skips);
    printf("  active_subset_skips: %lld\n", timing->kmv_grid_active_subset_skips);

    printf("center_cache:\n");
    printf("  hits: %lld\n", timing->kmv_grid_cache_hits);
    printf("  admits: %lld\n", timing->kmv_grid_cache_admits);
    printf("  evictions: %lld\n", timing->kmv_grid_cache_evictions);
    printf("  extend_calls: %lld\n", timing->kmv_grid_center_cache_extend_calls);
    printf("  smaller_radius_fallbacks: %lld\n",
           timing->kmv_grid_center_cache_smaller_radius_fallbacks);
    print_radius_hist_nonzero(
        "hit_radius_hist",
        timing->kmv_grid_center_cache_hit_radius_hist
    );
    print_radius_hist_nonzero(
        "admit_radius_hist",
        timing->kmv_grid_center_cache_admit_radius_hist
    );
    print_radius_hist_nonzero(
        "extend_radius_hist",
        timing->kmv_grid_center_cache_extend_radius_hist
    );
    print_radius_hist_nonzero(
        "fallback_radius_hist",
        timing->kmv_grid_center_cache_fallback_radius_hist
    );
    printf("total_program_sec: %.6f\n", timing->total_program_sec);
}

static void print_kmv_grid_space_summary(
    const KmvGridProfile *profile,
    const TimingStats *timing
) {
    size_t query_peak_total_bytes;

    if (profile == NULL) return;
    query_peak_total_bytes = profile->persistent_total_bytes +
        ((timing != NULL) ? timing->kmv_grid_center_cache_peak_bytes : 0u);

    printf("=== Space Summary ===\n");
    printf("mode: kmv_grid_preaggregated\n");
    printf("kmv_k: %d\n", profile->build_k);
    printf("total_rows: %d\n", profile->total_rows);
    printf("total_touched_groups: %llu\n", profile->total_touched_groups);
    printf("total_entries: %llu\n", profile->total_entries);
    printf("avg_touched_groups_per_row: %.6f\n", profile->avg_touched_groups_per_row);
    printf("max_touched_groups_per_row: %d\n", profile->max_touched_groups_per_row);
    printf("materialized_group_count: %llu\n", profile->materialized_group_count);
    printf("materialized_sample_count: %llu\n", profile->materialized_sample_count);
    printf("  row_offset_bytes: %zu (%.3f MB)\n",
           profile->row_offset_bytes, bytes_to_mb(profile->row_offset_bytes));
    printf("  row_sample_offset_bytes: %zu (%.3f MB)\n",
           profile->row_sample_offset_bytes, bytes_to_mb(profile->row_sample_offset_bytes));
    printf("  group_id_bytes: %zu (%.3f MB)\n",
           profile->group_id_bytes, bytes_to_mb(profile->group_id_bytes));
    printf("  group_sample_len_bytes: %zu (%.3f MB)\n",
           profile->group_sample_len_bytes, bytes_to_mb(profile->group_sample_len_bytes));
    printf("  sample_node_bytes: %zu (%.3f MB)\n",
           profile->sample_node_bytes, bytes_to_mb(profile->sample_node_bytes));
    printf("  priority_cache_bytes: %zu (%.3f MB)\n",
           profile->priority_cache_bytes, bytes_to_mb(profile->priority_cache_bytes));
    printf("  node_to_grid_bytes: %zu (%.3f MB)\n",
           profile->node_to_grid_bytes, bytes_to_mb(profile->node_to_grid_bytes));
    printf("  active_size_bytes: %zu (%.3f MB)\n",
           profile->active_size_bytes, bytes_to_mb(profile->active_size_bytes));
    printf("  active_node_bytes: %zu (%.3f MB)\n",
           profile->active_node_bytes, bytes_to_mb(profile->active_node_bytes));
    printf("  candidate_group_seen_bytes: %zu (%.3f MB)\n",
           profile->candidate_group_seen_bytes, bytes_to_mb(profile->candidate_group_seen_bytes));
    printf("  candidate_touched_groups_bytes: %zu (%.3f MB)\n",
           profile->candidate_touched_groups_bytes, bytes_to_mb(profile->candidate_touched_groups_bytes));
    printf("  candidate_size_bytes: %zu (%.3f MB)\n",
           profile->candidate_size_bytes, bytes_to_mb(profile->candidate_size_bytes));
    printf("  candidate_node_bytes: %zu (%.3f MB)\n",
           profile->candidate_node_bytes, bytes_to_mb(profile->candidate_node_bytes));
    printf("  need_cache_bytes: %zu (%.3f MB)\n",
           profile->need_cache_bytes, bytes_to_mb(profile->need_cache_bytes));
    printf("  delta_count_bytes: %zu (%.3f MB)\n",
           profile->delta_count_bytes, bytes_to_mb(profile->delta_count_bytes));
    printf("  merge_node_bytes: %zu (%.3f MB)\n",
           profile->merge_node_bytes, bytes_to_mb(profile->merge_node_bytes));
    if (timing != NULL) {
        printf("  center_cache_base_bytes: %zu (%.3f MB)\n",
               timing->kmv_grid_center_cache_base_bytes,
               bytes_to_mb(timing->kmv_grid_center_cache_base_bytes));
        printf("  center_cache_peak_bytes: %zu (%.3f MB)\n",
               timing->kmv_grid_center_cache_peak_bytes,
               bytes_to_mb(timing->kmv_grid_center_cache_peak_bytes));
    }
    printf("persistent_total_bytes: %zu (%.3f MB)\n",
           profile->persistent_total_bytes, bytes_to_mb(profile->persistent_total_bytes));
    if (timing != NULL) {
        printf("query_peak_total_bytes: %zu (%.3f MB)\n",
               query_peak_total_bytes, bytes_to_mb(query_peak_total_bytes));
    }
    printf("scratch_bytes: %zu (%.3f MB)\n",
           profile->scratch_bytes, bytes_to_mb(profile->scratch_bytes));
    printf("build_peak_total_bytes: %zu (%.3f MB)\n",
           profile->build_peak_total_bytes, bytes_to_mb(profile->build_peak_total_bytes));
}

int main(void) {
    Dataset data;
    SamplingResult sampling;
    LandmarkIndex landmark;
    LandmarkSpaceSummary landmark_space;
    KmvIndex kmv_index;
    KmvGridIndex kmv_grid_index;
    PromotionResult landmark_result;
    PromotionResult kmv_grid_result;
    TimingStats base_timing;
    TimingStats landmark_timing;
    TimingStats kmv_grid_timing;

    LandmarkConfig lm_cfg;
    ScoreUpdateConfig landmark_cfg;
    ScoreUpdateConfig kmv_grid_cfg;

    const char *graph_file = "data/graph_edges.csv";
    const char *group_meta_file = "data/group_meta.csv";
    const char *group_members_file = "data/group_members.csv";
    const char *grid_meta_file = "data/grid_meta.csv";
    const char *grid_members_file = "data/grid_members.csv";

    double theta = 0.5;
    int budget = 100;
    int c_value = 10;
    int r_cap = 0;   /* <=0 表示不启用人工硬上限 */
    int W = 10;

    int use_landmark = 1;         /* retained for compatibility with old single-mode flow */
    int k_landmarks = 0;
    unsigned int landmark_seed = 1;
    int kmv_build_k = 32;

    clock_t t0, t1;

    memset(&data, 0, sizeof(Dataset));
    memset(&sampling, 0, sizeof(SamplingResult));
    memset(&base_timing, 0, sizeof(TimingStats));
    memset(&landmark_timing, 0, sizeof(TimingStats));
    memset(&kmv_grid_timing, 0, sizeof(TimingStats));
    memset(&landmark, 0, sizeof(LandmarkIndex));
    memset(&landmark_space, 0, sizeof(LandmarkSpaceSummary));
    memset(&kmv_index, 0, sizeof(KmvIndex));
    memset(&kmv_grid_index, 0, sizeof(KmvGridIndex));
    memset(&landmark_result, 0, sizeof(PromotionResult));
    memset(&kmv_grid_result, 0, sizeof(PromotionResult));

    (void)use_landmark;
    srand(1);

    t0 = clock();
    if (load_dataset(
            graph_file,
            group_meta_file,
            group_members_file,
            grid_meta_file,
            grid_members_file,
            &data) != 0) {
        printf("Failed to load dataset.\n");
        return 1;
    }
    t1 = clock();
    base_timing.load_dataset_sec = elapsed_sec(t0, t1);

    {
        int num_nodes = data.graph.max_user_id + 1;
        k_landmarks = 1250 + (int)sqrt((double)num_nodes);
    }

    t0 = clock();
    if (run_sampling(&data.graph, W, &sampling, &base_timing) != 0) {
        printf("Failed to run sampling.\n");
        free_dataset(&data);
        return 1;
    }
    t1 = clock();
    base_timing.sampling_sec = elapsed_sec(t0, t1);

    lm_cfg.enabled = 1;
    lm_cfg.k = k_landmarks;
    lm_cfg.seed = landmark_seed;

    {
        int theoretical_r_max = initial_theoretical_r_max(&data, budget, c_value, r_cap);

        if (build_candidate_centers(&data.grids, theoretical_r_max, &data.centers, &base_timing) != 0) {
            printf("Failed to build candidate centers.\n");
            free_sampling_result(&sampling);
            free_dataset(&data);
            return 1;
        }
    }

    landmark_timing = base_timing;
    if (build_landmark_index(&data, &sampling, &lm_cfg, &landmark, &landmark_timing) != 0) {
        printf("Failed to build landmark index.\n");
        free_sampling_result(&sampling);
        free_dataset(&data);
        return 1;
    }

    landmark_cfg.mode = CSU_MODE_LANDMARK;
    landmark_cfg.landmark = &landmark;
    landmark_cfg.kmv = NULL;
    landmark_cfg.kmv_grid = NULL;

    if (run_algorithm_naive(
            &data,
            &sampling,
            &landmark_cfg,
            theta,
            budget,
            c_value,
            r_cap,
            &landmark_result,
            &landmark_timing) != 0) {
        printf("Failed to run landmark algorithm.\n");
        free_landmark_index(&landmark);
        free_sampling_result(&sampling);
        free_dataset(&data);
        return 1;
    }
/* 先截止正式计时，保证后面的 exact replay 不进入 timing */
    landmark_timing.total_program_sec =
        landmark_timing.load_dataset_sec +
        landmark_timing.sampling_sec +
        landmark_timing.landmark_build_sec +
        landmark_timing.center_build_sec +
        landmark_timing.algorithm_total_sec;

/* landmark 模式下，对最终选出的 promotion set 做 BFS 精确重放 */
    if (reevaluate_promotion_result_bfs_exact(
            &data,
            &sampling,
            theta,
            c_value,
            &landmark_result) != 0) {
        printf("Failed to re-evaluate landmark result by BFS.\n");
        free_promotion_result(&landmark_result);
        free_landmark_index(&landmark);
        free_sampling_result(&sampling);
        free_dataset(&data);
        return 1;
    }
    
    compute_landmark_space_summary(&landmark, &landmark_space);

    print_report_header("Landmark Mode Report");
    print_centerset_summary(&data.centers);
    print_promotion_result(&landmark_result);
    print_landmark_timing_summary(&landmark_timing);
    print_landmark_space_summary(&landmark_space);

    free_landmark_index(&landmark);

    if (build_kmv_index(&data, &sampling, kmv_build_k, &kmv_index) != 0) {
        printf("Failed to build base KMV index for grid preaggregation.\n");
        free_promotion_result(&landmark_result);
        free_sampling_result(&sampling);
        free_dataset(&data);
        return 1;
    }

    kmv_grid_timing = base_timing;
    if (build_kmv_grid_index(&data, &kmv_index, &kmv_grid_index) != 0) {
        printf("Failed to build grid-level KMV index.\n");
        free_kmv_index(&kmv_index);
        free_promotion_result(&landmark_result);
        free_sampling_result(&sampling);
        free_dataset(&data);
        return 1;
    }
    free_kmv_index(&kmv_index);

    kmv_grid_cfg.mode = CSU_MODE_KMV_GRID;
    kmv_grid_cfg.landmark = NULL;
    kmv_grid_cfg.kmv = NULL;
    kmv_grid_cfg.kmv_grid = &kmv_grid_index;

    if (run_algorithm_naive(
            &data,
            &sampling,
            &kmv_grid_cfg,
            theta,
            budget,
            c_value,
            r_cap,
            &kmv_grid_result,
            &kmv_grid_timing) != 0) {
        printf("Failed to run grid-level KMV algorithm.\n");
        free_kmv_grid_index(&kmv_grid_index);
        free_promotion_result(&landmark_result);
        free_sampling_result(&sampling);
        free_dataset(&data);
        return 1;
    }

    kmv_grid_timing.total_program_sec =
        kmv_grid_timing.load_dataset_sec +
        kmv_grid_timing.sampling_sec +
        kmv_grid_index.profile.build_total_sec +
        kmv_grid_timing.center_build_sec +
        kmv_grid_timing.algorithm_total_sec;

    if (reevaluate_promotion_result_bfs_exact(
            &data,
            &sampling,
            theta,
            c_value,
            &kmv_grid_result) != 0) {
        printf("Failed to re-evaluate grid-level KMV result by BFS.\n");
        free_promotion_result(&kmv_grid_result);
        free_kmv_grid_index(&kmv_grid_index);
        free_promotion_result(&landmark_result);
        free_sampling_result(&sampling);
        free_dataset(&data);
        return 1;
    }

    print_report_header("KMV Grid Preaggregated Mode Report");
    print_centerset_summary(&data.centers);
    print_promotion_result(&kmv_grid_result);
    print_kmv_grid_timing_summary(&kmv_grid_timing, &kmv_grid_index.profile);
    print_kmv_grid_space_summary(&kmv_grid_index.profile, &kmv_grid_timing);

    free_promotion_result(&kmv_grid_result);
    free_kmv_grid_index(&kmv_grid_index);
    free_promotion_result(&landmark_result);
    free_sampling_result(&sampling);
    free_dataset(&data);
    return 0;
}
