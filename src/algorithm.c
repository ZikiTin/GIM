#include "algorithm.h"
#include "score_update.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double elapsed_sec(clock_t t0, clock_t t1) {
    return (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
}

#if 0
/* Per-round analysis disabled; keep original helper text for future reuse. */
static int cmp_double_asc(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}
#endif

static int budget_r_max(int budget, int c_value) {
    int r = 1;
    int best = 0;

    while (1) {
        int cost = cost_of_radius(r, c_value);
        if (cost > budget) {
            break;
        }
        best = r;
        r++;
    }

    return best;
}

static int grid_r_max_global(const GridSet *grids) {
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

static int effective_r_max(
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

    r_budget = budget_r_max(budget, c_value);
    r_grid = grid_r_max_global(&data->grids);

    r_eff = r_budget;
    if (r_grid < r_eff) {
        r_eff = r_grid;
    }

    if (r_cap > 0 && r_cap < r_eff) {
        r_eff = r_cap;
    }

    return r_eff;
}

void free_promotion_result(PromotionResult *result) {
    if (result == NULL) return;

    free(result->items);
    free(result->round_stats);
    free(result->events);

    result->items = NULL;
    result->round_stats = NULL;
    result->events = NULL;
    result->num_selected = 0;
    result->capacity = 0;
    result->num_events = 0;
}

void print_promotion_result(const PromotionResult *result) {
    int i;
    double total_score = 0.0;

    if (result == NULL) return;

    printf("=== Promotion Result ===\n");
    printf("num_selected: %d\n", result->num_selected);
    for (i = 0; i < result->num_selected; i++) {
        printf("  #%d center_grid=%d radius=%d score=%.6f lambda=%.6f\n",
               i,
               result->items[i].center_grid_id,
               result->items[i].radius,
               result->items[i].score,
               result->items[i].lambda);
        total_score += result->items[i].score;
    }
    printf("total_selected_score: %.6f\n", total_score);

    if (result->round_stats != NULL) {
        printf("=== Round Search Stats ===\n");
        for (i = 0; i < result->num_selected; i++) {
            printf("  round %d: total=%lld exact=%lld\n",
                   i,
                   result->round_stats[i].total_candidates,
                   result->round_stats[i].exact_evals);
        }
    }

#if 0
    /* Per-round analysis disabled; keep original output/calculation text for future reuse. */
    if (result->events != NULL && result->num_events > 0) {
        int round;

        printf("=== Per-Round Reduction Analysis ===\n");
        for (round = 0; round < result->num_selected; round++) {
            int cnt = 0;
            int rep = 0;
            double sum_ub = 0.0;
            double sum_exact = 0.0;
            double sum_diff = 0.0;
            double *diffs = NULL;

            for (i = 0; i < result->num_events; i++) {
                if (result->events[i].round_idx == round) {
                    cnt++;
                }
            }

            printf("  round %d:\n", round);
            printf("    exact-evaluated r>=2 promotions this round = %d\n", cnt);

            if (cnt == 0) {
                printf("    none\n");
                continue;
            }

            diffs = (double *)malloc(sizeof(double) * cnt);
            if (diffs == NULL) {
                printf("    memory allocation failed for difference analysis\n");
                continue;
            }

            {
                int idx = 0;
                for (i = 0; i < result->num_events; i++) {
                    const ExactEvalEvent *ev = &result->events[i];
                    double diff;
                    if (ev->round_idx != round) {
                        continue;
                    }

                    diff = ev->current_ub_score - ev->exact_score;

                    sum_ub += ev->current_ub_score;
                    sum_exact += ev->exact_score;
                    sum_diff += diff;
                    diffs[idx++] = diff;
                }
            }

            qsort(diffs, cnt, sizeof(double), cmp_double_asc);

            {
                int top_k = (cnt * 30 + 99) / 100;     /* ceil(0.3 * cnt) */
                int bottom_k = (cnt * 30 + 99) / 100;  /* ceil(0.3 * cnt) */
                double sum_top = 0.0;
                double sum_bottom = 0.0;

                for (i = 0; i < bottom_k; i++) {
                    sum_bottom += diffs[i];
                }
                for (i = cnt - top_k; i < cnt; i++) {
                    sum_top += diffs[i];
                }

                printf("    avg_upper_bound = %.6f\n", sum_ub / (double)cnt);
                printf("    avg_exact_influence = %.6f\n", sum_exact / (double)cnt);
                printf("    avg_difference_all = %.6f\n", sum_diff / (double)cnt);
                printf("    avg_difference_top30%% = %.6f\n", sum_top / (double)top_k);
                printf("    avg_difference_bottom30%% = %.6f\n", sum_bottom / (double)bottom_k);
            }

            printf("    representative promotions:\n");
            for (i = 0; i < result->num_events && rep < 3; i++) {
                const ExactEvalEvent *ev = &result->events[i];
                if (ev->round_idx != round) {
                    continue;
                }

                printf("      (%d,%d): ub=%.6f exact=%.6f diff=%.6f\n",
                       ev->center_id,
                       ev->radius,
                       ev->current_ub_score,
                       ev->exact_score,
                       ev->current_ub_score - ev->exact_score);
                rep++;
            }

            free(diffs);
        }
    }
#endif
}

int reevaluate_promotion_result_bfs_exact(
    const Dataset *data,
    const SamplingResult *sampling,
    double theta,
    int c_value,
    PromotionResult *result
) {
    ActiveState exact_active;
    ScoreUpdateConfig exact_cfg;
    int *user_buf = NULL;
    int i;

    if (data == NULL || sampling == NULL || result == NULL) {
        return -1;
    }

    memset(&exact_active, 0, sizeof(ActiveState));

    if (init_active_state(
            sampling->W,
            data->graph.max_user_id + 1,
            data->groups.num_groups,
            &exact_active) != 0) {
        return -1;
    }

    user_buf = (int *)malloc(sizeof(int) * data->grids.num_members);
    if (user_buf == NULL) {
        free_active_state(&exact_active);
        return -1;
    }

    exact_cfg.mode = CSU_MODE_BFS;
    exact_cfg.landmark = NULL;
    exact_cfg.kmv = NULL;
    exact_cfg.kmv_grid = NULL;

    for (i = 0; i < result->num_selected; i++) {
        PromotionCandidate *p = &result->items[i];
        int user_count;
        double exact_score;
        int cost;

        user_count = collect_users_from_promotion(
            &data->grids,
            &data->centers,
            p->center_grid_id,
            p->radius,
            user_buf,
            data->grids.num_members
        );

        if (user_count < 0) {
            free(user_buf);
            free_active_state(&exact_active);
            return -1;
        }

        exact_score = compute_score_or_update(
            data,
            sampling,
            &exact_cfg,
            &exact_active,
            user_buf,
            user_count,
            theta,
            CSU_CASE_SCORE_AND_UPDATE,
            NULL
        );

        cost = cost_of_radius(p->radius, c_value);
        p->score = exact_score;
        p->lambda = (cost > 0) ? (exact_score / (double)cost) : 0.0;
    }

    free(user_buf);
    free_active_state(&exact_active);
    return 0;
}

int run_algorithm_naive(
    const Dataset *data,
    const SamplingResult *sampling,
    const ScoreUpdateConfig *cfg,
    double theta,
    int initial_budget,
    int c_value,
    int r_cap,
    PromotionResult *result,
    TimingStats *timing
) {
    ActiveState active;
    GlobalPromotionSearchContext gctx;
    int budget;
    int max_steps;
    int initial_rmax;
    clock_t t_alg_begin, t_alg_end;

    if (data == NULL || sampling == NULL || cfg == NULL || result == NULL) {
        return -1;
    }

    memset(&active, 0, sizeof(active));
    memset(&gctx, 0, sizeof(gctx));

    if (timing != NULL) {
        timing->algorithm_total_sec = 0.0;
        timing->search_pool_init_sec = 0.0;

        timing->first_round_eval_sec = 0.0;
        timing->first_round_clone_active_sec = 0.0;
        timing->first_round_clone_init_sec = 0.0;
        timing->first_round_clone_memcpy_sec = 0.0;
        timing->first_round_collect_added_users_sec = 0.0;
        timing->first_round_update_only_sec = 0.0;
        timing->first_round_recompute_score_sec = 0.0;
        timing->first_round_centers = 0;
        timing->first_round_radius_evals = 0;
        timing->first_round_total_candidates = 0;
        timing->first_round_exact_evals = 0;
        timing->later_refresh_sec = 0.0;
        timing->later_refresh_collect_users_sec = 0.0;
        timing->later_refresh_score_only_sec = 0.0;
        timing->later_refresh_calls = 0;

        timing->apply_update_sec = 0.0;
        timing->apply_collect_users_sec = 0.0;
        timing->apply_score_and_update_sec = 0.0;

        timing->landmark_score_only_sec = 0.0;
        timing->landmark_score_only_reverse_phase_sec = 0.0;
        timing->landmark_score_only_reverse_unique_sec = 0.0;
        timing->landmark_score_only_forward_phase_sec = 0.0;
        timing->landmark_score_only_forward_unique_sec = 0.0;
        timing->landmark_score_only_group_phase_sec = 0.0;
        timing->landmark_score_only_group_new_group_sec = 0.0;
        timing->landmark_score_only_apply_phase_sec = 0.0;
        timing->landmark_update_only_sec = 0.0;
        timing->landmark_score_and_update_sec = 0.0;

        timing->kmv_score_only_sec = 0.0;
        timing->kmv_score_only_candidate_phase_sec = 0.0;
        timing->kmv_score_only_active_phase_sec = 0.0;
        timing->kmv_update_only_sec = 0.0;
        timing->kmv_score_and_update_sec = 0.0;

        timing->kmv_grid_score_only_sec = 0.0;
        timing->kmv_grid_score_only_candidate_phase_sec = 0.0;
        timing->kmv_grid_score_only_active_phase_sec = 0.0;
        timing->kmv_grid_update_only_sec = 0.0;
        timing->kmv_grid_score_and_update_sec = 0.0;

        timing->bfs_score_only_sec = 0.0;
        timing->bfs_update_only_sec = 0.0;
        timing->bfs_score_and_update_sec = 0.0;

        timing->generic_score_only_sec = 0.0;
        timing->generic_update_only_sec = 0.0;
        timing->generic_score_and_update_sec = 0.0;

        timing->landmark_score_only_calls = 0;
        timing->landmark_score_only_input_nodes_total = 0;
        timing->landmark_score_only_chosen_landmarks_total = 0;
        timing->landmark_score_only_touched_nodes_total = 0;
        timing->landmark_score_only_touched_groups_total = 0;
        timing->landmark_update_only_calls = 0;
        timing->landmark_score_and_update_calls = 0;
        timing->landmark_rev_entries_scanned = 0;
        timing->landmark_fwd_entries_scanned = 0;

        timing->kmv_score_only_calls = 0;
        timing->kmv_score_only_group_records_scanned = 0;
        timing->kmv_score_only_touched_groups_total = 0;
        timing->kmv_update_only_calls = 0;
        timing->kmv_score_and_update_calls = 0;
        timing->kmv_candidate_union_calls = 0;
        timing->kmv_active_union_calls = 0;
        timing->kmv_union_input_items = 0;

        timing->kmv_grid_score_only_calls = 0;
        timing->kmv_grid_score_only_input_grids_total = 0;
        timing->kmv_grid_cache_hits = 0;
        timing->kmv_grid_cache_admits = 0;
        timing->kmv_grid_cache_evictions = 0;
        timing->kmv_grid_center_cache_extend_calls = 0;
        timing->kmv_grid_center_cache_smaller_radius_fallbacks = 0;
        memset(timing->kmv_grid_center_cache_hit_radius_hist, 0,
               sizeof(timing->kmv_grid_center_cache_hit_radius_hist));
        memset(timing->kmv_grid_center_cache_admit_radius_hist, 0,
               sizeof(timing->kmv_grid_center_cache_admit_radius_hist));
        memset(timing->kmv_grid_center_cache_extend_radius_hist, 0,
               sizeof(timing->kmv_grid_center_cache_extend_radius_hist));
        memset(timing->kmv_grid_center_cache_fallback_radius_hist, 0,
               sizeof(timing->kmv_grid_center_cache_fallback_radius_hist));
        timing->kmv_grid_score_only_group_records_scanned = 0;
        timing->kmv_grid_score_only_sample_entries_scanned = 0;
        timing->kmv_grid_score_only_touched_groups_total = 0;
        timing->kmv_grid_candidate_first_touches = 0;
        timing->kmv_grid_candidate_copy_paths = 0;
        timing->kmv_grid_candidate_fullk_skips = 0;
        timing->kmv_grid_candidate_insert1_paths = 0;
        timing->kmv_grid_candidate_insert2_paths = 0;
        timing->kmv_grid_candidate_concat_paths = 0;
        timing->kmv_grid_update_only_calls = 0;
        timing->kmv_grid_score_and_update_calls = 0;
        timing->kmv_grid_candidate_union_calls = 0;
        timing->kmv_grid_active_union_calls = 0;
        timing->kmv_grid_union_input_items = 0;
        timing->kmv_grid_active_copy_paths = 0;
        timing->kmv_grid_active_insert1_paths = 0;
        timing->kmv_grid_active_insert2_paths = 0;
        timing->kmv_grid_active_concat_paths = 0;
        timing->kmv_grid_active_fullk_skips = 0;
        timing->kmv_grid_active_need_skips = 0;
        timing->kmv_grid_active_subset_skips = 0;

        timing->bfs_score_only_calls = 0;
        timing->bfs_update_only_calls = 0;
        timing->bfs_score_and_update_calls = 0;

        timing->generic_score_only_calls = 0;
        timing->generic_update_only_calls = 0;
        timing->generic_score_and_update_calls = 0;

        timing->heap_ops_sec = 0.0;
        timing->kmv_grid_center_cache_base_bytes = 0u;
        timing->kmv_grid_center_cache_peak_bytes = 0u;
    }

    result->num_selected = 0;
    result->capacity = 0;
    result->items = NULL;
    result->round_stats = NULL;
    result->events = NULL;
    result->num_events = 0;

    if (init_active_state(
            sampling->W,
            data->graph.max_user_id + 1,
            data->groups.num_groups,
            &active) != 0) {
        return -1;
    }

    budget = initial_budget;
    {
        int min_cost = cost_of_radius(1, c_value);
        if (min_cost <= 0) {
            free_active_state(&active);
            return -1;
        }
        max_steps = budget / min_cost + 1;
        if (max_steps < 1) {
            max_steps = 1;
        }
    }

    result->items = (PromotionCandidate *)malloc(sizeof(PromotionCandidate) * max_steps);
    result->round_stats = (RoundSearchStat *)calloc(max_steps, sizeof(RoundSearchStat));
    if (result->items == NULL || result->round_stats == NULL) {
        free_promotion_result(result);
        free_active_state(&active);
        return -1;
    }
    result->capacity = max_steps;

    initial_rmax = effective_r_max(data, budget, c_value, r_cap);
    if (initial_rmax <= 0) {
        free_promotion_result(result);
        free_active_state(&active);
        return -1;
    }

    t_alg_begin = clock();

    {
        clock_t t_init_begin = clock();
        if (init_global_promotion_search(
            data,
            sampling,
            cfg,
            &active,
            theta,
            initial_rmax,
            c_value,
            &gctx,
            timing) != 0) {
            free_promotion_result(result);
            free_active_state(&active);
            return -1;
        }
        if (timing != NULL) {
            timing->search_pool_init_sec = elapsed_sec(t_init_begin, clock());
        }
    }

    while (1) {
        int current_r_max;
        PromotionCandidate best;
        RoundSearchStat stat;
        double applied_score = 0.0;
        clock_t t0, t1;

        if (budget < cost_of_radius(1, c_value)) {
            break;
        }

        current_r_max = effective_r_max(data, budget, c_value, r_cap);
        if (current_r_max <= 0) {
            break;
        }

        memset(&best, 0, sizeof(best));
        memset(&stat, 0, sizeof(stat));

        t0 = clock();
        if (select_best_p_global_lazy(
                data,
                sampling,
                cfg,
                &active,
                theta,
                current_r_max,
                c_value,
                &gctx,
                &best,
                &stat,
                timing) != 0) {
            t1 = clock();
            if (result->num_selected == 0) {
                if (timing != NULL) {
                    timing->first_round_eval_sec += elapsed_sec(t0, t1);
                }
            } else {
                if (timing != NULL) {
                    timing->later_refresh_sec += elapsed_sec(t0, t1);
                    timing->later_refresh_calls += 1;
                }
            }
            break;
        }
        t1 = clock();

        if (result->num_selected == 0) {
            if (timing != NULL) {
                timing->first_round_eval_sec += elapsed_sec(t0, t1);
                timing->first_round_total_candidates = stat.total_candidates;
                timing->first_round_exact_evals = stat.exact_evals;
            }
        } else {
            if (timing != NULL) {
                timing->later_refresh_sec += elapsed_sec(t0, t1);
                timing->later_refresh_calls += 1;
            }
        }

        if (!best.valid) {
            break;
        }

        if (apply_promotion_update(
                data,
                sampling,
                cfg,
                &active,
                best.center_grid_id,
                best.radius,
                theta,
                &applied_score,
                timing) != 0) {
            break;
        }

        best.score = applied_score;
        {
            int cost = cost_of_radius(best.radius, c_value);
            best.lambda = (cost > 0) ? (applied_score / (double)cost) : 0.0;
            budget -= cost;
        }

        result->items[result->num_selected] = best;
        result->round_stats[result->num_selected] = stat;
        result->num_selected++;

        commit_selected_promotion_to_global_search(
            &gctx,
            best.center_grid_id,
            best.radius
        );
    }

#if 0
    /* Per-round analysis disabled; keep event handoff text for future reuse. */
    result->events = gctx.events;
    result->num_events = gctx.num_events;
    gctx.events = NULL;
    gctx.num_events = 0;
    gctx.cap_events = 0;
#endif

    free_global_promotion_search(&gctx);
    free_active_state(&active);

    t_alg_end = clock();
    if (timing != NULL) {
        timing->algorithm_total_sec = elapsed_sec(t_alg_begin, t_alg_end);
    }

    return 0;
}
