#ifndef ALGORITHM_H
#define ALGORITHM_H

#include "types.h"
#include "promotion.h"

typedef struct {
    int num_selected;
    int capacity;
    PromotionCandidate *items;
    RoundSearchStat *round_stats;

    ExactEvalEvent *events;
    int num_events;
} PromotionResult;

/*
 * r_cap:
 *   用户给的可选硬上限。
 *   - 若 r_cap <= 0，表示不人为限制半径
 *   - 真正每轮使用的最大半径是：
 *       min( budget_r_max, grid_r_max_global, r_cap_if_enabled )
 */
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
);

/*
 * landmark 模式下：
 * 对最终选出的 promotion 序列，用 BFS 精确重放一次，得到可与 BFS 模式直接对齐的 score。
 * 不应把这一步计入 timing。
 */
int reevaluate_promotion_result_bfs_exact(
    const Dataset *data,
    const SamplingResult *sampling,
    double theta,
    int c_value,
    PromotionResult *result
);

void free_promotion_result(PromotionResult *result);
void print_promotion_result(const PromotionResult *result);

#endif