#ifndef PROMOTION_H
#define PROMOTION_H

#include "types.h"
#include <stdint.h>

typedef struct {
    int valid;             /* 0 = 无有效候选，1 = 有效 */
    int center_grid_id;    /* 当前语义其实是 center_id */
    int radius;            /* 半径 r */
    double score;          /* F(g,r) */
    double lambda;         /* score / Cost(r) */
} PromotionCandidate;

/*
 * 全局候选：
 * - static_ub_* : 基于 singleton sums 的静态上界
 * - cached_*    : 最近一次精算得到的真实值
 * - current_key_lambda : 当前 heap 里使用的最紧已知上界
 * - last_eval_version  : 该 cached_* 对应哪个 active_version；-1 表示从未精算
 */
typedef struct {
    int center_id;
    int radius;

    double static_ub_score;
    double static_ub_lambda;

    double cached_score;
    double cached_lambda;

    double current_key_lambda;
    int last_eval_version;

    int exact_eval_count;        /* 被精算过多少次 */
    int first_exact_round;       /* 第一次精算发生在哪一轮；没有则 -1 */
    int last_exact_round;        /* 最近一次精算发生在哪一轮；没有则 -1 */

    double initial_exact_score;  /* 第一次精算得到的 score */
    double last_exact_score;     /* 最近一次精算得到的 score */
    int kmv_grid_cache_slot;     /* -1 = no cached candidate sketch */
} GlobalPromotionCandidate;

typedef struct {
    int cand_id;
    double key_lambda;
} GlobalHeapNode;

typedef struct {
    GlobalHeapNode *arr;
    int size;
    int cap;
} GlobalPromotionHeap;

typedef struct KmvGridPromotionSketchCache {
    int valid;
    int cand_id;
    int owner_center_id;
    int owner_radius;
    double priority_lambda;
    int W;

    uint32_t *row_offset;         /* length W + 1 */
    uint32_t *row_sample_offset;  /* length W + 1 */
    uint16_t *group_id;
    uint16_t *group_sample_len;
    uint16_t *sample_nodes;

    uint32_t total_group_records;
    uint32_t total_sample_count;
} KmvGridPromotionSketchCache;

typedef struct {
    GlobalPromotionCandidate *cands;
    int num_cands;
    int cap;

    int *selected_max_r;
    int active_version;
    int num_centers_total;
    int grid_buf_cap;

    int initial_exact_evals;

    double *grid_singleton_score;
    int *user_buf;
    int *grid_buf;

    GlobalPromotionHeap heap;
    KmvGridPromotionSketchCache *kmv_grid_cache;
    int kmv_grid_cache_cap;
    KmvGridPromotionSketchCache *kmv_grid_center_cache;
    int kmv_grid_center_cache_cap;
    int *kmv_grid_center_cache_slot_by_center;

    ExactEvalEvent *events;
    int num_events;
    int cap_events;
} GlobalPromotionSearchContext;

/*
 * 成本函数：
 * Cost(r) = 2r^2 - 2r + 1 + c_value
 */
int cost_of_radius(int r, int c_value);

int get_occupied_grids_in_radius(
    const GridSet *grids,
    const CenterSet *centers,
    int center_id,
    int r,
    int *out_grid_ids,
    int max_out
);

int get_occupied_added_grids(
    const GridSet *grids,
    const CenterSet *centers,
    int center_id,
    int r,
    int *out_grid_ids,
    int max_out
);

int collect_users_from_promotion(
    const GridSet *grids,
    const CenterSet *centers,
    int center_id,
    int r,
    int *out_users,
    int max_out
);

int collect_users_from_added_grids(
    const GridSet *grids,
    const CenterSet *centers,
    int center_id,
    int r,
    int *out_users,
    int max_out
);

int init_global_promotion_search(
    const Dataset *data,
    const SamplingResult *sampling,
    const ScoreUpdateConfig *cfg,
    const ActiveState *base_active,
    double theta,
    int initial_r_max,
    int c_value,
    GlobalPromotionSearchContext *ctx,
    TimingStats *timing
);

void free_global_promotion_search(GlobalPromotionSearchContext *ctx);

int select_best_p_global_lazy(
    const Dataset *data,
    const SamplingResult *sampling,
    const ScoreUpdateConfig *cfg,
    const ActiveState *active,
    double theta,
    int current_r_max,
    int c_value,
    GlobalPromotionSearchContext *ctx,
    PromotionCandidate *best,
    RoundSearchStat *stat,
    TimingStats *timing
);

void commit_selected_promotion_to_global_search(
    GlobalPromotionSearchContext *ctx,
    int center_id,
    int radius
);

int apply_promotion_update(
    const Dataset *data,
    const SamplingResult *sampling,
    const ScoreUpdateConfig *cfg,
    ActiveState *active,
    int center_id,
    int r,
    double theta,
    double *score_out,
    TimingStats *timing
);

#endif
