#ifndef SCORE_UPDATE_H
#define SCORE_UPDATE_H

#include "types.h"

#define CSU_CASE_SCORE_ONLY        1
#define CSU_CASE_UPDATE_ONLY       2
#define CSU_CASE_SCORE_AND_UPDATE  3

/*
 * first-round 增量维护 total score 时需要的摘要：
 * 记录本次 UPDATE_ONLY 后，哪些 (world, group) 被真正影响了，
 * 以及它们各自增加了多少 active_count。
 */
typedef struct {
    int max_items;
    int num_items;
    int *world_ids;
    int *group_ids;
    int *delta_counts;
} GroupDeltaSummary;

struct KmvGridPromotionSketchCache;
struct KmvGridIndex;

int init_active_state(int W, int num_nodes, int num_groups, ActiveState *state);
int clone_active_state(const ActiveState *src, ActiveState *dst);
int copy_active_state_contents(const ActiveState *src, ActiveState *dst);
void free_active_state(ActiveState *state);

int init_group_delta_summary(int max_items, GroupDeltaSummary *summary);
void reset_group_delta_summary(GroupDeltaSummary *summary);
void free_group_delta_summary(GroupDeltaSummary *summary);

/*
 * 做一次“精确 UPDATE_ONLY”，并把真正 touched 的 (world, group, delta_count)
 * 收集到 summary 里。
 *
 * 注意：
 * - 这个函数本身不返回 score，只更新 active，并返回 delta 摘要。
 * - timing 里仍会统计 BFS / landmark 的 update_only 时间与调用次数。
 */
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
);

double compute_score_or_update_bfs(
    const Dataset *data,
    const SamplingResult *sampling,
    ActiveState *active,
    const int *v_set,
    int v_count,
    double theta,
    int case_no
);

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
);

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
);

double compute_score_only_kmv_grid_cached(
    const Dataset *data,
    KmvGridIndex *index,
    ActiveState *active,
    const struct KmvGridPromotionSketchCache *cache,
    double theta,
    TimingStats *timing
);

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
);

int build_kmv_grid_candidate_cache(
    KmvGridIndex *index,
    const int *grid_set,
    int grid_count,
    struct KmvGridPromotionSketchCache *capture
);

#endif
