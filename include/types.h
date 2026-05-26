#ifndef TYPES_H
#define TYPES_H

#include "common.h"

typedef struct {
    int src;
    int dst;
    double prob;
} Edge;

/*
 * 原始图：
 * 1. edges 保留原始有向边表，方便 Sampling() 按边抽样
 * 2. 正向 CSR：方便正向 BFS/DFS
 * 3. 反向 CSR：方便从 landmark 在反图上做 BFS
 */
typedef struct {
    int num_edges;
    Edge *edges;

    int max_user_id;

    /* 正向 CSR */
    int *out_start;     /* 长度 max_user_id + 2 */
    int *out_dst;       /* 长度 num_edges */
    double *out_prob;   /* 长度 num_edges */
    int *out_edge_id;   /* 长度 num_edges */

    /* 反向 CSR */
    int *in_start;      /* 长度 max_user_id + 2 */
    int *in_src;        /* 长度 num_edges */
    int *in_edge_id;    /* 长度 num_edges */
} Graph;

/* group_meta.csv 只保留 group_id 和 size */
typedef struct {
    int group_id;
    int size;
} GroupMeta;

/*
 * GroupSet:
 * 1. member_start[g] ~ member_start[g+1]-1 是 group g 的成员范围
 * 2. members_flat 中直接存原始 user_id
 * 3. node_to_group[v] = 节点 v 属于哪个 group；若没有则为 -1
 */
typedef struct {
    int num_groups;
    GroupMeta *meta;

    int num_members;
    int *member_start;   /* 长度 num_groups + 1 */
    int *members_flat;   /* 长度 num_members */

    int *node_to_group;  /* 长度 num_nodes=max_user_id+1，没 group 则为 -1 */
} GroupSet;

typedef struct {
    int grid_id;
    int grid_x;
    int grid_y;
    int size;
} GridMeta;

/*
 * GridSet:
 * grid g 的成员范围是 [member_start[g], member_start[g+1])
 * members_flat 中直接存原始 user_id
 */
typedef struct {
    int num_grids;
    GridMeta *meta;

    int num_members;
    int *member_start;   /* 长度 num_grids + 1 */
    int *members_flat;   /* 长度 num_members */
} GridSet;

typedef struct {
    int center_id;
    int grid_x;
    int grid_y;

    int is_occupied;            /* 1=原本就是 occupied grid, 0=空中心 */
    int min_required_radius;    /* 想覆盖到至少一个 occupied grid 所需的最小半径 */
} CenterMeta;

typedef struct {
    int num_centers;
    CenterMeta *meta;

    int num_occupied_centers;
    int num_empty_centers;
} CenterSet;

typedef struct {
    Graph graph;
    GroupSet groups;
    GridSet grids;      /* 只存 occupied grids */
    CenterSet centers;  /* 候选中心集合 = occupied grids + 合法空中心 */
} Dataset;

/*
 * Sampling 结果：
 * live_mask[w][e] = 第 w 个 world 中，第 e 条原始边是否存活
 */
typedef struct {
    int W;
    int num_edges;
    unsigned char **live_mask;   /* live_mask[w][e] */
} SamplingResult;

typedef struct {
    int W;
    int num_nodes;
    int num_groups;

    unsigned char **activated; /* activated[w][v] */
    int **active_count;        /* active_count[w][g] */
} ActiveState;

typedef struct KmvIndex KmvIndex;
typedef struct KmvGridIndex KmvGridIndex;

#define KMV_RADIUS_HIST_BINS 64

typedef struct {
    int enabled;          /* 0 = BFS 模式, 1 = Landmark 模式 */
    int k;                /* landmark 数量 */
    unsigned int seed;    /* 随机种子 */
} LandmarkConfig;

/*
 * 稀疏版 Landmark 索引：
 *
 * landmark_nodes[lid] = 第 lid 个 landmark 的原始 user_id
 * node_to_landmark_id[v] = 若 v 本身是 landmark，则返回 lid，否则为 -1
 *
 * fwd_offset / fwd_nodes:
 *   (w, lid) -> 可达 node 列表
 *   idx = w * k + lid
 *   fwd_nodes[fwd_offset[idx] ... fwd_offset[idx+1)-1]
 *
 * rev_offset / rev_landmarks:
 *   (w, v) -> 可达 landmark 列表
 *   idx = w * num_nodes + v
 *   rev_landmarks[rev_offset[idx] ... rev_offset[idx+1)-1]
 */
typedef struct {
    int k;
    int W;
    int num_nodes;
    int num_groups;

    int *landmark_nodes;        /* 长度 k */
    int *node_to_landmark_id;   /* 长度 num_nodes */

    int *fwd_offset;            /* 长度 W * k + 1 */
    int *fwd_nodes;             /* 扁平 node 列表 */

    int *rev_offset;            /* 长度 W * num_nodes + 1 */
    int *rev_landmarks;         /* 扁平 landmark id 列表 */

    unsigned int stamp;
    unsigned int *landmark_seen;   /* 长度 k */
    unsigned int *node_seen;       /* 长度 num_nodes */
    unsigned int *group_seen;      /* 长度 num_groups */

    int *chosen_landmarks;         /* 长度 k */
    int *touched_nodes;            /* 长度 num_nodes */
    int *touched_groups;           /* 长度 num_groups */
    int *delta_count;              /* 长度 num_groups */
} LandmarkIndex;

#define CSU_MODE_BFS        0
#define CSU_MODE_LANDMARK   1
#define CSU_MODE_KMV        2
#define CSU_MODE_KMV_GRID   3

typedef struct {
    int mode;
    LandmarkIndex *landmark;   /* 查询期会复用 scratch，所以不要 const */
    KmvIndex *kmv;
    KmvGridIndex *kmv_grid;
} ScoreUpdateConfig;

typedef struct {
    long long total_candidates;
    long long exact_evals;
} RoundSearchStat;

/*
 * 每次某个 r>=2 promotion 被精算时，记录它当下在 heap 里的“上界分数”和精算后的真实分数
 */
typedef struct {
    int round_idx;
    int center_id;
    int radius;

    double current_ub_score;   /* 当前这一轮，它在 heap 中的上界分数 */
    double exact_score;        /* 当前这一轮精算后的真实分数 */
} ExactEvalEvent;

/*
 * 统一计时统计
 */
typedef struct {
    double load_dataset_sec;

    double sampling_sec;
    double sampling_alloc_sec;
    double sampling_edge_loop_sec;

    double landmark_build_sec;
    double landmark_select_sec;
    double landmark_forward_reach_sec;
    double landmark_reverse_reach_sec;

    double center_build_sec;

    double algorithm_total_sec;
    double search_pool_init_sec;

    double first_round_eval_sec;
    double first_round_clone_active_sec;
    double first_round_clone_init_sec;
    double first_round_clone_memcpy_sec;
    double first_round_collect_added_users_sec;
    double first_round_update_only_sec;
    double first_round_recompute_score_sec;
    long long first_round_centers;
    long long first_round_radius_evals;

    long long first_round_total_candidates;
    long long first_round_exact_evals;

    double later_refresh_sec;
    double later_refresh_collect_users_sec;
    double later_refresh_score_only_sec;
    long long later_refresh_calls;

    double apply_update_sec;
    double apply_collect_users_sec;
    double apply_score_and_update_sec;

    double landmark_score_only_sec;
    double landmark_score_only_reverse_phase_sec;
    double landmark_score_only_reverse_unique_sec;
    double landmark_score_only_forward_phase_sec;
    double landmark_score_only_forward_unique_sec;
    double landmark_score_only_group_phase_sec;
    double landmark_score_only_group_new_group_sec;
    double landmark_score_only_apply_phase_sec;
    double landmark_update_only_sec;
    double landmark_score_and_update_sec;

    double kmv_score_only_sec;
    double kmv_score_only_candidate_phase_sec;
    double kmv_score_only_active_phase_sec;
    double kmv_update_only_sec;
    double kmv_score_and_update_sec;

    double kmv_grid_score_only_sec;
    double kmv_grid_score_only_candidate_phase_sec;
    double kmv_grid_score_only_active_phase_sec;
    double kmv_grid_update_only_sec;
    double kmv_grid_score_and_update_sec;

    double bfs_score_only_sec;
    double bfs_update_only_sec;
    double bfs_score_and_update_sec;

    double generic_score_only_sec;
    double generic_update_only_sec;
    double generic_score_and_update_sec;

    long long landmark_score_only_calls;
    long long landmark_score_only_input_nodes_total;
    long long landmark_score_only_chosen_landmarks_total;
    long long landmark_score_only_touched_nodes_total;
    long long landmark_score_only_touched_groups_total;
    long long landmark_update_only_calls;
    long long landmark_score_and_update_calls;
    long long landmark_rev_entries_scanned;
    long long landmark_fwd_entries_scanned;

    long long kmv_score_only_calls;
    long long kmv_score_only_group_records_scanned;
    long long kmv_score_only_touched_groups_total;
    long long kmv_update_only_calls;
    long long kmv_score_and_update_calls;
    long long kmv_candidate_union_calls;
    long long kmv_active_union_calls;
    long long kmv_union_input_items;

    long long kmv_grid_score_only_calls;
    long long kmv_grid_score_only_input_grids_total;
    long long kmv_grid_cache_hits;
    long long kmv_grid_cache_admits;
    long long kmv_grid_cache_evictions;
    long long kmv_grid_center_cache_extend_calls;
    long long kmv_grid_center_cache_smaller_radius_fallbacks;
    long long kmv_grid_center_cache_hit_radius_hist[KMV_RADIUS_HIST_BINS];
    long long kmv_grid_center_cache_admit_radius_hist[KMV_RADIUS_HIST_BINS];
    long long kmv_grid_center_cache_extend_radius_hist[KMV_RADIUS_HIST_BINS];
    long long kmv_grid_center_cache_fallback_radius_hist[KMV_RADIUS_HIST_BINS];
    long long kmv_grid_score_only_group_records_scanned;
    long long kmv_grid_score_only_sample_entries_scanned;
    long long kmv_grid_score_only_touched_groups_total;
    long long kmv_grid_candidate_first_touches;
    long long kmv_grid_candidate_copy_paths;
    long long kmv_grid_candidate_fullk_skips;
    long long kmv_grid_candidate_insert1_paths;
    long long kmv_grid_candidate_insert2_paths;
    long long kmv_grid_candidate_concat_paths;
    long long kmv_grid_update_only_calls;
    long long kmv_grid_score_and_update_calls;
    long long kmv_grid_candidate_union_calls;
    long long kmv_grid_active_union_calls;
    long long kmv_grid_union_input_items;
    long long kmv_grid_active_copy_paths;
    long long kmv_grid_active_insert1_paths;
    long long kmv_grid_active_insert2_paths;
    long long kmv_grid_active_concat_paths;
    long long kmv_grid_active_fullk_skips;
    long long kmv_grid_active_need_skips;
    long long kmv_grid_active_subset_skips;

    long long bfs_score_only_calls;
    long long bfs_update_only_calls;
    long long bfs_score_and_update_calls;

    long long generic_score_only_calls;
    long long generic_update_only_calls;
    long long generic_score_and_update_calls;

    double heap_ops_sec;

    size_t kmv_grid_center_cache_base_bytes;
    size_t kmv_grid_center_cache_peak_bytes;

    double total_program_sec;
} TimingStats;

#endif
