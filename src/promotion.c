#include "promotion.h"
#include "score_update.h"
#include "kmv_grid.h"
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>

static int abs_int(int x) {
    return (x < 0) ? -x : x;
}

static int global_heap_push(GlobalPromotionHeap *heap, GlobalHeapNode node);

#define KMV_GRID_PROMOTION_CACHE_CAP 0
#define KMV_GRID_CENTER_CACHE_CAP 64

static int kmv_radius_hist_index(int radius) {
    if (radius < 0) {
        return 0;
    }
    if (radius >= KMV_RADIUS_HIST_BINS) {
        return KMV_RADIUS_HIST_BINS - 1;
    }
    return radius;
}

static void update_kmv_grid_center_cache_bytes(
    const GlobalPromotionSearchContext *ctx,
    TimingStats *timing
);

static void kmv_grid_promo_cache_clear_entry(KmvGridPromotionSketchCache *entry) {
    if (entry == NULL) {
        return;
    }
    free(entry->row_offset);
    free(entry->row_sample_offset);
    free(entry->group_id);
    free(entry->group_sample_len);
    free(entry->sample_nodes);
    memset(entry, 0, sizeof(*entry));
}

static int kmv_grid_center_cache_find_slot(
    const GlobalPromotionSearchContext *ctx,
    int center_id
) {
    if (ctx == NULL ||
        ctx->kmv_grid_center_cache_slot_by_center == NULL ||
        center_id < 0) {
        return -1;
    }

    return ctx->kmv_grid_center_cache_slot_by_center[center_id];
}

static int kmv_grid_center_cache_find_victim(
    const GlobalPromotionSearchContext *ctx
) {
    int slot;
    int best_slot = -1;
    double best_priority = 0.0;

    if (ctx == NULL ||
        ctx->kmv_grid_center_cache == NULL ||
        ctx->kmv_grid_center_cache_cap <= 0) {
        return -1;
    }

    for (slot = 0; slot < ctx->kmv_grid_center_cache_cap; slot++) {
        if (!ctx->kmv_grid_center_cache[slot].valid) {
            return slot;
        }
    }

    best_slot = 0;
    best_priority = ctx->kmv_grid_center_cache[0].priority_lambda;
    for (slot = 1; slot < ctx->kmv_grid_center_cache_cap; slot++) {
        if (ctx->kmv_grid_center_cache[slot].priority_lambda < best_priority) {
            best_priority = ctx->kmv_grid_center_cache[slot].priority_lambda;
            best_slot = slot;
        }
    }

    return best_slot;
}

static double kmv_grid_center_cache_floor_lambda(
    const GlobalPromotionSearchContext *ctx
) {
    int slot;
    int has_valid = 0;
    double best_priority = 0.0;

    if (ctx == NULL ||
        ctx->kmv_grid_center_cache == NULL ||
        ctx->kmv_grid_center_cache_cap <= 0) {
        return 0.0;
    }

    for (slot = 0; slot < ctx->kmv_grid_center_cache_cap; slot++) {
        if (!ctx->kmv_grid_center_cache[slot].valid) {
            return -1.0;
        }
        if (!has_valid || ctx->kmv_grid_center_cache[slot].priority_lambda < best_priority) {
            best_priority = ctx->kmv_grid_center_cache[slot].priority_lambda;
            has_valid = 1;
        }
    }

    return has_valid ? best_priority : -1.0;
}

static int kmv_grid_center_cache_should_capture_lambda(
    const GlobalPromotionSearchContext *ctx,
    int radius,
    double lambda
) {
    double floor_lambda;

    if (ctx == NULL) {
        return 0;
    }
    if (radius <= 1 || ctx->kmv_grid_center_cache_cap <= 0 || lambda <= 0.0) {
        return 0;
    }

    floor_lambda = kmv_grid_center_cache_floor_lambda(ctx);
    if (floor_lambda < 0.0) {
        return 1;
    }

    return lambda > floor_lambda;
}

static int kmv_grid_center_cache_admit(
    GlobalPromotionSearchContext *ctx,
    int center_id,
    int radius,
    double priority_lambda,
    KmvGridPromotionSketchCache *capture,
    TimingStats *timing
) {
    int slot;
    int old_center_id;

    if (ctx == NULL ||
        capture == NULL ||
        !capture->valid ||
        center_id < 0 ||
        ctx->kmv_grid_center_cache == NULL ||
        ctx->kmv_grid_center_cache_slot_by_center == NULL) {
        return -1;
    }

    slot = kmv_grid_center_cache_find_slot(ctx, center_id);
    if (slot < 0) {
        slot = kmv_grid_center_cache_find_victim(ctx);
    }
    if (slot < 0) {
        return -1;
    }

    old_center_id = ctx->kmv_grid_center_cache[slot].valid
        ? ctx->kmv_grid_center_cache[slot].owner_center_id
        : -1;
    if (old_center_id >= 0 && ctx->kmv_grid_center_cache_slot_by_center != NULL) {
        ctx->kmv_grid_center_cache_slot_by_center[old_center_id] = -1;
        if (timing != NULL) {
            timing->kmv_grid_cache_evictions += 1;
        }
    }

    kmv_grid_promo_cache_clear_entry(&ctx->kmv_grid_center_cache[slot]);
    ctx->kmv_grid_center_cache[slot] = *capture;
    ctx->kmv_grid_center_cache[slot].valid = 1;
    ctx->kmv_grid_center_cache[slot].cand_id = -1;
    ctx->kmv_grid_center_cache[slot].owner_center_id = center_id;
    ctx->kmv_grid_center_cache[slot].owner_radius = radius;
    ctx->kmv_grid_center_cache[slot].priority_lambda = priority_lambda;
    ctx->kmv_grid_center_cache_slot_by_center[center_id] = slot;
    if (timing != NULL) {
        timing->kmv_grid_cache_admits += 1;
        timing->kmv_grid_center_cache_admit_radius_hist[
            kmv_radius_hist_index(radius)
        ] += 1;
    }

    memset(capture, 0, sizeof(*capture));
    return 0;
}

static size_t kmv_grid_center_cache_entry_bytes(
    const KmvGridPromotionSketchCache *entry
) {
    if (entry == NULL || !entry->valid) {
        return 0;
    }

    return
        sizeof(uint32_t) * (size_t)(entry->W + 1) +
        sizeof(uint32_t) * (size_t)(entry->W + 1) +
        sizeof(uint16_t) * (size_t)entry->total_group_records +
        sizeof(uint16_t) * (size_t)entry->total_group_records +
        sizeof(uint16_t) * (size_t)entry->total_sample_count;
}

static size_t kmv_grid_center_cache_runtime_bytes(
    const GlobalPromotionSearchContext *ctx
) {
    size_t total = 0;
    int i;

    if (ctx == NULL) {
        return 0;
    }

    total += sizeof(KmvGridPromotionSketchCache) * (size_t)ctx->kmv_grid_center_cache_cap;
    total += sizeof(int) * (size_t)((ctx->kmv_grid_center_cache_slot_by_center != NULL)
        ? ctx->num_centers_total : 0);
    total += sizeof(int) * (size_t)((ctx->grid_buf != NULL) ? ctx->grid_buf_cap : 0);

    if (ctx->kmv_grid_center_cache != NULL) {
        for (i = 0; i < ctx->kmv_grid_center_cache_cap; i++) {
            total += kmv_grid_center_cache_entry_bytes(&ctx->kmv_grid_center_cache[i]);
        }
    }

    return total;
}

static void update_kmv_grid_center_cache_bytes(
    const GlobalPromotionSearchContext *ctx,
    TimingStats *timing
) {
    size_t current;

    if (timing == NULL || ctx == NULL) {
        return;
    }

    current = kmv_grid_center_cache_runtime_bytes(ctx);
    timing->kmv_grid_center_cache_base_bytes =
        sizeof(KmvGridPromotionSketchCache) * (size_t)ctx->kmv_grid_center_cache_cap +
        sizeof(int) * (size_t)((ctx->kmv_grid_center_cache_slot_by_center != NULL)
            ? ctx->num_centers_total : 0) +
        sizeof(int) * (size_t)((ctx->grid_buf != NULL) ? ctx->grid_buf_cap : 0);
    if (current > timing->kmv_grid_center_cache_peak_bytes) {
        timing->kmv_grid_center_cache_peak_bytes = current;
    }
}

static int collect_items_from_promotion_by_mode(
    const Dataset *data,
    const ScoreUpdateConfig *cfg,
    int center_id,
    int r,
    int *out_items,
    int max_out
) {
    if (data == NULL || cfg == NULL || out_items == NULL || max_out <= 0) {
        return -1;
    }

    if (cfg->mode == CSU_MODE_KMV_GRID) {
        return get_occupied_grids_in_radius(
            &data->grids,
            &data->centers,
            center_id,
            r,
            out_items,
            max_out
        );
    }

    return collect_users_from_promotion(
        &data->grids,
        &data->centers,
        center_id,
        r,
        out_items,
        max_out
    );
}

static unsigned int promo_kmv_mix32(unsigned int x) {
    x ^= x >> 16;
    x *= 0x7feb352du;
    x ^= x >> 15;
    x *= 0x846ca68bu;
    x ^= x >> 16;
    return x;
}

static unsigned int promo_kmv_priority_value(const KmvGridIndex *index, uint16_t x) {
    if (index->priority_cache != NULL && (int)x < index->priority_cache_count) {
        return index->priority_cache[x];
    }
    return promo_kmv_mix32(x);
}

static int promo_kmv_compare_nodes(const KmvGridIndex *index, uint16_t a, uint16_t b) {
    unsigned int pa = promo_kmv_priority_value(index, a);
    unsigned int pb = promo_kmv_priority_value(index, b);

    if (pa < pb) return -1;
    if (pa > pb) return 1;
    if (a < b) return -1;
    if (a > b) return 1;
    return 0;
}

static uint16_t promo_kmv_union_sorted(
    const KmvGridIndex *index,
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
            (i < (int)a_size && promo_kmv_compare_nodes(index, a[i], b[j]) <= 0)) {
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

static uint16_t promo_kmv_concat_if_disjoint(
    const KmvGridIndex *index,
    const uint16_t *a,
    uint16_t a_size,
    const uint16_t *b,
    uint16_t b_size,
    uint16_t *out,
    int k
) {
    uint16_t out_size;
    uint16_t take_b;
    uint16_t take_a;

    if (a_size == 0 || b_size == 0) {
        return 0;
    }

    if (promo_kmv_compare_nodes(index, a[a_size - 1], b[0]) < 0) {
        out_size = a_size;
        memcpy(out, a, sizeof(uint16_t) * (size_t)a_size);
        if (out_size >= (uint16_t)k) {
            return out_size;
        }
        take_b = (uint16_t)(((uint16_t)k - out_size < b_size) ? ((uint16_t)k - out_size) : b_size);
        memcpy(out + out_size, b, sizeof(uint16_t) * (size_t)take_b);
        return (uint16_t)(out_size + take_b);
    }

    if (promo_kmv_compare_nodes(index, b[b_size - 1], a[0]) < 0) {
        take_b = (uint16_t)((b_size < (uint16_t)k) ? b_size : (uint16_t)k);
        memcpy(out, b, sizeof(uint16_t) * (size_t)take_b);
        if (take_b >= (uint16_t)k) {
            return take_b;
        }
        take_a = (uint16_t)(((uint16_t)k - take_b < a_size) ? ((uint16_t)k - take_b) : a_size);
        memcpy(out + take_b, a, sizeof(uint16_t) * (size_t)take_a);
        return (uint16_t)(take_b + take_a);
    }

    return 0;
}

static uint16_t promo_kmv_insert_one_sorted(
    const KmvGridIndex *index,
    uint16_t *nodes,
    uint16_t size,
    uint16_t node,
    int k
) {
    int pos = 0;

    while (pos < (int)size) {
        int cmp = promo_kmv_compare_nodes(index, node, nodes[pos]);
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

static int promo_kmv_estimate_size(
    const KmvGridIndex *index,
    const uint16_t *nodes,
    uint16_t size
) {
    double p;
    double est;
    int k = index->build_k;

    if (nodes == NULL || k <= 0 || size <= 0) {
        return 0;
    }
    if ((int)size < k) {
        return (int)size;
    }

    p = ((double)promo_kmv_priority_value(index, nodes[k - 1]) + 1.0) / 4294967296.0;
    if (p <= 0.0) {
        return (int)size;
    }

    if (k <= 1) {
        est = 1.0 / p;
    } else {
        est = (double)(k - 1) / p;
    }
    if (est < (double)size) {
        est = (double)size;
    }
    return (int)(est + 0.5);
}

static void ensure_kmv_grid_need_cache(
    const Dataset *data,
    KmvGridIndex *index,
    double theta
) {
    int g;

    if (index->need_cache_valid && index->need_cache_theta == theta) {
        return;
    }

    for (g = 0; g < index->num_groups; g++) {
        int need = (int)ceil(theta * (double)data->groups.meta[g].size);
        if (need < 1) {
            need = 1;
        }
        index->need_cache[g] = need;
    }
    index->need_cache_theta = theta;
    index->need_cache_valid = 1;
}

static int accumulate_kmv_grid_row_into_candidate(
    KmvGridIndex *index,
    int w,
    int grid_id,
    unsigned int stamp,
    int *touched_group_count
) {
    size_t row_idx;
    uint32_t begin;
    uint32_t end;
    uint32_t sample_pos;
    uint32_t row_sample_end;
    uint32_t p;

    if (grid_id < 0 || grid_id >= index->num_grids) {
        return -1;
    }

    row_idx = (size_t)w * (size_t)index->num_grids + (size_t)grid_id;
    begin = index->row_offset[row_idx];
    end = index->row_offset[row_idx + 1];
    sample_pos = index->row_sample_offset[row_idx];
    row_sample_end = index->row_sample_offset[row_idx + 1];

    for (p = begin; p < end; p++) {
        int g = (int)index->group_id[p];
        size_t base = (size_t)g * (size_t)index->build_k;
        uint16_t q = index->group_sample_len[p];
        uint16_t concat_size;

        if (g < 0 || g >= index->num_groups) {
            return -1;
        }
        if (q == 0) {
            continue;
        }
        if (q > (uint16_t)index->build_k) {
            return -1;
        }
        if (sample_pos > row_sample_end || (uint64_t)sample_pos + (uint64_t)q > (uint64_t)row_sample_end) {
            return -1;
        }

        if (index->candidate_group_seen[g] != stamp) {
            index->candidate_group_seen[g] = stamp;
            index->candidate_size[g] = 0;
            if (*touched_group_count < 0 || *touched_group_count >= index->num_groups) {
                return -1;
            }
            index->candidate_touched_groups[(*touched_group_count)++] = g;
        }

        if (index->candidate_size[g] == 0) {
            memcpy(
                index->candidate_nodes + base,
                index->sample_nodes + sample_pos,
                sizeof(uint16_t) * (size_t)q
            );
            index->candidate_size[g] = q;
            sample_pos += (uint32_t)q;
            continue;
        }

        if (index->candidate_size[g] == (uint16_t)index->build_k &&
            promo_kmv_compare_nodes(
                index,
                index->sample_nodes[sample_pos],
                index->candidate_nodes[base + (size_t)index->candidate_size[g] - 1]
            ) >= 0) {
            sample_pos += (uint32_t)q;
            continue;
        }

        if (q == 1) {
            index->candidate_size[g] = promo_kmv_insert_one_sorted(
                index,
                index->candidate_nodes + base,
                index->candidate_size[g],
                index->sample_nodes[sample_pos],
                index->build_k
            );
            sample_pos += 1;
            continue;
        }

        if (q == 2) {
            index->candidate_size[g] = promo_kmv_insert_one_sorted(
                index,
                index->candidate_nodes + base,
                index->candidate_size[g],
                index->sample_nodes[sample_pos],
                index->build_k
            );
            index->candidate_size[g] = promo_kmv_insert_one_sorted(
                index,
                index->candidate_nodes + base,
                index->candidate_size[g],
                index->sample_nodes[sample_pos + 1],
                index->build_k
            );
            sample_pos += 2;
            continue;
        }

        concat_size = promo_kmv_concat_if_disjoint(
            index,
            index->candidate_nodes + base,
            index->candidate_size[g],
            index->sample_nodes + sample_pos,
            q,
            index->merge_nodes,
            index->build_k
        );
        if (concat_size > 0) {
            index->candidate_size[g] = concat_size;
            memcpy(
                index->candidate_nodes + base,
                index->merge_nodes,
                sizeof(uint16_t) * (size_t)concat_size
            );
            sample_pos += (uint32_t)q;
            continue;
        }

        index->candidate_size[g] = promo_kmv_union_sorted(
            index,
            index->candidate_nodes + base,
            index->candidate_size[g],
            index->sample_nodes + sample_pos,
            q,
            index->merge_nodes,
            index->build_k
        );
        if (index->candidate_size[g] > 0) {
            memcpy(
                index->candidate_nodes + base,
                index->merge_nodes,
                sizeof(uint16_t) * (size_t)index->candidate_size[g]
            );
        }
        sample_pos += (uint32_t)q;
    }

    return 0;
}

static double score_current_kmv_grid_candidate(
    const Dataset *data,
    KmvGridIndex *index,
    int touched_group_count
) {
    double score = 0.0;
    int i;

    for (i = 0; i < touched_group_count; i++) {
        int g = index->candidate_touched_groups[i];
        size_t base = (size_t)g * (size_t)index->build_k;
        uint16_t sz = index->candidate_size[g];
        int est;
        int need;
        double inc_score;

        if (sz == 0) {
            continue;
        }

        est = promo_kmv_estimate_size(index, index->candidate_nodes + base, sz);
        if (est > data->groups.meta[g].size) {
            est = data->groups.meta[g].size;
        }

        need = index->need_cache[g];
        inc_score = est / (double)need;
        if (inc_score > 1.0) {
            inc_score = 1.0;
        }
        score += inc_score;
    }

    return score;
}

static int promo_kmv_grid_cache_reserve(
    KmvGridPromotionSketchCache *cache,
    uint32_t add_groups,
    uint32_t add_samples
) {
    uint32_t need_groups;
    uint32_t need_samples;
    uint16_t *new_group_id;
    uint16_t *new_group_len;
    uint16_t *new_samples;

    if (cache == NULL) {
        return -1;
    }

    need_groups = cache->total_group_records + add_groups;
    need_samples = cache->total_sample_count + add_samples;

    new_group_id = (uint16_t *)realloc(cache->group_id, sizeof(uint16_t) * (size_t)need_groups);
    if (new_group_id == NULL) {
        return -1;
    }
    cache->group_id = new_group_id;

    new_group_len = (uint16_t *)realloc(cache->group_sample_len, sizeof(uint16_t) * (size_t)need_groups);
    if (new_group_len == NULL) {
        return -1;
    }
    cache->group_sample_len = new_group_len;

    new_samples = (uint16_t *)realloc(cache->sample_nodes, sizeof(uint16_t) * (size_t)need_samples);
    if (new_samples == NULL) {
        return -1;
    }
    cache->sample_nodes = new_samples;

    return 0;
}

static int promo_kmv_grid_capture_world_candidate(
    KmvGridPromotionSketchCache *capture,
    KmvGridIndex *index,
    int w,
    int touched_group_count
) {
    uint32_t add_groups = 0;
    uint32_t add_samples = 0;
    uint32_t group_cursor;
    uint32_t sample_cursor;
    int i;

    if (capture == NULL || index == NULL || w < 0 || w >= capture->W) {
        return -1;
    }

    group_cursor = capture->total_group_records;
    sample_cursor = capture->total_sample_count;
    capture->row_offset[w] = group_cursor;
    capture->row_sample_offset[w] = sample_cursor;

    for (i = 0; i < touched_group_count; i++) {
        int g = index->candidate_touched_groups[i];
        uint16_t sz = index->candidate_size[g];

        if (sz == 0) {
            continue;
        }

        add_groups += 1u;
        add_samples += (uint32_t)sz;
    }

    if (add_groups > 0 && promo_kmv_grid_cache_reserve(capture, add_groups, add_samples) != 0) {
        return -1;
    }

    for (i = 0; i < touched_group_count; i++) {
        int g = index->candidate_touched_groups[i];
        uint16_t sz = index->candidate_size[g];
        size_t base = (size_t)g * (size_t)index->build_k;

        if (sz == 0) {
            continue;
        }

        capture->group_id[group_cursor] = (uint16_t)g;
        capture->group_sample_len[group_cursor] = sz;
        memcpy(
            capture->sample_nodes + sample_cursor,
            index->candidate_nodes + base,
            sizeof(uint16_t) * (size_t)sz
        );
        group_cursor += 1u;
        sample_cursor += (uint32_t)sz;
    }

    capture->total_group_records = group_cursor;
    capture->total_sample_count = sample_cursor;
    capture->row_offset[w + 1] = group_cursor;
    capture->row_sample_offset[w + 1] = sample_cursor;
    return 0;
}

static int build_kmv_grid_candidate_cache_for_promotion(
    KmvGridIndex *index,
    const int *grid_set,
    int grid_count,
    KmvGridPromotionSketchCache *capture
) {
    int w;

    if (index == NULL || grid_set == NULL || grid_count < 0 || capture == NULL) {
        return -1;
    }

    kmv_grid_promo_cache_clear_entry(capture);

    capture->W = index->W;
    capture->row_offset = (uint32_t *)calloc((size_t)capture->W + 1u, sizeof(uint32_t));
    capture->row_sample_offset = (uint32_t *)calloc((size_t)capture->W + 1u, sizeof(uint32_t));
    if (capture->row_offset == NULL || capture->row_sample_offset == NULL) {
        kmv_grid_promo_cache_clear_entry(capture);
        return -1;
    }

    for (w = 0; w < index->W; w++) {
        unsigned int stamp;
        int touched_group_count = 0;
        int i;

        index->candidate_group_stamp++;
        if (index->candidate_group_stamp == 0) {
            memset(index->candidate_group_seen, 0, sizeof(unsigned int) * (size_t)index->num_groups);
            index->candidate_group_stamp = 1;
        }
        stamp = index->candidate_group_stamp;

        for (i = 0; i < grid_count; i++) {
            if (accumulate_kmv_grid_row_into_candidate(
                    index, w, grid_set[i], stamp, &touched_group_count) != 0) {
                kmv_grid_promo_cache_clear_entry(capture);
                return -1;
            }
        }

        if (promo_kmv_grid_capture_world_candidate(capture, index, w, touched_group_count) != 0) {
            kmv_grid_promo_cache_clear_entry(capture);
            return -1;
        }
    }

    capture->valid = 1;
    return 0;
}

static int load_kmv_grid_cached_world_candidate_into_scratch(
    KmvGridIndex *index,
    const KmvGridPromotionSketchCache *cache,
    int w,
    unsigned int stamp,
    int *touched_group_count
) {
    uint32_t p;
    uint32_t sample_pos;

    if (index == NULL || cache == NULL || touched_group_count == NULL ||
        w < 0 || w >= cache->W) {
        return -1;
    }

    sample_pos = cache->row_sample_offset[w];
    for (p = cache->row_offset[w]; p < cache->row_offset[w + 1]; p++) {
        int g = (int)cache->group_id[p];
        uint16_t sz = cache->group_sample_len[p];
        size_t base = (size_t)g * (size_t)index->build_k;

        if (g < 0 || g >= index->num_groups) {
            return -1;
        }
        if (sz == 0 || sz > (uint16_t)index->build_k) {
            return -1;
        }

        if (index->candidate_group_seen[g] == stamp) {
            return -1;
        }
        index->candidate_group_seen[g] = stamp;
        index->candidate_size[g] = sz;
        if (*touched_group_count < 0 || *touched_group_count >= index->num_groups) {
            return -1;
        }
        index->candidate_touched_groups[(*touched_group_count)++] = g;
        memcpy(
            index->candidate_nodes + base,
            cache->sample_nodes + sample_pos,
            sizeof(uint16_t) * (size_t)sz
        );
        sample_pos += (uint32_t)sz;
    }

    if (sample_pos != cache->row_sample_offset[w + 1]) {
        return -1;
    }

    return 0;
}

static int extend_kmv_grid_candidate_cache_for_center(
    const Dataset *data,
    KmvGridIndex *index,
    int center_id,
    int new_radius,
    int *grid_buf,
    KmvGridPromotionSketchCache *cache
) {
    KmvGridPromotionSketchCache next = {0};
    int w;

    if (data == NULL || index == NULL || grid_buf == NULL || cache == NULL || !cache->valid) {
        return -1;
    }
    if (cache->owner_center_id != center_id || new_radius < cache->owner_radius) {
        return -1;
    }
    if (new_radius == cache->owner_radius) {
        return 0;
    }

    next.W = index->W;
    next.owner_center_id = center_id;
    next.owner_radius = new_radius;
    next.row_offset = (uint32_t *)calloc((size_t)next.W + 1u, sizeof(uint32_t));
    next.row_sample_offset = (uint32_t *)calloc((size_t)next.W + 1u, sizeof(uint32_t));
    if (next.row_offset == NULL || next.row_sample_offset == NULL) {
        kmv_grid_promo_cache_clear_entry(&next);
        return -1;
    }

    for (w = 0; w < index->W; w++) {
        unsigned int stamp;
        int touched_group_count = 0;
        int r;

        index->candidate_group_stamp++;
        if (index->candidate_group_stamp == 0) {
            memset(index->candidate_group_seen, 0, sizeof(unsigned int) * (size_t)index->num_groups);
            index->candidate_group_stamp = 1;
        }
        stamp = index->candidate_group_stamp;

        if (load_kmv_grid_cached_world_candidate_into_scratch(
                index, cache, w, stamp, &touched_group_count) != 0) {
            kmv_grid_promo_cache_clear_entry(&next);
            return -1;
        }

        for (r = cache->owner_radius + 1; r <= new_radius; r++) {
            int add_count = get_occupied_added_grids(
                &data->grids,
                &data->centers,
                center_id,
                r,
                grid_buf,
                data->grids.num_grids
            );
            int i;

            if (add_count < 0) {
                kmv_grid_promo_cache_clear_entry(&next);
                return -1;
            }

            for (i = 0; i < add_count; i++) {
                if (accumulate_kmv_grid_row_into_candidate(
                        index, w, grid_buf[i], stamp, &touched_group_count) != 0) {
                    kmv_grid_promo_cache_clear_entry(&next);
                    return -1;
                }
            }
        }

        if (promo_kmv_grid_capture_world_candidate(&next, index, w, touched_group_count) != 0) {
            kmv_grid_promo_cache_clear_entry(&next);
            return -1;
        }
    }

    next.valid = 1;
    kmv_grid_promo_cache_clear_entry(cache);
    *cache = next;
    return 0;
}

static int init_global_promotion_search_kmv_grid(
    const Dataset *data,
    const ScoreUpdateConfig *cfg,
    double theta,
    int initial_r_max,
    int c_value,
    GlobalPromotionSearchContext *ctx,
    int *cover_buf
) {
    KmvGridIndex *index;
    int center;

    if (cfg == NULL || cfg->kmv_grid == NULL || ctx == NULL || cover_buf == NULL) {
        return -1;
    }

    index = cfg->kmv_grid;
    ensure_kmv_grid_need_cache(data, index, theta);

    for (center = 0; center < data->centers.num_centers; center++) {
        int start_r = data->centers.meta[center].min_required_radius;
        int r;
        double *exact_scores;

        if (start_r > initial_r_max) {
            continue;
        }

        exact_scores = (double *)calloc((size_t)(initial_r_max + 1), sizeof(double));
        if (exact_scores == NULL) {
            return -1;
        }

        for (r = start_r; r <= initial_r_max; r++) {
            exact_scores[r] = 0.0;
        }

        for (int w = 0; w < index->W; w++) {
            unsigned int stamp;
            int touched_group_count = 0;
            int cover_count;

            index->candidate_group_stamp++;
            if (index->candidate_group_stamp == 0) {
                memset(index->candidate_group_seen, 0, sizeof(unsigned int) * (size_t)index->num_groups);
                index->candidate_group_stamp = 1;
            }
            stamp = index->candidate_group_stamp;

            cover_count = get_occupied_grids_in_radius(
                &data->grids, &data->centers, center, start_r,
                cover_buf, data->grids.num_grids
            );
            if (cover_count < 0) {
                free(exact_scores);
                return -1;
            }

            for (int i = 0; i < cover_count; i++) {
                if (accumulate_kmv_grid_row_into_candidate(
                        index, w, cover_buf[i], stamp, &touched_group_count) != 0) {
                    free(exact_scores);
                    return -1;
                }
            }
            exact_scores[start_r] += score_current_kmv_grid_candidate(data, index, touched_group_count);

            for (r = start_r + 1; r <= initial_r_max; r++) {
                int add_count = get_occupied_added_grids(
                    &data->grids, &data->centers, center, r,
                    cover_buf, data->grids.num_grids
                );
                if (add_count < 0) {
                    free(exact_scores);
                    return -1;
                }

                for (int i = 0; i < add_count; i++) {
                    if (accumulate_kmv_grid_row_into_candidate(
                            index, w, cover_buf[i], stamp, &touched_group_count) != 0) {
                        free(exact_scores);
                        return -1;
                    }
                }
                exact_scores[r] += score_current_kmv_grid_candidate(data, index, touched_group_count);
            }
        }

        for (r = start_r; r <= initial_r_max; r++) {
            double exact_score = exact_scores[r];
            int cost = cost_of_radius(r, c_value);
            double exact_lambda = (cost > 0) ? (exact_score / (double)cost) : 0.0;

            ctx->cands[ctx->num_cands] = (GlobalPromotionCandidate){
                .center_id = center,
                .radius = r,
                .static_ub_score = exact_score,
                .static_ub_lambda = exact_lambda,
                .cached_score = exact_score,
                .cached_lambda = exact_lambda,
                .current_key_lambda = exact_lambda,
                .last_eval_version = 0,
                .kmv_grid_cache_slot = -1
            };

            if (global_heap_push(&ctx->heap, (GlobalHeapNode){
                    .cand_id = ctx->num_cands,
                    .key_lambda = exact_lambda
                }) != 0) {
                free(exact_scores);
                return -1;
            }

            ctx->num_cands++;
            ctx->initial_exact_evals += 1;
        }

        free(exact_scores);
    }

    return 0;
}

/* 中心是 (cx, cy)，被覆盖对象是 occupied grid */
static int manhattan_dist_center_to_grid(int cx, int cy, const GridMeta *b) {
    return abs_int(cx - b->grid_x) + abs_int(cy - b->grid_y);
}

static int occupied_grid_in_radius(int cx, int cy, const GridMeta *b, int r) {
    if (r < 1) return 0;
    return manhattan_dist_center_to_grid(cx, cy, b) <= (r - 1);
}

static int occupied_grid_in_added_ring(int cx, int cy, const GridMeta *b, int r) {
    if (r < 1) return 0;
    return manhattan_dist_center_to_grid(cx, cy, b) == (r - 1);
}

int cost_of_radius(int r, int c_value) {
    if (r < 1) return -1;
    return 2 * r * r - 2 * r + 1 + c_value;
}

int get_occupied_grids_in_radius(
    const GridSet *grids,
    const CenterSet *centers,
    int center_id,
    int r,
    int *out_grid_ids,
    int max_out
) {
    int i;
    int count = 0;
    int cx, cy;

    if (grids == NULL || centers == NULL || out_grid_ids == NULL || max_out <= 0) {
        return -1;
    }

    if (center_id < 0 || center_id >= centers->num_centers) {
        return -1;
    }

    cx = centers->meta[center_id].grid_x;
    cy = centers->meta[center_id].grid_y;

    for (i = 0; i < grids->num_grids; i++) {
        if (occupied_grid_in_radius(cx, cy, &grids->meta[i], r)) {
            if (count >= max_out) {
                return -1;
            }
            out_grid_ids[count++] = i;
        }
    }

    return count;
}

int get_occupied_added_grids(
    const GridSet *grids,
    const CenterSet *centers,
    int center_id,
    int r,
    int *out_grid_ids,
    int max_out
) {
    int i;
    int count = 0;
    int cx, cy;

    if (grids == NULL || centers == NULL || out_grid_ids == NULL || max_out <= 0) {
        return -1;
    }

    if (center_id < 0 || center_id >= centers->num_centers) {
        return -1;
    }

    cx = centers->meta[center_id].grid_x;
    cy = centers->meta[center_id].grid_y;

    for (i = 0; i < grids->num_grids; i++) {
        if (occupied_grid_in_added_ring(cx, cy, &grids->meta[i], r)) {
            if (count >= max_out) {
                return -1;
            }
            out_grid_ids[count++] = i;
        }
    }

    return count;
}

int collect_users_from_promotion(
    const GridSet *grids,
    const CenterSet *centers,
    int center_id,
    int r,
    int *out_users,
    int max_out
) {
    int *covered_grids = NULL;
    int covered_count;
    int i, p;
    int total_users = 0;

    if (grids == NULL || centers == NULL || out_users == NULL || max_out <= 0) {
        return -1;
    }

    covered_grids = (int *)malloc(sizeof(int) * grids->num_grids);
    if (covered_grids == NULL) {
        return -1;
    }

    covered_count = get_occupied_grids_in_radius(
        grids,
        centers,
        center_id,
        r,
        covered_grids,
        grids->num_grids
    );

    if (covered_count < 0) {
        free(covered_grids);
        return -1;
    }

    for (i = 0; i < covered_count; i++) {
        int gid = covered_grids[i];
        int start = grids->member_start[gid];
        int end = grids->member_start[gid + 1];

        for (p = start; p < end; p++) {
            if (total_users >= max_out) {
                free(covered_grids);
                return -1;
            }
            out_users[total_users++] = grids->members_flat[p];
        }
    }

    free(covered_grids);
    return total_users;
}

int collect_users_from_added_grids(
    const GridSet *grids,
    const CenterSet *centers,
    int center_id,
    int r,
    int *out_users,
    int max_out
) {
    int *added_grids = NULL;
    int added_count;
    int i, p;
    int total_users = 0;

    if (grids == NULL || centers == NULL || out_users == NULL || max_out <= 0) {
        return -1;
    }

    added_grids = (int *)malloc(sizeof(int) * grids->num_grids);
    if (added_grids == NULL) {
        return -1;
    }

    added_count = get_occupied_added_grids(
        grids,
        centers,
        center_id,
        r,
        added_grids,
        grids->num_grids
    );

    if (added_count < 0) {
        free(added_grids);
        return -1;
    }

    for (i = 0; i < added_count; i++) {
        int gid = added_grids[i];
        int start = grids->member_start[gid];
        int end = grids->member_start[gid + 1];

        for (p = start; p < end; p++) {
            if (total_users >= max_out) {
                free(added_grids);
                return -1;
            }
            out_users[total_users++] = grids->members_flat[p];
        }
    }

    free(added_grids);
    return total_users;
}

/* =========================================================
   全局 heap 内部工具
   ========================================================= */

static void global_heap_swap(GlobalHeapNode *a, GlobalHeapNode *b) {
    GlobalHeapNode tmp = *a;
    *a = *b;
    *b = tmp;
}

static int global_heap_init(GlobalPromotionHeap *heap, int cap) {
    if (heap == NULL || cap <= 0) return -1;
    heap->arr = (GlobalHeapNode *)malloc(sizeof(GlobalHeapNode) * cap);
    if (heap->arr == NULL) return -1;
    heap->size = 0;
    heap->cap = cap;
    return 0;
}

static void global_heap_free(GlobalPromotionHeap *heap) {
    if (heap == NULL) return;
    free(heap->arr);
    heap->arr = NULL;
    heap->size = 0;
    heap->cap = 0;
}

static int global_heap_push(GlobalPromotionHeap *heap, GlobalHeapNode node) {
    int i, p;

    if (heap == NULL) return -1;

    if (heap->size >= heap->cap) {
        int new_cap = heap->cap * 2;
        GlobalHeapNode *new_arr =
            (GlobalHeapNode *)realloc(heap->arr, sizeof(GlobalHeapNode) * new_cap);
        if (new_arr == NULL) return -1;
        heap->arr = new_arr;
        heap->cap = new_cap;
    }

    i = heap->size++;
    heap->arr[i] = node;

    while (i > 0) {
        p = (i - 1) / 2;
        if (heap->arr[p].key_lambda >= heap->arr[i].key_lambda) break;
        global_heap_swap(&heap->arr[p], &heap->arr[i]);
        i = p;
    }

    return 0;
}

static int global_heap_pop(GlobalPromotionHeap *heap, GlobalHeapNode *out) {
    int i, l, r, best;

    if (heap == NULL || out == NULL || heap->size <= 0) return -1;

    *out = heap->arr[0];
    heap->size--;

    if (heap->size == 0) return 0;

    heap->arr[0] = heap->arr[heap->size];
    i = 0;

    while (1) {
        l = i * 2 + 1;
        r = i * 2 + 2;
        best = i;

        if (l < heap->size && heap->arr[l].key_lambda > heap->arr[best].key_lambda) best = l;
        if (r < heap->size && heap->arr[r].key_lambda > heap->arr[best].key_lambda) best = r;
        if (best == i) break;

        global_heap_swap(&heap->arr[i], &heap->arr[best]);
        i = best;
    }

    return 0;
}

static int candidate_is_currently_valid(
    const GlobalPromotionCandidate *cand,
    const GlobalPromotionSearchContext *ctx,
    int current_r_max
) {
    if (cand == NULL || ctx == NULL) return 0;

    if (cand->radius > current_r_max) {
        return 0;
    }

    if (cand->radius <= ctx->selected_max_r[cand->center_id]) {
        return 0;
    }

    return 1;
}

static double exact_score_for_candidate_current_active(
    const Dataset *data,
    const SamplingResult *sampling,
    const ScoreUpdateConfig *cfg,
    const ActiveState *active,
    double theta,
    int center_id,
    int r,
    int *user_buf,
    TimingStats *timing,
    int *user_count_out
) {
    int user_count;

    user_count = collect_items_from_promotion_by_mode(
        data,
        cfg,
        center_id,
        r,
        user_buf,
        data->grids.num_members
    );

    if (user_count_out != NULL) {
        *user_count_out = user_count;
    }

    if (user_count <= 0) {
        return (user_count < 0) ? -1.0 : 0.0;
    }

    return compute_score_or_update(
        data,
        sampling,
        cfg,
        (ActiveState *)active,
        user_buf,
        user_count,
        theta,
        CSU_CASE_SCORE_ONLY,
        timing
    );
}

#if 0
/* Per-round analysis disabled; keep original event collection text for future reuse. */
static int append_exact_eval_event(
    GlobalPromotionSearchContext *ctx,
    ExactEvalEvent ev
) {
    if (ctx == NULL) {
        return -1;
    }

    if (ctx->num_events >= ctx->cap_events) {
        int new_cap = (ctx->cap_events <= 0) ? 256 : (ctx->cap_events * 2);
        ExactEvalEvent *new_arr =
            (ExactEvalEvent *)realloc(ctx->events, sizeof(ExactEvalEvent) * new_cap);
        if (new_arr == NULL) {
            return -1;
        }
        ctx->events = new_arr;
        ctx->cap_events = new_cap;
    }

    ctx->events[ctx->num_events++] = ev;
    return 0;
}
#endif

/* =========================================================
   初始化全局 lazy-heap 候选池
   ========================================================= */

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
) {
    int center, r, gid;
    int *cover_buf = NULL;

    if (data == NULL || sampling == NULL || cfg == NULL ||
        base_active == NULL || ctx == NULL) {
        return -1;
    }

    memset(ctx, 0, sizeof(*ctx));
    ctx->active_version = 0;
    ctx->num_centers_total = data->centers.num_centers;
    ctx->grid_buf_cap = 0;
    ctx->events = NULL;
    ctx->num_events = 0;
    ctx->cap_events = 0;
    ctx->kmv_grid_cache = NULL;
    ctx->kmv_grid_cache_cap = 0;
    ctx->kmv_grid_center_cache = NULL;
    ctx->kmv_grid_center_cache_cap = 0;
    ctx->kmv_grid_center_cache_slot_by_center = NULL;

    ctx->selected_max_r = (int *)calloc(data->centers.num_centers, sizeof(int));
    ctx->grid_singleton_score = (double *)calloc(data->grids.num_grids, sizeof(double));
    ctx->user_buf = (int *)malloc(sizeof(int) * data->grids.num_members);
    if (cfg->mode == CSU_MODE_KMV_GRID && KMV_GRID_CENTER_CACHE_CAP > 0) {
        ctx->grid_buf = (int *)malloc(sizeof(int) * data->grids.num_grids);
        ctx->grid_buf_cap = data->grids.num_grids;
    } else {
        ctx->grid_buf = NULL;
    }
    cover_buf = (int *)malloc(sizeof(int) * data->grids.num_grids);

    if (ctx->selected_max_r == NULL || ctx->grid_singleton_score == NULL ||
        ctx->user_buf == NULL ||
        (cfg->mode == CSU_MODE_KMV_GRID && KMV_GRID_CENTER_CACHE_CAP > 0 && ctx->grid_buf == NULL) ||
        cover_buf == NULL) {
        free(cover_buf);
        free_global_promotion_search(ctx);
        return -1;
    }

    ctx->cap = 0;
    for (center = 0; center < data->centers.num_centers; center++) {
        int start_r = data->centers.meta[center].min_required_radius;
        if (start_r <= initial_r_max) {
            ctx->cap += (initial_r_max - start_r + 1);
        }
    }

    ctx->cands = (GlobalPromotionCandidate *)malloc(sizeof(GlobalPromotionCandidate) * ctx->cap);
    if (ctx->cands == NULL) {
        free(cover_buf);
        free_global_promotion_search(ctx);
        return -1;
    }

    if (global_heap_init(&ctx->heap, ctx->cap + 8) != 0) {
        free(cover_buf);
        free_global_promotion_search(ctx);
        return -1;
    }

    if (cfg->mode == CSU_MODE_KMV_GRID && KMV_GRID_PROMOTION_CACHE_CAP > 0) {
        ctx->kmv_grid_cache_cap = KMV_GRID_PROMOTION_CACHE_CAP;
        ctx->kmv_grid_cache = (KmvGridPromotionSketchCache *)calloc(
            (size_t)ctx->kmv_grid_cache_cap,
            sizeof(KmvGridPromotionSketchCache)
        );
        if (ctx->kmv_grid_cache == NULL) {
            free(cover_buf);
            free_global_promotion_search(ctx);
            return -1;
        }
    }

    if (cfg->mode == CSU_MODE_KMV_GRID && KMV_GRID_CENTER_CACHE_CAP > 0) {
        int i;

        ctx->kmv_grid_center_cache_cap = KMV_GRID_CENTER_CACHE_CAP;
        ctx->kmv_grid_center_cache = (KmvGridPromotionSketchCache *)calloc(
            (size_t)ctx->kmv_grid_center_cache_cap,
            sizeof(KmvGridPromotionSketchCache)
        );
        ctx->kmv_grid_center_cache_slot_by_center = (int *)malloc(
            sizeof(int) * (size_t)data->centers.num_centers
        );
        if (ctx->kmv_grid_center_cache == NULL ||
            ctx->kmv_grid_center_cache_slot_by_center == NULL) {
            free(cover_buf);
            free_global_promotion_search(ctx);
            return -1;
        }
        for (i = 0; i < data->centers.num_centers; i++) {
            ctx->kmv_grid_center_cache_slot_by_center[i] = -1;
        }
        update_kmv_grid_center_cache_bytes(ctx, timing);
    }

    ctx->num_cands = 0;
    ctx->initial_exact_evals = 0;

    if (0 && cfg->mode == CSU_MODE_KMV_GRID) {
        if (init_global_promotion_search_kmv_grid(
                data, cfg, theta, initial_r_max, c_value, ctx, cover_buf) != 0) {
            free(cover_buf);
            free_global_promotion_search(ctx);
            return -1;
        }
        free(cover_buf);
        return 0;
    }

    /* Step A: 精确 singleton 分数 */
    for (center = 0; center < data->centers.num_centers; center++) {
        double exact_score;
        int user_count;
        int cover_count;

        if (data->centers.meta[center].min_required_radius != 1) {
            continue;
        }

        exact_score = exact_score_for_candidate_current_active(
            data, sampling, cfg, base_active, theta,
            center, 1, ctx->user_buf, timing, &user_count
        );
        if (user_count < 0 || exact_score < 0.0) {
            free(cover_buf);
            free_global_promotion_search(ctx);
            return -1;
        }

        cover_count = get_occupied_grids_in_radius(
            &data->grids, &data->centers, center, 1,
            cover_buf, data->grids.num_grids
        );
        if (cover_count < 0) {
            free(cover_buf);
            free_global_promotion_search(ctx);
            return -1;
        }

        for (gid = 0; gid < cover_count; gid++) {
            ctx->grid_singleton_score[cover_buf[gid]] = exact_score;
        }

        ctx->initial_exact_evals += 1;
    }

    /* Step B: 建候选池并入全局 heap */
    for (center = 0; center < data->centers.num_centers; center++) {
        int start_r = data->centers.meta[center].min_required_radius;
        double ub_score = 0.0;

        if (start_r > initial_r_max) {
            continue;
        }

        if (start_r == 1) {
            {
                int cover_count = get_occupied_grids_in_radius(
                    &data->grids, &data->centers, center, 1,
                    cover_buf, data->grids.num_grids
                );
                double exact_score = 0.0;
                int cost = cost_of_radius(1, c_value);

                if (cover_count < 0) {
                    free(cover_buf);
                    free_global_promotion_search(ctx);
                    return -1;
                }

                for (gid = 0; gid < cover_count; gid++) {
                    exact_score += ctx->grid_singleton_score[cover_buf[gid]];
                }

                ctx->cands[ctx->num_cands] = (GlobalPromotionCandidate){
                    .center_id = center,
                    .radius = 1,
                    .static_ub_score = exact_score,
                    .static_ub_lambda = (cost > 0) ? (exact_score / (double)cost) : 0.0,
                    .cached_score = exact_score,
                    .cached_lambda = (cost > 0) ? (exact_score / (double)cost) : 0.0,
                    .current_key_lambda = (cost > 0) ? (exact_score / (double)cost) : 0.0,
                    .last_eval_version = 0,
                    .kmv_grid_cache_slot = -1
                };

                if (global_heap_push(&ctx->heap, (GlobalHeapNode){
                        .cand_id = ctx->num_cands,
                        .key_lambda = ctx->cands[ctx->num_cands].current_key_lambda
                    }) != 0) {
                    free(cover_buf);
                    free_global_promotion_search(ctx);
                    return -1;
                }

                ctx->num_cands++;
                ub_score = exact_score;
            }

            for (r = 2; r <= initial_r_max; r++) {
                int add_count = get_occupied_added_grids(
                    &data->grids, &data->centers, center, r,
                    cover_buf, data->grids.num_grids
                );
                int cost;

                if (add_count < 0) {
                    free(cover_buf);
                    free_global_promotion_search(ctx);
                    return -1;
                }

                for (gid = 0; gid < add_count; gid++) {
                    ub_score += ctx->grid_singleton_score[cover_buf[gid]];
                }

                cost = cost_of_radius(r, c_value);
                ctx->cands[ctx->num_cands] = (GlobalPromotionCandidate){
                    .center_id = center,
                    .radius = r,
                    .static_ub_score = ub_score,
                    .static_ub_lambda = (cost > 0) ? (ub_score / (double)cost) : 0.0,
                    .cached_score = 0.0,
                    .cached_lambda = 0.0,
                    .current_key_lambda = (cost > 0) ? (ub_score / (double)cost) : 0.0,
                    .last_eval_version = -1,
                    .kmv_grid_cache_slot = -1
                };

                if (global_heap_push(&ctx->heap, (GlobalHeapNode){
                        .cand_id = ctx->num_cands,
                        .key_lambda = ctx->cands[ctx->num_cands].current_key_lambda
                    }) != 0) {
                    free(cover_buf);
                    free_global_promotion_search(ctx);
                    return -1;
                }

                ctx->num_cands++;
            }
        } else {
            int cover_count = get_occupied_grids_in_radius(
                &data->grids, &data->centers, center, start_r,
                cover_buf, data->grids.num_grids
            );
            int cost;

            if (cover_count < 0) {
                free(cover_buf);
                free_global_promotion_search(ctx);
                return -1;
            }

            for (gid = 0; gid < cover_count; gid++) {
                ub_score += ctx->grid_singleton_score[cover_buf[gid]];
            }

            cost = cost_of_radius(start_r, c_value);
            ctx->cands[ctx->num_cands] = (GlobalPromotionCandidate){
                .center_id = center,
                .radius = start_r,
                .static_ub_score = ub_score,
                .static_ub_lambda = (cost > 0) ? (ub_score / (double)cost) : 0.0,
                .cached_score = 0.0,
                .cached_lambda = 0.0,
                .current_key_lambda = (cost > 0) ? (ub_score / (double)cost) : 0.0,
                .last_eval_version = -1,
                .kmv_grid_cache_slot = -1
            };

            if (global_heap_push(&ctx->heap, (GlobalHeapNode){
                    .cand_id = ctx->num_cands,
                    .key_lambda = ctx->cands[ctx->num_cands].current_key_lambda
                }) != 0) {
                free(cover_buf);
                free_global_promotion_search(ctx);
                return -1;
            }

            ctx->num_cands++;

            for (r = start_r + 1; r <= initial_r_max; r++) {
                int add_count = get_occupied_added_grids(
                    &data->grids, &data->centers, center, r,
                    cover_buf, data->grids.num_grids
                );
                int cost2;

                if (add_count < 0) {
                    free(cover_buf);
                    free_global_promotion_search(ctx);
                    return -1;
                }

                for (gid = 0; gid < add_count; gid++) {
                    ub_score += ctx->grid_singleton_score[cover_buf[gid]];
                }

                cost2 = cost_of_radius(r, c_value);
                ctx->cands[ctx->num_cands] = (GlobalPromotionCandidate){
                    .center_id = center,
                    .radius = r,
                    .static_ub_score = ub_score,
                    .static_ub_lambda = (cost2 > 0) ? (ub_score / (double)cost2) : 0.0,
                    .cached_score = 0.0,
                    .cached_lambda = 0.0,
                    .current_key_lambda = (cost2 > 0) ? (ub_score / (double)cost2) : 0.0,
                    .last_eval_version = -1,
                    .kmv_grid_cache_slot = -1
                };

                if (global_heap_push(&ctx->heap, (GlobalHeapNode){
                        .cand_id = ctx->num_cands,
                        .key_lambda = ctx->cands[ctx->num_cands].current_key_lambda
                    }) != 0) {
                    free(cover_buf);
                    free_global_promotion_search(ctx);
                    return -1;
                }

                ctx->num_cands++;
            }
        }
    }

    free(cover_buf);
    return 0;
}

void free_global_promotion_search(GlobalPromotionSearchContext *ctx) {
    if (ctx == NULL) return;

    free(ctx->cands);
    ctx->cands = NULL;
    ctx->num_cands = 0;
    ctx->cap = 0;

    free(ctx->selected_max_r);
    ctx->selected_max_r = NULL;

    free(ctx->grid_singleton_score);
    ctx->grid_singleton_score = NULL;

    free(ctx->user_buf);
    ctx->user_buf = NULL;

    free(ctx->grid_buf);
    ctx->grid_buf = NULL;

    if (ctx->kmv_grid_cache != NULL) {
        int i;
        for (i = 0; i < ctx->kmv_grid_cache_cap; i++) {
            kmv_grid_promo_cache_clear_entry(&ctx->kmv_grid_cache[i]);
        }
        free(ctx->kmv_grid_cache);
        ctx->kmv_grid_cache = NULL;
        ctx->kmv_grid_cache_cap = 0;
    }

    if (ctx->kmv_grid_center_cache != NULL) {
        int i;
        for (i = 0; i < ctx->kmv_grid_center_cache_cap; i++) {
            kmv_grid_promo_cache_clear_entry(&ctx->kmv_grid_center_cache[i]);
        }
        free(ctx->kmv_grid_center_cache);
        ctx->kmv_grid_center_cache = NULL;
        ctx->kmv_grid_center_cache_cap = 0;
    }

    free(ctx->kmv_grid_center_cache_slot_by_center);
    ctx->kmv_grid_center_cache_slot_by_center = NULL;

    free(ctx->events);
    ctx->events = NULL;
    ctx->num_events = 0;
    ctx->cap_events = 0;

    global_heap_free(&ctx->heap);

    ctx->active_version = 0;
    ctx->initial_exact_evals = 0;
}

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
) {
    GlobalHeapNode node;

    if (data == NULL || sampling == NULL || cfg == NULL ||
        active == NULL || ctx == NULL || best == NULL || stat == NULL) {
        return -1;
    }

    best->valid = 0;
    best->center_grid_id = -1;
    best->radius = -1;
    best->score = 0.0;
    best->lambda = 0.0;

    stat->total_candidates = 0;
    stat->exact_evals = (ctx->active_version == 0) ? ctx->initial_exact_evals : 0;
    {
        int i;
        for (i = 0; i < ctx->num_cands; i++) {
            if (candidate_is_currently_valid(&ctx->cands[i], ctx, current_r_max)) {
                stat->total_candidates++;
            }
        }
    }

    while (ctx->heap.size > 0) {
        GlobalPromotionCandidate *cand;
        double exact_score, exact_lambda;
        int cost, user_count;
        int used_kmv_grid_cache = 0;
        int used_kmv_grid_center_cache = 0;
        int kmv_grid_center_cache_slot = -1;
        KmvGridPromotionSketchCache capture = {0};
#if 0
        /* Per-round analysis disabled; keep original upper-bound capture text for future reuse. */
        double ub_score_before_exact;
#endif

        if (global_heap_pop(&ctx->heap, &node) != 0) {
            break;
        }

        cand = &ctx->cands[node.cand_id];

        /* 旧快照，丢弃 */
        if (fabs(node.key_lambda - cand->current_key_lambda) > 1e-12) {
            continue;
        }

        /* 当前轮不合法：预算/已选中心屏蔽 */
        if (!candidate_is_currently_valid(cand, ctx, current_r_max)) {
            continue;
        }

        /* 当前轮已精算过，直接选中 */
        if (cand->last_eval_version == ctx->active_version) {
            best->valid = 1;
            best->center_grid_id = cand->center_id;
            best->radius = cand->radius;
            best->score = cand->cached_score;
            best->lambda = cand->cached_lambda;
            return 0;
        }

        /* stale：当前轮精算一次，再回堆 */
        cost = cost_of_radius(cand->radius, c_value);
#if 0
        /* Per-round analysis disabled; keep original upper-bound capture text for future reuse. */
        ub_score_before_exact = cand->current_key_lambda * (double)cost;
#endif

        if (cfg->mode == CSU_MODE_KMV_GRID && cfg->kmv_grid != NULL) {
            int center_slot = kmv_grid_center_cache_find_slot(ctx, cand->center_id);
            int slot = cand->kmv_grid_cache_slot;

            if (center_slot >= 0 &&
                center_slot < ctx->kmv_grid_center_cache_cap &&
                ctx->kmv_grid_center_cache != NULL &&
                ctx->kmv_grid_center_cache[center_slot].valid &&
                ctx->kmv_grid_center_cache[center_slot].owner_center_id == cand->center_id &&
                ctx->kmv_grid_center_cache[center_slot].owner_radius <= cand->radius) {
                KmvGridPromotionSketchCache *center_cache = &ctx->kmv_grid_center_cache[center_slot];

                if (center_cache->owner_radius < cand->radius) {
                    if (timing != NULL) {
                        timing->kmv_grid_center_cache_extend_calls += 1;
                        timing->kmv_grid_center_cache_extend_radius_hist[
                            kmv_radius_hist_index(cand->radius)
                        ] += 1;
                    }
                    if (extend_kmv_grid_candidate_cache_for_center(
                            data,
                            cfg->kmv_grid,
                            cand->center_id,
                            cand->radius,
                            ctx->grid_buf,
                            center_cache
                        ) != 0) {
                        kmv_grid_promo_cache_clear_entry(center_cache);
                        center_cache->owner_center_id = -1;
                        center_cache->owner_radius = 0;
                        ctx->kmv_grid_center_cache_slot_by_center[cand->center_id] = -1;
                        center_slot = -1;
                    }
                }

                if (center_slot >= 0 &&
                    ctx->kmv_grid_center_cache[center_slot].valid &&
                    ctx->kmv_grid_center_cache[center_slot].owner_center_id == cand->center_id &&
                    ctx->kmv_grid_center_cache[center_slot].owner_radius == cand->radius) {
                    exact_score = compute_score_only_kmv_grid_cached(
                        data,
                        cfg->kmv_grid,
                        (ActiveState *)active,
                        &ctx->kmv_grid_center_cache[center_slot],
                        theta,
                        timing
                    );
                    user_count = 1;
                    used_kmv_grid_center_cache = 1;
                    kmv_grid_center_cache_slot = center_slot;
                    if (timing != NULL) {
                        timing->kmv_grid_cache_hits += 1;
                        timing->kmv_grid_center_cache_hit_radius_hist[
                            kmv_radius_hist_index(cand->radius)
                        ] += 1;
                    }
                } else if (slot >= 0 &&
                    slot < ctx->kmv_grid_cache_cap &&
                    ctx->kmv_grid_cache != NULL &&
                    ctx->kmv_grid_cache[slot].valid &&
                    ctx->kmv_grid_cache[slot].cand_id == node.cand_id) {
                    exact_score = compute_score_only_kmv_grid_cached(
                        data,
                        cfg->kmv_grid,
                        (ActiveState *)active,
                        &ctx->kmv_grid_cache[slot],
                        theta,
                        timing
                    );
                    user_count = 1;
                    used_kmv_grid_cache = 1;
                } else {
                    if (center_slot >= 0 &&
                        ctx->kmv_grid_center_cache != NULL &&
                        ctx->kmv_grid_center_cache[center_slot].valid &&
                        ctx->kmv_grid_center_cache[center_slot].owner_center_id == cand->center_id &&
                        ctx->kmv_grid_center_cache[center_slot].owner_radius > cand->radius &&
                        timing != NULL) {
                        timing->kmv_grid_center_cache_smaller_radius_fallbacks += 1;
                        timing->kmv_grid_center_cache_fallback_radius_hist[
                            kmv_radius_hist_index(cand->radius)
                        ] += 1;
                    }
                    exact_score = exact_score_for_candidate_current_active(
                        data, sampling, cfg, active, theta,
                        cand->center_id, cand->radius,
                        ctx->user_buf, timing,
                        &user_count
                    );
                }
            } else if (slot >= 0 &&
                slot < ctx->kmv_grid_cache_cap &&
                ctx->kmv_grid_cache != NULL &&
                ctx->kmv_grid_cache[slot].valid &&
                ctx->kmv_grid_cache[slot].cand_id == node.cand_id) {
                exact_score = compute_score_only_kmv_grid_cached(
                    data,
                    cfg->kmv_grid,
                    (ActiveState *)active,
                    &ctx->kmv_grid_cache[slot],
                    theta,
                    timing
                );
                user_count = 1;
                used_kmv_grid_cache = 1;
                if (timing != NULL) {
                    timing->kmv_grid_cache_hits += 1;
                }
            } else {
                exact_score = exact_score_for_candidate_current_active(
                    data, sampling, cfg, active, theta,
                    cand->center_id, cand->radius,
                    ctx->user_buf, timing,
                    &user_count
                );
            }
        } else {
            exact_score = exact_score_for_candidate_current_active(
                data, sampling, cfg, active, theta,
                cand->center_id, cand->radius,
                ctx->user_buf, timing,
                &user_count
            );
        }
        if (user_count < 0 || exact_score < 0.0) {
            kmv_grid_promo_cache_clear_entry(&capture);
            return -1;
        }

        exact_lambda = (cost > 0) ? (exact_score / (double)cost) : 0.0;

        cand->cached_score = exact_score;
        cand->cached_lambda = exact_lambda;
        cand->current_key_lambda = exact_lambda;
        cand->last_eval_version = ctx->active_version;
        if (used_kmv_grid_center_cache &&
            kmv_grid_center_cache_slot >= 0 &&
            kmv_grid_center_cache_slot < ctx->kmv_grid_center_cache_cap &&
            ctx->kmv_grid_center_cache != NULL &&
            ctx->kmv_grid_center_cache[kmv_grid_center_cache_slot].valid) {
            ctx->kmv_grid_center_cache[kmv_grid_center_cache_slot].priority_lambda = exact_lambda;
        }

        if (cfg->mode == CSU_MODE_KMV_GRID &&
            !used_kmv_grid_center_cache &&
            !used_kmv_grid_cache &&
            user_count > 0 &&
            kmv_grid_center_cache_should_capture_lambda(ctx, cand->radius, exact_lambda) &&
            (kmv_grid_center_cache_find_slot(ctx, cand->center_id) < 0 ||
             ctx->kmv_grid_center_cache[kmv_grid_center_cache_find_slot(ctx, cand->center_id)].owner_radius <= cand->radius)) {
            if (build_kmv_grid_candidate_cache_for_promotion(
                    cfg->kmv_grid,
                    ctx->user_buf,
                    user_count,
                    &capture
                ) != 0) {
                kmv_grid_promo_cache_clear_entry(&capture);
            } else if (capture.valid) {
                capture.owner_center_id = cand->center_id;
                capture.owner_radius = cand->radius;
                if (kmv_grid_center_cache_admit(
                        ctx,
                        cand->center_id,
                        cand->radius,
                        exact_lambda,
                        &capture,
                        timing
                    ) != 0) {
                    kmv_grid_promo_cache_clear_entry(&capture);
                }
            }
        } else {
            kmv_grid_promo_cache_clear_entry(&capture);
        }

        stat->exact_evals++;

#if 0
        /* Per-round analysis disabled; keep original event collection text for future reuse. */
        if (cand->radius >= 2) {
            if (append_exact_eval_event(ctx, (ExactEvalEvent){
                    .round_idx = ctx->active_version,
                    .center_id = cand->center_id,
                    .radius = cand->radius,
                    .current_ub_score = ub_score_before_exact,
                    .exact_score = exact_score
                }) != 0) {
                return -1;
            }
        }
#endif

        if (global_heap_push(&ctx->heap, (GlobalHeapNode){
                .cand_id = node.cand_id,
                .key_lambda = cand->current_key_lambda
            }) != 0) {
            return -1;
        }
    }

    return -1;
}

void commit_selected_promotion_to_global_search(
    GlobalPromotionSearchContext *ctx,
    int center_id,
    int radius
) {
    if (ctx == NULL) return;
    if (center_id < 0) return;

    if (radius > ctx->selected_max_r[center_id]) {
        ctx->selected_max_r[center_id] = radius;
    }

    ctx->active_version += 1;
}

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
) {
    int *user_buf = NULL;
    int user_count;
    double score;
    clock_t t_total0, t0, t1;

    if (data == NULL || sampling == NULL || active == NULL) {
        return -1;
    }

    user_buf = (int *)malloc(sizeof(int) * data->grids.num_members);
    if (user_buf == NULL) {
        return -1;
    }

    t_total0 = clock();
    t0 = clock();
    user_count = collect_items_from_promotion_by_mode(
        data,
        cfg,
        center_id,
        r,
        user_buf,
        data->grids.num_members
    );
    t1 = clock();
    if (timing != NULL) {
        timing->apply_collect_users_sec += (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
    }

    if (user_count < 0) {
        free(user_buf);
        return -1;
    }

    t0 = clock();
    score = compute_score_or_update(
        data,
        sampling,
        cfg,
        active,
        user_buf,
        user_count,
        theta,
        CSU_CASE_SCORE_AND_UPDATE,
        timing
    );
    t1 = clock();
    if (timing != NULL) {
        timing->apply_score_and_update_sec += (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
    }

    if (score_out != NULL) {
        *score_out = score;
    }

    if (timing != NULL) {
        timing->apply_update_sec += (double)(clock() - t_total0) / (double)CLOCKS_PER_SEC;
    }

    free(user_buf);
    return 0;
}
