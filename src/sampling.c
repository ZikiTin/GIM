#include "sampling.h"
#include <time.h>

static double elapsed_sec(clock_t t0, clock_t t1) {
    return (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
}

int run_sampling(const Graph *graph, int W, SamplingResult *result, TimingStats *timing) {
    int w, e;
    clock_t t_alloc0, t_alloc1;
    clock_t t_loop0, t_loop1;

    if (graph == NULL || result == NULL || W <= 0) {
        return -1;
    }

    result->W = W;
    result->num_edges = graph->num_edges;
    result->live_mask = (unsigned char **)malloc(sizeof(unsigned char *) * W);
    if (result->live_mask == NULL) {
        return -1;
    }

    for (w = 0; w < W; w++) {
        result->live_mask[w] = NULL;
    }

    t_alloc0 = clock();
    for (w = 0; w < W; w++) {
        result->live_mask[w] = (unsigned char *)malloc(sizeof(unsigned char) * graph->num_edges);
        if (result->live_mask[w] == NULL) {
            free_sampling_result(result);
            return -1;
        }
    }
    t_alloc1 = clock();

    if (timing != NULL) {
        timing->sampling_alloc_sec += elapsed_sec(t_alloc0, t_alloc1);
    }

    t_loop0 = clock();
    for (w = 0; w < W; w++) {
        for (e = 0; e < graph->num_edges; e++) {
            double r = rand() / ((double)RAND_MAX + 1.0);
            result->live_mask[w][e] = (r < graph->edges[e].prob) ? 1 : 0;
        }
    }
    t_loop1 = clock();

    if (timing != NULL) {
        timing->sampling_edge_loop_sec += elapsed_sec(t_loop0, t_loop1);
    }

    return 0;
}

void free_sampling_result(SamplingResult *result) {
    int w;

    if (result == NULL) return;

    if (result->live_mask != NULL) {
        for (w = 0; w < result->W; w++) {
            free(result->live_mask[w]);
        }
        free(result->live_mask);
    }

    result->live_mask = NULL;
    result->W = 0;
    result->num_edges = 0;
}

void print_sampling_summary(const SamplingResult *result, int max_worlds_to_print) {
    int w, e;
    int limit;

    if (result == NULL) return;

    printf("=== Sampling Summary ===\n");
    printf("W: %d\n", result->W);
    printf("num_edges: %d\n", result->num_edges);

    limit = result->W;
    if (max_worlds_to_print < limit) {
        limit = max_worlds_to_print;
    }

    for (w = 0; w < limit; w++) {
        int live_count = 0;
        for (e = 0; e < result->num_edges; e++) {
            if (result->live_mask[w][e]) {
                live_count++;
            }
        }

        printf("  world %d live_edges: %d\n", w, live_count);
        if (result->num_edges > 0) {
            printf("    live_mask[%d][0] = %d\n", w, result->live_mask[w][0]);
        }
        if (result->num_edges > 1) {
            printf("    live_mask[%d][1] = %d\n", w, result->live_mask[w][1]);
        }
        if (result->num_edges > 2) {
            printf("    live_mask[%d][2] = %d\n", w, result->live_mask[w][2]);
        }
    }
}