#ifndef SAMPLING_H
#define SAMPLING_H

#include "types.h"

int run_sampling(const Graph *graph, int W, SamplingResult *result, TimingStats *timing);
void free_sampling_result(SamplingResult *result);
void print_sampling_summary(const SamplingResult *result, int max_worlds_to_print);

#endif