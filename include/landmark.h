#ifndef LANDMARK_H
#define LANDMARK_H

#include "types.h"

int build_landmark_index(
    const Dataset *data,
    const SamplingResult *sampling,
    const LandmarkConfig *config,
    LandmarkIndex *index,
    TimingStats *timing
);

void free_landmark_index(LandmarkIndex *index);

void print_landmark_summary(
    const LandmarkIndex *index,
    int max_landmarks_to_print
);

#endif