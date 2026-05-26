#ifndef LOADER_H
#define LOADER_H

#include "types.h"

int load_graph_edges(const char *filename, Graph *graph);

int load_group_meta(const char *filename, GroupSet *groups);
int load_group_members(const char *filename, GroupSet *groups, int num_nodes);

int load_grid_meta(const char *filename, GridSet *grids);
int load_grid_members(const char *filename, GridSet *grids);

int load_dataset(
    const char *graph_file,
    const char *group_meta_file,
    const char *group_members_file,
    const char *grid_meta_file,
    const char *grid_members_file,
    Dataset *data
);

int build_candidate_centers(
    const GridSet *grids,
    int theoretical_r_max,
    CenterSet *centers,
    TimingStats *timing
);

void free_candidate_centers(CenterSet *centers);
void free_dataset(Dataset *data);

void print_dataset_summary(const Dataset *data);
void print_centerset_summary(const CenterSet *centers);

#endif