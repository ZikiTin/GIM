# KMV Grid md-Style K-Way Merge Experiment

This folder preserves a reproducible copy of the md-inspired `k-way merge` experiment for `KMV Grid`, without changing the current mainline sequential-merge implementation.

## What is in this folder

- `variant/include/kmv_grid.h`
- `variant/src/kmv_grid.c`
- `variant/src/score_update.c`

These three files are the experiment version that implemented the original md idea as closely as possible on the current `KMV Grid` code path.

- `results/latest_run_output_baseline.txt`
  - baseline sequential-merge output copied from the current mainline
- `results/latest_run_output_kway1.txt`
- `results/latest_run_output_kway2.txt`
  - two runs of the md-style k-way merge experiment

## Query-time accounting used here

Following the current project rule, `querying_sec` excludes anything that does **not** depend on the current `budget` and `c`.

So the comparison here uses:

- `querying_sec`
- `query_search_sec`
- `exact_query_kernel_sec`
- `candidate_phase_sec`

and does **not** treat `indexing_sec` or `pre_query_singleton_sec` as query time.

## What was changed relative to the original md

The original md targeted the old node-level `compute_score_or_update_kmv(...)` path.  
This experiment adapted the same idea to the active `KMV Grid` path:

- target function:
  - `compute_score_or_update_kmv_grid_impl(...)`
- row unit:
  - `(world, grid)` instead of `(world, seed)`

### 1. Row-local prerequisites

The experiment assumes each `(world, grid)` row already has:

- records sorted by `group_id`
- direct `group_sample_offset[p]`

These row-local prerequisites were already present in the project before this experiment package was created.

### 2. Extra scratch state for merge-join + k-way merge

The experiment version adds query scratch arrays to `KmvGridIndex`:

- `merge_join_cur`
- `merge_join_end`
- `kway_arrays`
- `kway_lengths`
- `kway_heap_nodes`
- `kway_heap_src`
- `kway_heap_pos`

These are used to:

1. maintain one cursor per active row
2. collect all sketches for the current minimum `group_id`
3. run one `k-way merge` for that group

### 3. Candidate-phase rewrite

In the mainline sequential version, candidate construction is:

- iterate rows in the query grid set
- iterate records within each row
- when group `g` is seen again, merge into the current accumulator for `g`

That is a row-streaming, left-deep accumulation pattern.

In the experiment version, candidate construction becomes:

1. create one cursor for every active `(world, grid)` row
2. repeatedly find the minimum current `group_id` across all cursors
3. collect every row currently pointing to that `group_id`
4. if only one sketch contributes, copy directly
5. otherwise run a `k-way merge` over all contributing sketches
6. advance every cursor that contributed to that group

### 4. New helper in `score_update.c`

The experiment adds:

- `kmv_kway_heap_swap(...)`
- `kmv_kway_heap_sift_up(...)`
- `kmv_kway_heap_sift_down(...)`
- `kmv_kway_merge_sorted(...)`

This is the per-group heap-based merge used by the md version.

## Measured result

### Current baseline (sequential merge)

From `results/latest_run_output_baseline.txt`:

- `querying_sec = 6.713s`
- `query_search_sec = 4.395s`
- `exact_query_kernel_sec = 3.312s`
- `score_only_sec = 3.293s`
- `candidate_phase_sec = 1.746s`
- `active_phase_sec = 1.546s`

### md-style k-way merge experiment

From `results/latest_run_output_kway1.txt`:

- `querying_sec = 7.561s`
- `query_search_sec = 5.413s`
- `exact_query_kernel_sec = 4.474s`
- `score_only_sec = 4.458s`
- `candidate_phase_sec = 3.035s`
- `active_phase_sec = 1.421s`

From `results/latest_run_output_kway2.txt`:

- `querying_sec = 7.539s`
- `query_search_sec = 5.409s`
- `exact_query_kernel_sec = 4.461s`
- `score_only_sec = 4.446s`
- `candidate_phase_sec = 3.105s`
- `active_phase_sec = 1.339s`

### Conclusion

The md-style k-way merge version was consistently **slower** than the sequential baseline.

The slowdown was dominated by the candidate phase:

- baseline `candidate_phase_sec = 1.746s`
- k-way `candidate_phase_sec = 3.035s / 3.105s`

So the experiment did not just fail narrowly; it lost specifically where it was meant to help.

## Why the md version lost on this codebase

The key reason is that the experiment reduced left-deep merge work, but introduced a larger amount of query-time coordination work.

### A. Minimum-group selection across many row cursors

For each active row, the experiment keeps a cursor pointing to the current group record.

At each step it must determine:

- which `group_id` is smallest among all active cursors

This requires repeated small comparisons across many active rows, in the hottest loop of candidate construction.

### B. Same-group collector assembly

Once the minimum `group_id` is found, the experiment must gather all rows currently positioned on that same group:

- record the contributing sketch pointer
- record its length
- advance those row cursors
- compact exhausted rows out of the active cursor set

This is metadata-heavy work that does not directly produce output nodes; it only organizes the next merge.

### C. K-way heap maintenance

After collection, the experiment runs a heap-based `k-way merge`.

Even though the asymptotic form is attractive, the current workload has:

- small `k` (`kmv_k = 32`)
- many short sketches
- many groups with modest contributor count

So the heap setup and repeated sift operations become a large fixed cost.

### D. The sequential baseline already has effective fast paths

The current sequential mainline candidate path already benefits from:

- direct first-touch copy
- `q == 1`
- `q == 2`
- `concat_if_disjoint`
- full-`k` early skip

Those fast paths are very cheap and help the baseline more than the md note assumes.

## Code-level interpretation

The original md correctly identifies a real structural issue:

- sequential left-deep merging can be bad in principle

But on the current `KMV Grid` implementation:

- row-local layout is good enough for fast streaming
- `k` is small
- the sequential path has strong special cases

So the extra machinery needed for:

- row cursor maintenance
- minimum-group selection
- collector assembly
- heap-based `k-way merge`

costs more than the repeated left-deep merges it removes.

## Practical takeaway

For this repository and this dataset, the md-style `group-wise k-way merge` should be preserved as an experiment artifact, but not used as the default query path.

The more promising direction remains:

- reducing `post_exact_admin_sec`
- especially avoiding exact-then-rebuild work for candidate cache administration

## How to use this folder

This folder is intentionally non-invasive.

The current mainline stays on the stable sequential merge path.

If someone wants to re-run the md experiment, they can replace the mainline files with the three files under `variant/`:

- `variant/include/kmv_grid.h`
- `variant/src/kmv_grid.c`
- `variant/src/score_update.c`

then rebuild and run the program.

For a short replay guide and a one-command PowerShell copy script, see:

- `HOW_TO_REPLAY.md`
- `apply_variant.ps1`
