# How To Replay The K-Way Variant

This experiment bundle is intentionally lightweight.  
Only three source files differ from the stable sequential-merge mainline.

## Files to replace

Copy these files from `variant/` into the repo root:

- `variant/include/kmv_grid.h` -> `include/kmv_grid.h`
- `variant/src/kmv_grid.c` -> `src/kmv_grid.c`
- `variant/src/score_update.c` -> `src/score_update.c`

## One-command replacement on Windows PowerShell

From the repository root:

```powershell
powershell -ExecutionPolicy Bypass -File .\experiments\kmv_grid_kway_md\apply_variant.ps1
```

## Then rebuild and run

```powershell
make clean
make
.\main.exe > latest_run_output.txt
```

## Important note

This replaces the current stable sequential-merge implementation with the md-style experiment version.

If you only want to inspect the experiment, read:

- `README.md`
- `results/latest_run_output_baseline.txt`
- `results/latest_run_output_kway1.txt`
- `results/latest_run_output_kway2.txt`
