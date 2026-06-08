$ErrorActionPreference = "Stop"

$repoRoot = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)

Copy-Item "$PSScriptRoot\variant\include\kmv_grid.h" "$repoRoot\include\kmv_grid.h" -Force
Copy-Item "$PSScriptRoot\variant\src\kmv_grid.c" "$repoRoot\src\kmv_grid.c" -Force
Copy-Item "$PSScriptRoot\variant\src\score_update.c" "$repoRoot\src\score_update.c" -Force

Write-Host "Applied KMV Grid md-style k-way variant files to repo root."
