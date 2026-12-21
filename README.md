# gpu-CGFD2D-elastic

CUDA-accelerated 2D curvilinear-grid finite-difference wave-propagation
solver with Python setup/analysis tools.

- CUDA solver sources: `src/` (unchanged in the Task 2 migration and Task 3
  phase-2 reference generation; no edits to `.cu/.cuh/.c/.cpp`).
- Python port of all 49 original MATLAB scripts: `python/` (see
  `python/README.md` for the MATLAB-to-Python mapping and tests).
- GPU baselines (`benchmark/gpu_baseline/`):
  - Phase 1 `b01`-`b09` (`elastic_iso`, task-2 baseline);
  - Phase 2 `p2_*` (93 reference cases for `acoustic_iso`, `elastic_vti`,
    `elastic_aniso`, generated serially with the unchanged original CUDA
    solver).
- Configs and inputs: `benchmark/cases/` and `benchmark/assets/` (including
  `benchmark/assets/phase2/`).
- Reports/tools: see `benchmark/README.md`; task-2 CPU-vs-GPU comparison is
  in `benchmark/COMPARISON.md` and `benchmark/ALIGNED_DIAGNOSTIC.md`. The
  refactored GPU solver's phase-1 + phase-2 accuracy report is in
  `/data/lihl/code/cgfd2d-cuda/benchmark/COMPARISON.md`.

## Build

```bash
make SMCODE=sm_86 CUDAHOME=/usr/local/cuda-11.8 \
     NETCDF=/data/apps/NetCDF/disable-netcdf-4.8.1 GNUHOME=/usr GNU=/usr
```

## Run benchmark cases

Run one case:

```bash
mkdir -p benchmark/gpu_baseline/<case>
./main benchmark/cases/<case>/config.json 0
```

Run all phase-1 baselines serially:

```bash
python3 benchmark/run_gpu_baselines.py
```

Run all 93 phase-2 media reference cases serially:

```bash
python3 benchmark/run_phase2_gpu_baselines.py
```

Regenerate phase-2 configs in both repositories:

```bash
python3 benchmark/generate_phase2_cases.py
```

## Phase-2 media reference verification

93 new reference cases were run serially with the original CUDA binary
(`main`) and stored under `benchmark/gpu_baseline/p2_*`:

- `acoustic_iso`: 22 cases
- `elastic_vti`: 28 cases
- `elastic_aniso`: 43 cases

Coverage includes code, NetCDF import, layer/grid media formats, `loc`/`har`/
`ari`/supported TTI equivalent methods, CFSPML/ABLEXP boundaries, and
analytic/discrete/force sources. Full coverage metadata is in
`benchmark/cases_phase2_manifest.json` and `benchmark/README.md`.

The refactored solver in `/data/lihl/code/cgfd2d-cuda` passed all 93 cases
(plus the 9 phase-1 cases) under FP32 unified criteria (target 5e-5, limit
1e-4); per-medium worst errors:

| Medium | Cases | Worst max_abs/max|ref| | Worst rel_L2 | Failed |
|---|---|---|---|---|
| acoustic_iso | 22 | 4.124528e-06 | 1.650663e-06 | 0 |
| elastic_vti | 28 | 6.740574e-06 | 3.859172e-06 | 0 |
| elastic_aniso | 43 | 6.277926e-06 | 3.596506e-06 | 0 |

Features not supported by original CUDA (not added): viscoelastic media
(Graves/GMB kernels absent), non-elastic-isotropic snapshot strain
(acoustic `Eii` stub; VTI/aniso not implemented), direct anisotropic media
with `tti` method (TODO no-op), `elastic_vti` with `tti`, anisotropic grid
VTI+`tti` (mis-dispatch segfaults in original binary), and binary media input
`binfile` (outside benchmark scope). See `benchmark/README.md` for details.

## Python tests

```bash
cd python
MPLBACKEND=Agg python3 -m unittest discover -s tests -v
```
