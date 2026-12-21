# Benchmark Cases and Reference Outputs

This directory contains benchmark configurations, input assets, precomputed
GPU reference outputs, and scripts for `gpu-CGFD2D-elastic`.

## Cases

### Elastic isotropic cases (`b01`-`b09`)

| Case | Grid | Boundary | Source | Medium |
|---|---|---|---|---|
| b01 | Cartesian | CFSPML | analytic (`ricker_deriv`) | `code` |
| b02 | Cartesian | ABLEXP | analytic (`ricker_deriv`) | `code` |
| b03 | imported topography | CFSPML | analytic (`ricker_deriv`) | `code` |
| b04 | imported topography | ABLEXP | analytic (`ricker_deriv`) | `code` |
| b05 | Cartesian | CFSPML | discrete | `code` |
| b06 | Cartesian | CFSPML | analytic (`ricker_deriv`) | NetCDF import |
| b07 | Cartesian | CFSPML | analytic (`ricker_deriv`) | `.md2lay` |
| b08 | Cartesian | CFSPML | analytic (`ricker_deriv`) | `.md2grd` |
| b09 | imported topography | ABLEXP | discrete | `.md2lay` |

Configurations are in `benchmark/cases/b01_*` through `b09_*`; shared inputs
are in `benchmark/assets/`; the imported topographic grid is under
`example/grid_import/`.

GPU configurations use the solver's 1-based `grid_index_start` convention for
receiver lines and snapshots. For b06 (`medium.input_way = "import"`), the
configuration additionally sets `grid_generation_method.import` to the media
import directory so the import path is available while Cartesian grid
generation is selected.

### Media cases (`p2_*`, 93 cases): acoustic_iso, elastic_vti, elastic_aniso

93 small-grid cases (61x41 grid, `dt=0.002` s, 100 steps, free top surface,
Cartesian grid) are stored in `benchmark/cases/p2_*/config.json`, with
metadata in `benchmark/cases_phase2_manifest.json` and assets in
`benchmark/assets/phase2/`.

- **22 `acoustic_iso` cases**: code (4 boundary x analytic/discrete moment
  combinations + 2 force-source cases), NetCDF import, layer/grid
  `acoustic_isotropic` with `loc`/`har`/`ari`, CFSPML/ABLEXP.
- **28 `elastic_vti` cases**: code, import, layer/grid formats
  `elastic_vti_prem`, `elastic_vti_thomsen`, `elastic_vti_cij` with
  `loc`/`har`/`ari`, CFSPML/ABLEXP, analytic/discrete/force sources.
- **43 `elastic_aniso` cases**: code, import, direct layer/grid formats
  `elastic_aniso_cij`, `elastic_tti_thomsen`, `elastic_tti_bond` with
  `loc`/`har`/`ari`; isotropic and VTI layer/grid inputs with supported
  `loc`/`har`/`ari`/`tti` combinations; CFSPML/ABLEXP, analytic/discrete/
  force sources.

The per-category counts are printed in `benchmark/COMPARISON.md`.

## Reference outputs

Precomputed GPU reference outputs are stored under:

- `benchmark/gpu_baseline/b01..b09`
- `benchmark/gpu_baseline/p2_*`

They can be regenerated serially with:

```bash
python3 benchmark/run_gpu_baselines.py
python3 benchmark/run_phase2_gpu_baselines.py
```

The media-case configs can be regenerated with
`python3 benchmark/generate_phase2_cases.py`.

## Running and comparing

Run a single case:

```bash
mkdir -p benchmark/gpu_baseline/<case>
./main benchmark/cases/<case>/config.json 0
```

Compare an output set against a reference output root:

```bash
python3 tests/compare_baselines.py --all \
    --ref-root /path/to/reference_output \
    --new-root benchmark/gpu_baseline \
    --report benchmark/COMPARISON.md
```

The tool reports per-component `max_abs / max|ref|` and relative L2
`||err||_2 / ||ref||_2` with target `<= 5e-5` and upper limit `<= 1e-4`;
thresholds are never relaxed. `benchmark/COMPARISON.md` contains the current
direct comparison results.

The GPU solver samples outputs before each RK update (pre-RK sampling),
with a pointer swap of `w_pre`/`w_end` after each step. For time-series
comparison against post-step reference outputs, sample index alignment is
needed: candidate sample `k` corresponds to reference sample `k+2` for SAC
traces, and snapshot times are shifted by one `dt`. A diagnostic for SAC
traces with that two-sample alignment can be printed with:

```bash
python3 tests/compare_time_aligned.py
```

## Supported/unsupported combinations

The following combinations are not included in the benchmark cases because
they are unsupported in the GPU solver:

- `elastic_viscoelastic_iso` (`Graves Qs`, `GMB`): attenuation kernels are
  absent.
- Snapshot `save_strain` for non-elastic-isotropic media: strain is
  implemented only for `elastic_iso`; acoustic `Eii` and VTI/aniso snapshot
  strain are not implemented.
- Direct anisotropic layer/grid inputs with `equivalent_medium_method="tti"`:
  no-op/unimplemented.
- `elastic_vti` with `equivalent_medium_method="tti"`: rejected.
- `elastic_aniso` with VTI grid input and `equivalent_medium_method="tti"`:
  unsupported dispatch combination.
- Binary media input (`medium.input_way = "binfile"`): outside the benchmark
  scope.
