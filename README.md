# gpu-CGFD2D-elastic

`gpu-CGFD2D-elastic` is a CUDA-accelerated solver for 2D elastic/acoustic
wave propagation on Cartesian or curvilinear finite-difference grids. The
repository contains the C/CUDA solver core (`src/`), Python tools for
preprocessing, SAC handling, and post-processing (`python/`), benchmark
configurations, precomputed reference outputs, and validation utilities.

## Features

- First-order velocity-stress formulation using a DRP/MacCormack 4-stage RK
  scheme on curvilinear grids, executed on CUDA devices.
- Cartesian and imported curvilinear grids; metric calculation or import.
- Boundaries: CFSPML, ABLEXP, and free surface (`free: "timg"` on the top
  boundary).
- Media types: `acoustic_iso`, `elastic_iso`, `elastic_vti`,
  `elastic_aniso` (including TTI Bond rotation).
- Media input methods: code-generated, NetCDF import, layer (`.md2lay`),
  and grid (`.md2grd`) files.
- Equivalent-medium methods for layer/grid media: `loc`, `har`, `ari`, and
  `tti` where supported.
- Sources: analytic wavelets (Ricker, Ricker derivative, Gaussian, Gaussian
  derivative) and discrete source time functions, with force and moment
  mechanisms.
- Python tools: grid/media/source/station preprocessing, SAC utilities,
  NetCDF gather/plot helpers, and unit tests.
- Outputs: NetCDF coordinates/metric/media/snapshots and SAC station/line
  seismograms.

## Build

Build the CUDA solver with `make` (CUDA toolkit and NetCDF paths can be
overridden for your environment):

```bash
make SMCODE=sm_86 CUDAHOME=/usr/local/cuda-11.8 \
     NETCDF=/data/apps/NetCDF/disable-netcdf-4.8.1 GNUHOME=/usr GNU=/usr
```

This produces the GPU solver binary `./main`.

Python requirements for the tools: Python >= 3.10 with `numpy`, `netCDF4`,
`matplotlib`, `scipy` (saving `.mat` files), and `Pillow` (snapshot GIFs).

## Quick start

Run a benchmark configuration with the GPU solver:

```bash
mkdir -p benchmark/gpu_baseline/<case>
./main benchmark/cases/<case>/config.json 0
```

For example, to run b01:

```bash
mkdir -p benchmark/gpu_baseline/b01_cart_cfspml_analytic_code
./main benchmark/cases/b01_cart_cfspml_analytic_code/config.json 0
```

The output directory and exported files are specified by the JSON
configuration (`output_dir`, `grid_export_dir`, `media_export_dir`).

Run Python utility tests:

```bash
cd python
MPLBACKEND=Agg python3 -m unittest discover -s tests -v
```

## Configuration overview

The solver reads JSON configurations. Keys beginning with `#` are ignored as
comments. Main configuration blocks include:

- **Time**: `size_of_time_step`, `number_of_time_steps`,
  `time_window_length`, `time_start`, `check_stability`.
- **Grid/metric**: `grid_generation_method` (`cartesian` with `origin` and
  `inteval`, or `import`), `metric_calculation_method`, export flags and
  directories.
- **Boundaries**: `boundary_x_left`, `boundary_x_right`,
  `boundary_z_bottom`, `boundary_z_top` with `cfspml`, `ablexp`, or `free`.
- **Medium**: `medium.type`, `medium.input_way`, media file/import paths,
  and `equivalent_medium_method`.
- **Source/station/output**: `in_source_file`, `in_station_file`,
  `output_dir`, `receiver_line`, and `snapshot` definitions.

`receiver_line` and `snapshot` `grid_index_start` values use the GPU solver's
1-based grid-index convention; `cgfd2d`-based Python configurations convert
them to 0-based indices internally.

## Input and output formats

### Inputs

- **Source `.src`**: event name, number of sources, source-time-function
  mode (`0` analytic or `1` discrete), component/mechanism type, coordinate/
  depth flags, source positions, wavelet/coeffs or discrete samples, and
  force/moment values.
- **Station list**: number of stations followed by
  `name is_coord is_depth x z` entries.
- **Layer media `.md2lay`**: media type name, interface count, and
  per-interface point data (`x elevation prop prop_grad prop_pow ...`).
- **Grid media `.md2grd`**: media type name, layer count, vertical counts,
  `NX MINX DX`, and per-surface grid rows with `elevation` and properties.
- **NetCDF/coordinates**: `coord_px0_pz0.nc`, `metric_px0_pz0.nc`, and
  `media_px0_pz0.nc` for import modes; an imported topographic grid example
  is under `example/grid_import/`.

### Outputs

- NetCDF coordinate/metric/media files (`coord_px0_pz0.nc`,
  `metric_px0_pz0.nc`, `media_px0_pz0.nc`) when export flags are enabled.
- `<snapshot.name>.nc` with dimensions `(time, k, i)`, variable `time`, and
  requested velocity/stress/strain variables.
- SAC station and line files `<evt>.<station>.<component>.sac` and
  `<evt>.<line>.no<record>.<component>.sac`.

## Python tools

Python preprocessing, post-processing, SAC, and plotting utilities are under
`python/`; see `python/README.md` for directory layout, usage examples, data
formats, and grid-generation notes.

## Benchmarks and validation

Benchmark configurations, assets, precomputed reference outputs, and
scripts are under `benchmark/`; see `benchmark/README.md`. The repository
contains 9 elastic isotropic `b01`-`b09` cases and 93 media `p2_*` cases
covering `acoustic_iso`, `elastic_vti`, and `elastic_aniso`.
Reference outputs are stored in `benchmark/gpu_baseline/`.

Comparison tools:

```bash
python3 tests/compare_baselines.py --all \
    --ref-root /path/to/reference_output \
    --new-root benchmark/gpu_baseline \
    --report benchmark/COMPARISON.md
```

The comparison reports per-component `max_abs / max|ref|` and relative L2
`||err||_2 / ||ref||_2` with target `<= 5e-5` and upper limit `<= 1e-4`.
A time-aligned diagnostic for SAC traces is available in
`tests/compare_time_aligned.py`.

## Supported/unsupported scope

Unsupported media/features in this solver: `elastic_viscoelastic_iso`
attenuation (Graves/GMB kernels are not implemented), non-elastic-isotropic
snapshot strain, direct anisotropic layer/grid inputs with `tti`, `elastic_vti`
with `tti`, the grid VTI + `tti` combination for anisotropic media, and
binary media input `binfile`.
