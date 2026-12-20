# gpu-CGFD2D-elastic

CUDA-accelerated 2D curvilinear-grid finite-difference wave-propagation
solver with Python setup/analysis tools.

- CUDA solver sources: `src/` (unchanged in the Task 2 migration).
- Python port of all 49 original MATLAB scripts: `python/` (see
  `python/README.md` for the MATLAB-to-Python mapping and tests).
- GPU baselines and comparison with the CPU baseline: `benchmark/` (see
  `benchmark/README.md` and `benchmark/COMPARISON.md`).

## Build

```bash
make SMCODE=sm_86 CUDAHOME=/usr/local/cuda-11.8 \
     NETCDF=/data/apps/NetCDF/disable-netcdf-4.8.1 GNUHOME=/usr GNU=/usr
```

## Run a benchmark case

```bash
mkdir -p benchmark/gpu_baseline/<case>
./main benchmark/cases/<case>/config.json 0
```

## Python tests

```bash
cd python
MPLBACKEND=Agg python3 -m unittest discover -s tests -v
```
