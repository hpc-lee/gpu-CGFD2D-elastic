# gpu-CGFD2D-elastic Python Tools

All 49 MATLAB scripts previously stored in `mfiles/`, `example/prep_grid/`,
`example/prep_medium/`, `example/prep_source/`, and `example/prep_station/`
have been migrated to Python, following the approach of the CPU repository
commit `c1924a2` ("Migrate MATLAB scripts to Python").  The layout uses
shared modules plus one directory per task, with parameters defined at the
top of each script so each script can be run directly.  The CUDA solver
sources are not modified by this migration.

## Dependencies

- Python >= 3.10
- numpy, netCDF4, matplotlib, scipy (for saving `.mat` files), Pillow (for
  snapshot GIFs)

## Directory Structure

| Directory | Description |
|---|---|
| `common/` | JSON config reader (ignores keys starting with `#`), NetCDF gather routines (`gather_coord/media/metric/snap`) |
| `post/` | Post-processing and plotting: `draw_grid_coord.py`, `draw_media.py`, `draw_metric.py`, `draw_snap.py`, `draw_seismo_line.py`, `draw_seismo_recv.py` |
| `saclab/` | SAC utilities: `rsac/wsac/bsac/ch/lh/p1/p2/rqhd/rqbn/marktimes` |
| `prep_medium/` | 2D media files readable by the solver (`media_io.py`, `gen_*_lay.py`, `gen_eliso_grid.py`) and legacy 3D media tools (`media_io3d.py`, `md3lay_import.py`, `md3lay_export.py`, `md3grd_import.py`, `md3grd_export.py`, `plot_md3lay.py`, `plot_md3grd.py`, `show_md3lay.py`) |
| `prep_grid/` | Grid-interface `.gdlay` tools: `gdlay_import.py`, `gdlay_export.py`, `smooth2.py`, `gen_single_lay.py`, `gen_multi_lay.py`, `plot_gdlay.py` |
| `prep_source/` | Source-file tools: `src_export.py`, `gen_src_stfname.py`, `gen_src_stfvalue.py`, `stf_ricker.py`, `stf_rickerderiv.py`, `stf_gauss.py`, `stf_gaussderiv.py` |
| `prep_station/` | Station-list generator: `prep_station.py` |
| `addmypath.py` | Path helper replacing `mfiles/addmypath.m` |
| `tests/` | Unit tests (unittest) |

## MATLAB-to-Python Mapping

| MATLAB (`.m`) | Python |
|---|---|
| `mfiles/addmypath.m` | `addmypath.py` |
| `mfiles/gather_coord.m`, `gather_media.m`, `gather_metric.m`, `gather_snap.m` | `common/netcdf_io.py` (`gather_coord`, `gather_media`, `gather_metric`, `gather_snap`) |
| `mfiles/draw_grid_coord.m`, `draw_media.m`, `draw_metric.m`, `draw_snap.m`, `draw_seismo_line.m`, `draw_seismo_recv.m` | `post/draw_*.py` |
| `mfiles/saclab/*.m` (10 files) | `saclab/*.py` |
| `example/prep_medium/gen_*.m` (7 files) | `prep_medium/gen_*.py` (2D versions usable by the solver) |
| `example/prep_medium/md3lay_export.m`, `md3lay_import.m` | `prep_medium/md3lay_export.py`, `md3lay_import.py` |
| `example/prep_medium/md3grd_export.m`, `md3grd_import.m` | `prep_medium/md3grd_export.py`, `md3grd_import.py` |
| `example/prep_medium/plot_md3lay.m`, `plot_md3grd.m`, `show_md3lay.m` | `prep_medium/plot_md3lay.py`, `plot_md3grd.py`, `show_md3lay.py` |
| `example/prep_grid/gdlay_export.m`, `gdlay_import.m` | `prep_grid/gdlay_export.py`, `gdlay_import.py` |
| `example/prep_grid/gen_single_lay.m`, `gen_multi_lay.m` | `prep_grid/gen_single_lay.py`, `gen_multi_lay.py` |
| `example/prep_grid/plot_gdlay.m`, `smooth2.m` | `prep_grid/plot_gdlay.py`, `smooth2.py` |
| `example/prep_source/src_export.m`, `gen_src_stfname.m`, `gen_src_stfvalue.m` | `prep_source/src_export.py`, `gen_src_stfname.py`, `gen_src_stfvalue.py` |
| `example/prep_source/stf_ricker.m`, `stf_rickerderiv.m`, `stf_gauss.m`, `stf_gaussderiv.m` | `prep_source/stf_ricker.py`, `stf_rickerderiv.py`, `stf_gauss.py`, `stf_gaussderiv.py` |
| `example/prep_station/prep_station.m` | `prep_station/prep_station.py` |

## Usage Examples

Set paths and plotting parameters at the top of each script (or import the
corresponding function) and run directly, for example:

```bash
cd python/prep_medium
MPLBACKEND=Agg python3 gen_eliso_lay.py   # generate basin_el_iso.md2lay
cd ../post
python3 draw_media.py                     # plot NetCDF data from output_dir
cd ../prep_source
python3 gen_src_stfname.py                # generate event_3force_ricker.src
cd ../prep_station
python3 prep_station.py                   # generate station.list
```

After generating a `.md2lay` file, configure the simulation JSON as follows:

```json
"medium": {
  "type": "elastic_iso",
  "input_way": "infile_layer",
  "infile_layer": "basin_el_iso.md2lay",
  "equivalent_medium_method": "loc"
}
```

Grid media files use `"input_way": "infile_grid"` with `.md2grd` files.

## Grid Generation

The legacy MATLAB `example/prep_grid` utilities are ported to
`python/prep_grid` for `.gdlay` interface generation and plotting.
Computational grids for the 2D solver can also be generated with the
separate [2d_grid_generate_python](https://github.com/hpc-lee/2d_grid_generate_python)
project and imported via `coord_px0_pz0.nc`:

```json
"grid_generation_method" : {
  "import" : "/path/to/grid_dir"
}
```

Alternatively, use the built-in Cartesian grid:

```json
"grid_generation_method" : {
  "cartesian" : {
    "origin"  : [0.0, -3990.0],
    "inteval" : [10.0, 10.0]
  }
}
```

## Data Formats and Port Notes

- **NetCDF outputs** (written by the solver):
  - `coord_px0_pz0.nc`: `x`, `z`, dimensions `(k, i)`, attribute
    `count_of_physical_points = [ni, nk]`
  - `metric_px0_pz0.nc`: `jac`, `xi_x`, `xi_z`, `zeta_x`, `zeta_z`
  - `media_px0_pz0.nc`: `rho` plus, depending on media type, `kappa` /
    `lambda,mu` / `c11,c13,c33,c55` / `c11,c13,c15,c33,c35,c55`
  - `<snapshot.name>.nc`: dimensions `(time, k, i)`, variable `time` plus
    `Vx,Vz,...`
  - All 2D arrays returned by the gather/plotting routines have shape
    `(nk, ni)` (z rows, x columns)
- **SAC**: little-endian binary (70 float32 + 40 int32 + 192-byte character
  header + float32 data).
- **2D Media files** (matching `src/media/media_read_file.cpp`):
  - Layer format `.md2lay`: `media_type`, number of interfaces `NI`, then for
    each interface `npoint` and per point
    `xloc elev prop prop_coef prop_pow ...`.
  - Grid format `.md2grd`: `media_type`, number of layers `NL`, vertical grid
    point count per layer `NGz[]`, `NX MINX DX`, followed by `elev prop ...`
    for each grid surface and x position.
- **Legacy 3D media tools** (`media_io3d.py` and `md3*.py`): the original
  `.md3lay/.md3grd` formats and all media types are supported, including the
  22 independent stiffness components for `elastic_aniso_cij`.  Missing
  fields raise clear errors; the original typo (`md.detla` in
  `md3grd_export.m`) and the `C22` column indexing bug in `md3lay_import.m`
  were corrected so export/import round-trip consistently.
- **Legacy 3D source/station scripts**: `src_export.py` reproduces the
  original 3D `.src` layout (x,y,z; Fx,Fy,Fz; six moment components or
  strike/dip/rake + mu/D/A) by default.  For the 2D solver's source reader,
  pass `src["dim"] = 2` to write the 2D layout (x,z; Fx,Fz; Mxx,Mzz,Mxz).
- **gdlay**: `gdlay_import.py`/`gdlay_export.py` implement the original
  two-column `x z` interface file consistently.  `gen_multi_lay.py` uses
  the same random Gaussian-filtered surface and layer parameters as the
  MATLAB script and exports the central x-z slice as a 2-D `.gdlay` file.

## Tests

```bash
cd python
MPLBACKEND=Agg python3 -m unittest discover -s tests -v
```
