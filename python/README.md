# Python Tools

This directory provides Python utilities for generating grid/media/source/
station inputs, reading/writing SAC files, and gathering or plotting solver
outputs. Modules are organized by task under `python/`, with parameters
defined at the top of each script so scripts can also be run directly.

## Dependencies

- Python >= 3.10
- `numpy`, `netCDF4`, `matplotlib`, `scipy` (saving `.mat` files), `Pillow`
  (snapshot GIFs)

## Directory structure

| Directory | Description |
|---|---|
| `common/` | JSON config reader (ignores keys starting with `#`), NetCDF gather routines (`gather_coord/media/metric/snap`) |
| `post/` | Post-processing and plotting: `draw_grid_coord.py`, `draw_media.py`, `draw_metric.py`, `draw_snap.py`, `draw_seismo_line.py`, `draw_seismo_recv.py` |
| `saclab/` | SAC utilities: `rsac/wsac/bsac/ch/lh/p1/p2/rqhd/rqbn/marktimes` |
| `prep_medium/` | 2-D media files readable by the solver (`media_io.py`, `gen_*_lay.py`, `gen_eliso_grid.py`) and 3-D media tools (`media_io3d.py`, `md3lay_import.py`, `md3lay_export.py`, `md3grd_import.py`, `md3grd_export.py`, `plot_md3lay.py`, `plot_md3grd.py`, `show_md3lay.py`) |
| `prep_grid/` | Grid-interface `.gdlay` tools: `gdlay_import.py`, `gdlay_export.py`, `smooth2.py`, `gen_single_lay.py`, `gen_multi_lay.py`, `plot_gdlay.py` |
| `prep_source/` | Source-file tools: `src_export.py`, `gen_src_stfname.py`, `gen_src_stfvalue.py`, `stf_ricker.py`, `stf_rickerderiv.py`, `stf_gauss.py`, `stf_gaussderiv.py` |
| `prep_station/` | Station-list generator: `prep_station.py` |
| `addmypath.py` | Add the Python utility modules to `sys.path` |
| `tests/` | Unit tests (unittest) |

## Usage examples

Set paths and plotting parameters at the top of each script (or import the
corresponding function) and run directly:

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

## Grid generation

`python/prep_grid` provides `.gdlay` interface generation and plotting.
Computational grids for the 2-D solver can also be generated with the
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

## Data formats

- **NetCDF outputs**:
  - `coord_px0_pz0.nc`: `x`, `z`, dimensions `(k, i)`, attribute
    `count_of_physical_points = [ni, nk]`
  - `metric_px0_pz0.nc`: `jac`, `xi_x`, `xi_z`, `zeta_x`, `zeta_z`
  - `media_px0_pz0.nc`: `rho` plus, depending on media type, `kappa` /
    `lambda,mu` / `c11,c13,c33,c55` / `c11,c13,c15,c33,c35,c55`
  - `<snapshot.name>.nc`: dimensions `(time, k, i)`, variable `time` plus
    `Vx,Vz,...`
  - All 2-D arrays returned by gather/plotting routines have shape
    `(nk, ni)` (z rows, x columns).
- **SAC**: little-endian binary (70 float32 + 40 int32 + 192-byte character
  header + float32 data).
- **2-D media files**:
  - Layer format `.md2lay`: `media_type`, number of interfaces `NI`, then for
    each interface `npoint` and per point
    `xloc elev prop prop_coef prop_pow ...`.
  - Grid format `.md2grd`: `media_type`, number of layers `NL`, vertical grid
    point count per layer `NGz[]`, `NX MINX DX`, followed by `elev prop ...`
    for each grid surface and x position.
- **3-D media tools** (`media_io3d.py` and `md3*.py`): `.md3lay/.md3grd`
  formats supporting all media types, including the 22 independent stiffness
  components for `elastic_aniso_cij`. Missing fields raise clear errors;
  import/export round-trip consistently.
- **3-D source/station scripts**: `src_export.py` writes the 3-D `.src`
  layout (x,y,z; Fx,Fy,Fz; six moment components or strike/dip/rake +
  mu/D/A) by default. For the 2-D solver's source reader, pass
  `src["dim"] = 2` to write the 2-D layout (x,z; Fx,Fz; Mxx,Mzz,Mxz).
- **gdlay**: `gdlay_import.py`/`gdlay_export.py` read/write two-column
  `x z` interface files. `gen_multi_lay.py` uses a random Gaussian-filtered
  surface and fixed layer parameters and exports a central x-z slice as a
  2-D `.gdlay` file.

## Tests

```bash
cd python
MPLBACKEND=Agg python3 -m unittest discover -s tests -v
```
