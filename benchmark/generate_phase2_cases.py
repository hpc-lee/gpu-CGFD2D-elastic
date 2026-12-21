#!/usr/bin/env python3
"""Generate GPU phase-2 media benchmark configs (tasks 3 extension).

Writes identical physical cases to:
  - /data/lihl/code/gpu-CGFD2D-elastic/benchmark/cases/<name>/config.json
    (reference outputs go to benchmark/gpu_baseline/<name>)
  - /data/lihl/code/cgfd2d-cuda/benchmark/cases/<name>/config.json
    (refactored outputs go to benchmark/output/<name>)

Only features implemented by the original CUDA solver are included; unsupported
original combinations are documented in REFACTOR_PLAN.md / README.
"""
from __future__ import annotations

import copy
import json
import os

GPU_ROOT = "/data/lihl/code/gpu-CGFD2D-elastic"
CUDA_ROOT = "/data/lihl/code/cgfd2d-cuda"
ASSET = "benchmark/assets/phase2"

SOURCES = {
    "analytic": f"{ASSET}/source_p2.src",
    "discrete": f"{ASSET}/source_p2_discrete.src",
    "analytic_force": f"{ASSET}/source_p2_force.src",
    "discrete_force": f"{ASSET}/source_p2_force_discrete.src",
}
COMBOS = [
    ("cfspml", "analytic"),
    ("ablexp", "discrete"),
    ("cfspml", "discrete"),
    ("ablexp", "analytic"),
]


def boundary_block(boundary: str):
    if boundary == "cfspml":
        b = {"cfspml": {"number_of_layers": 10, "alpha_max": 3.14,
                        "beta_max": 2.0, "ref_vel": 5000.0}}
    elif boundary == "ablexp":
        b = {"ablexp": {"number_of_layers": 8, "ref_vel": 5000.0}}
    else:
        raise ValueError(boundary)
    return copy.deepcopy(b)


def make_cfg(mtype, way, method, infile, boundary, source):
    xb = boundary_block(boundary)
    zb = boundary_block(boundary)
    cfg = {
        "number_of_total_grid_points_x": 61,
        "number_of_total_grid_points_z": 41,
        "size_of_time_step": 0.002,
        "number_of_time_steps": 100,
        "#time_window_length": 0.2,
        "check_stability": 1,
        "boundary_x_left": xb,
        "boundary_x_right": boundary_block(boundary),
        "boundary_z_bottom": zb,
        "boundary_z_top": {"free": "timg"},
        "grid_generation_method": {
            "cartesian": {"origin": [0.0, -400.0], "inteval": [10.0, 10.0]}
        },
        "is_export_grid": 1,
        "metric_calculation_method": {"calculate": 1},
        "is_export_metric": 1,
        "medium": {
            "type": mtype,
            "input_way": way,
            "equivalent_medium_method": method,
        },
        "is_export_media": 1,
        "in_source_file": SOURCES[source],
        "is_export_source": 1,
        "in_station_file": f"{ASSET}/station_p2.list",
        "receiver_line": [
            {"name": "line_x_1", "grid_index_start": [11, 31],
             "grid_index_incre": [10, 0], "grid_index_count": 5},
            {"name": "line_z_1", "grid_index_start": [31, 36],
             "grid_index_incre": [0, -5], "grid_index_count": 5},
        ],
        "snapshot": [
            {"name": "volume", "grid_index_start": [21, 11],
             "grid_index_count": [21, 11], "grid_index_incre": [2, 2],
             "time_index_start": 0, "time_index_incre": 100,
             "save_velocity": 1, "save_stress": 1, "save_strain": 0}
        ],
        "check_nan_every_nummber_of_steps": 0,
        "output_all": 0,
    }
    if way == "import":
        d = f"{ASSET}/{infile}"
        cfg["medium"]["import"] = d
        # Original CUDA main calls md_import with grid_import_dir; keep both
        # keys so Cartesian grid generation wins while the media directory is
        # still available to the original solver.
        cfg["grid_generation_method"]["import"] = d
    elif way == "infile_layer":
        cfg["medium"]["infile_layer"] = f"{ASSET}/{infile}"
    elif way == "infile_grid":
        cfg["medium"]["infile_grid"] = f"{ASSET}/{infile}"
    elif way != "code":
        raise ValueError(way)
    return cfg


CASES = []


def add(media_token, mtype, input_token, way, method, infile, boundary,
        source):
    name = (f"p2_{media_token}_{input_token}_{method}_{boundary}_{source}")
    CASES.append((name, make_cfg(mtype, way, method, infile, boundary,
                                 source)))


# ---------------------------------------------------------------------------
# acoustic_iso
# ---------------------------------------------------------------------------
for i, (b, s) in enumerate(COMBOS):
    add("acoustic", "acoustic_iso", "code", "code", "loc", None, b, s)
add("acoustic", "acoustic_iso", "code", "code", "loc", None,
    "cfspml", "analytic_force")
add("acoustic", "acoustic_iso", "code", "code", "loc", None,
    "ablexp", "discrete_force")
for i, (b, s) in enumerate(COMBOS):
    add("acoustic", "acoustic_iso", "import", "import", "loc",
        "acoustic_import", b, s)
for method, b1, s1, b2, s2 in [
    ("loc", "cfspml", "analytic", "ablexp", "discrete"),
    ("har", "cfspml", "discrete", "ablexp", "analytic"),
    ("ari", "cfspml", "analytic", "ablexp", "discrete"),
]:
    add("acoustic", "acoustic_iso", "layer", "infile_layer", method,
        "acoustic_layer.md2lay", b1, s1)
    add("acoustic", "acoustic_iso", "layer", "infile_layer", method,
        "acoustic_layer.md2lay", b2, s2)
    add("acoustic", "acoustic_iso", "grid", "infile_grid", method,
        "acoustic_grid.md2grd", b1, s1)
    add("acoustic", "acoustic_iso", "grid", "infile_grid", method,
        "acoustic_grid.md2grd", b2, s2)

# ---------------------------------------------------------------------------
# elastic_vti
# ---------------------------------------------------------------------------
for i, (b, s) in enumerate(COMBOS):
    add("vti", "elastic_vti", "code", "code", "loc", None, b, s)
add("vti", "elastic_vti", "code", "code", "loc", None,
    "cfspml", "analytic_force")
add("vti", "elastic_vti", "code", "code", "loc", None,
    "ablexp", "discrete_force")
for i, (b, s) in enumerate(COMBOS):
    add("vti", "elastic_vti", "import", "import", "loc",
        "vti_import", b, s)
idx = 0
for fmt, infile in [("prem", "vti_prem"), ("thomsen", "vti_thomsen"),
                    ("cij", "vti_cij")]:
    for method in ["loc", "har", "ari"]:
        b, s = COMBOS[idx % 4]
        idx += 1
        add("vti", "elastic_vti", f"layer_{fmt}", "infile_layer", method,
            f"{infile}.md2lay", b, s)
idx = 0
for fmt, infile in [("prem", "vti_prem"), ("thomsen", "vti_thomsen"),
                    ("cij", "vti_cij")]:
    for method in ["loc", "har", "ari"]:
        b, s = COMBOS[idx % 4]
        idx += 1
        add("vti", "elastic_vti", f"grid_{fmt}", "infile_grid", method,
            f"{infile}.md2grd", b, s)

# ---------------------------------------------------------------------------
# elastic_aniso
# ---------------------------------------------------------------------------
for i, (b, s) in enumerate(COMBOS):
    add("aniso", "elastic_aniso", "code", "code", "loc", None, b, s)
add("aniso", "elastic_aniso", "code", "code", "loc", None,
    "cfspml", "analytic_force")
add("aniso", "elastic_aniso", "code", "code", "loc", None,
    "ablexp", "discrete_force")
for i, (b, s) in enumerate(COMBOS):
    add("aniso", "elastic_aniso", "import", "import", "loc",
        "aniso_import", b, s)

# Direct anisotropic formats: loc/har/ari only (tti method is a no-op TODO
# in the original CUDA media code and is not included).
idx = 0
for fmt, infile in [("cij", "aniso_cij"), ("tti_thomsen", "aniso_tti_thomsen"),
                    ("tti_bond", "aniso_tti_bond")]:
    for method in ["loc", "har", "ari"]:
        b, s = COMBOS[idx % 4]
        idx += 1
        add("aniso", "elastic_aniso", f"layer_{fmt}", "infile_layer",
            method, f"{infile}.md2lay", b, s)
idx = 0
for fmt, infile in [("cij", "aniso_cij"), ("tti_thomsen", "aniso_tti_thomsen"),
                    ("tti_bond", "aniso_tti_bond")]:
    for method in ["loc", "har", "ari"]:
        b, s = COMBOS[idx % 4]
        idx += 1
        add("aniso", "elastic_aniso", f"grid_{fmt}", "infile_grid",
            method, f"{infile}.md2grd", b, s)

# Isotropic / VTI layer inputs converted to anisotropic media:
# iso supports loc/har/ari/tti; VTI supports loc/har/ari/tti for layer and
# loc/har/ari for grid (original CUDA grid VTI+tti dispatch is broken).
idx = 0
for method in ["loc", "har", "ari", "tti"]:
    b, s = COMBOS[idx % 4]
    idx += 1
    add("aniso", "elastic_aniso", "layer_iso", "infile_layer", method,
        "el_iso.md2lay", b, s)
idx = 0
for method in ["loc", "har", "ari", "tti"]:
    b, s = COMBOS[idx % 4]
    idx += 1
    add("aniso", "elastic_aniso", "layer_vti", "infile_layer", method,
        "vti_thomsen.md2lay", b, s)
idx = 0
for method in ["loc", "har", "ari", "tti"]:
    b, s = COMBOS[idx % 4]
    idx += 1
    add("aniso", "elastic_aniso", "grid_iso", "infile_grid", method,
        "el_iso.md2grd", b, s)
idx = 0
for method in ["loc", "har", "ari"]:
    b, s = COMBOS[idx % 4]
    idx += 1
    add("aniso", "elastic_aniso", "grid_vti", "infile_grid", method,
        "vti_thomsen.md2grd", b, s)


def write_one(root: str, out_subdir: str, name: str, cfg: dict):
    c = copy.deepcopy(cfg)
    for k in ("grid_export_dir", "media_export_dir", "source_export_dir",
              "output_dir"):
        c[k] = f"{out_subdir}/{name}"
    path = os.path.join(root, "benchmark", "cases", name, "config.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(c, f, indent=2)
        f.write("\n")


def main():
    names = set()
    for name, cfg in CASES:
        assert name not in names, f"duplicate name {name}"
        names.add(name)
        write_one(GPU_ROOT, "benchmark/gpu_baseline", name, cfg)
        write_one(CUDA_ROOT, "benchmark/output", name, cfg)
    manifest = [
        {"name": name, "medium": cfg["medium"]["type"],
         "input_way": cfg["medium"]["input_way"],
         "method": cfg["medium"]["equivalent_medium_method"],
         "boundary": "ablexp" if "ablexp" in cfg["boundary_x_left"] else "cfspml",
         "source": os.path.basename(cfg["in_source_file"])}
        for name, cfg in CASES
    ]
    for root in (GPU_ROOT, CUDA_ROOT):
        with open(os.path.join(root, "benchmark", "cases_phase2_manifest.json"),
                  "w", encoding="utf-8") as f:
            json.dump(manifest, f, indent=2)
            f.write("\n")
    print(f"wrote {len(CASES)} configs to both repositories")


if __name__ == "__main__":
    main()
