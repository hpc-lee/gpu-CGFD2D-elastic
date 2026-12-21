# GPU Outputs vs Reference Solution Numerical Comparison

- Generated: 2026-12-21 02:17:34 UTC
- Reference root: `/data/lihl/code/CGFD2D-elastic/benchmark/output`
- Candidate root: `benchmark/gpu_baseline`
- Precision: FP32 single precision end-to-end
- Error measures per component: `max_abs/max|ref|` = max|new-ref| / max|ref|; `rel_L2` = ||new-ref||_2 / ||ref||_2
- Acceptance criteria: target <= 5e-05, upper limit <= 1e-04 (both measures). Values > upper limit are FAIL.
- SAC components are aggregated over all station files (`SAC station: <cmp>`) and all receiver-line files (`SAC line: <cmp>`) of the case; NetCDF rows are per variable.
- All numbers below are computed by `tests/compare_baselines.py` from the actual output files.

## Summary

| Case | Components checked | Worst max_abs/max|ref| | Worst rel_L2 | Structural check | Overall |
|---|---|---|---|---|---|
| b01_cart_cfspml_analytic_code | 26 | 6.255537e-01 | 2.866584e-01 | PASS | FAIL |
| b02_cart_ablexp_analytic_code | 26 | 6.255537e-01 | 2.867675e-01 | PASS | FAIL |
| b03_import_cfspml_analytic_code | 26 | 2.114439e-01 | 1.993124e-01 | PASS | FAIL |
| b04_import_ablexp_analytic_code | 26 | 2.114439e-01 | 1.993356e-01 | PASS | FAIL |
| b05_cart_cfspml_discrete_code | 26 | 6.255407e-01 | 2.866583e-01 | PASS | FAIL |
| b06_cart_cfspml_analytic_import_media | 26 | 6.255423e-01 | 2.866585e-01 | PASS | FAIL |
| b07_cart_cfspml_analytic_layer_media | 26 | 6.255537e-01 | 2.866584e-01 | PASS | FAIL |
| b08_cart_cfspml_analytic_grid_media | 26 | 6.255537e-01 | 2.866584e-01 | PASS | FAIL |
| b09_import_ablexp_discrete_layer_media | 26 | 2.114439e-01 | 1.993355e-01 | PASS | FAIL |
| p2_acoustic_code_loc_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_code_loc_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_code_loc_ablexp_discrete_force | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_code_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_code_loc_cfspml_analytic_force | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_code_loc_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_grid_ari_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_grid_ari_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_grid_har_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_grid_har_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_grid_loc_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_grid_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_import_loc_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_import_loc_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_import_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_import_loc_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_layer_ari_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_layer_ari_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_layer_har_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_layer_har_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_layer_loc_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_acoustic_layer_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_code_loc_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_code_loc_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_code_loc_ablexp_discrete_force | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_code_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_code_loc_cfspml_analytic_force | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_code_loc_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_cij_ari_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_cij_har_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_cij_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_iso_ari_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_iso_har_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_iso_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_iso_tti_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_tti_bond_ari_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_tti_bond_har_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_tti_bond_loc_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_tti_thomsen_ari_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_tti_thomsen_har_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_tti_thomsen_loc_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_vti_ari_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_vti_har_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_grid_vti_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_import_loc_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_import_loc_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_import_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_import_loc_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_cij_ari_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_cij_har_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_cij_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_iso_ari_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_iso_har_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_iso_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_iso_tti_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_tti_bond_ari_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_tti_bond_har_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_tti_bond_loc_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_tti_thomsen_ari_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_tti_thomsen_har_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_tti_thomsen_loc_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_vti_ari_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_vti_har_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_vti_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_aniso_layer_vti_tti_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_code_loc_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_code_loc_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_code_loc_ablexp_discrete_force | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_code_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_code_loc_cfspml_analytic_force | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_code_loc_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_grid_cij_ari_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_grid_cij_har_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_grid_cij_loc_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_grid_prem_ari_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_grid_prem_har_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_grid_prem_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_grid_thomsen_ari_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_grid_thomsen_har_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_grid_thomsen_loc_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_import_loc_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_import_loc_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_import_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_import_loc_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_layer_cij_ari_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_layer_cij_har_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_layer_cij_loc_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_layer_prem_ari_cfspml_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_layer_prem_har_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_layer_prem_loc_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_layer_thomsen_ari_ablexp_discrete | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_layer_thomsen_har_cfspml_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |
| p2_vti_layer_thomsen_loc_ablexp_analytic | 0 | 0.000000e+00 | 0.000000e+00 | FAIL | FAIL |

## b01_cart_cfspml_analytic_code

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/b01_cart_cfspml_analytic_code`  
Candidate: `benchmark/gpu_baseline/b01_cart_cfspml_analytic_code`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 6.255537e-01; worst `rel_L2` = 2.866584e-01; structural check (dims/vars/attrs/file sets/SAC headers): PASS; SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|
| coord_px0_pz0.nc: x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| coord_px0_pz0.nc: z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: rho | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: lambda | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: mu | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: jac | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| volume_vel.nc: time | 1.248442e-03 | 2.037829e-03 | FAIL (>1e-4) |
| volume_vel.nc: Vx | 1.414571e-01 | 1.770706e-01 | FAIL (>1e-4) |
| volume_vel.nc: Vz | 1.426588e-01 | 1.765060e-01 | FAIL (>1e-4) |
| SAC station: Exx | 1.790695e-01 | 1.752547e-01 | FAIL (>1e-4) |
| SAC station: Exz | 1.893453e-01 | 1.975256e-01 | FAIL (>1e-4) |
| SAC station: Ezz | 2.024090e-01 | 1.973291e-01 | FAIL (>1e-4) |
| SAC station: Txx | 1.792190e-01 | 1.752302e-01 | FAIL (>1e-4) |
| SAC station: Txz | 1.893453e-01 | 1.975256e-01 | FAIL (>1e-4) |
| SAC station: Tzz | 1.983783e-01 | 1.973955e-01 | FAIL (>1e-4) |
| SAC station: Vx | 1.795832e-01 | 1.758563e-01 | FAIL (>1e-4) |
| SAC station: Vz | 1.804150e-01 | 1.760336e-01 | FAIL (>1e-4) |
| SAC line: Txx | 1.253268e-01 | 1.375579e-01 | FAIL (>1e-4) |
| SAC line: Txz | 6.255537e-01 | 2.866584e-01 | FAIL (>1e-4) |
| SAC line: Tzz | 1.227153e-01 | 1.370111e-01 | FAIL (>1e-4) |
| SAC line: Vx | 1.791640e-01 | 1.785161e-01 | FAIL (>1e-4) |
| SAC line: Vz | 1.957772e-01 | 1.703698e-01 | FAIL (>1e-4) |

## b02_cart_ablexp_analytic_code

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/b02_cart_ablexp_analytic_code`  
Candidate: `benchmark/gpu_baseline/b02_cart_ablexp_analytic_code`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 6.255537e-01; worst `rel_L2` = 2.867675e-01; structural check (dims/vars/attrs/file sets/SAC headers): PASS; SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|
| coord_px0_pz0.nc: x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| coord_px0_pz0.nc: z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: rho | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: lambda | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: mu | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: jac | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| volume_vel.nc: time | 1.248442e-03 | 2.037829e-03 | FAIL (>1e-4) |
| volume_vel.nc: Vx | 1.414571e-01 | 1.772264e-01 | FAIL (>1e-4) |
| volume_vel.nc: Vz | 1.426588e-01 | 1.766471e-01 | FAIL (>1e-4) |
| SAC station: Exx | 1.790695e-01 | 1.752547e-01 | FAIL (>1e-4) |
| SAC station: Exz | 1.893453e-01 | 1.975256e-01 | FAIL (>1e-4) |
| SAC station: Ezz | 2.024090e-01 | 1.973291e-01 | FAIL (>1e-4) |
| SAC station: Txx | 1.792190e-01 | 1.752302e-01 | FAIL (>1e-4) |
| SAC station: Txz | 1.893453e-01 | 1.975256e-01 | FAIL (>1e-4) |
| SAC station: Tzz | 1.983783e-01 | 1.973955e-01 | FAIL (>1e-4) |
| SAC station: Vx | 1.795832e-01 | 1.758563e-01 | FAIL (>1e-4) |
| SAC station: Vz | 1.804150e-01 | 1.760336e-01 | FAIL (>1e-4) |
| SAC line: Txx | 1.253268e-01 | 1.375334e-01 | FAIL (>1e-4) |
| SAC line: Txz | 6.255537e-01 | 2.867675e-01 | FAIL (>1e-4) |
| SAC line: Tzz | 1.227153e-01 | 1.370111e-01 | FAIL (>1e-4) |
| SAC line: Vx | 1.791640e-01 | 1.781209e-01 | FAIL (>1e-4) |
| SAC line: Vz | 1.957772e-01 | 1.703647e-01 | FAIL (>1e-4) |

## b03_import_cfspml_analytic_code

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/b03_import_cfspml_analytic_code`  
Candidate: `benchmark/gpu_baseline/b03_import_cfspml_analytic_code`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 2.114439e-01; worst `rel_L2` = 1.993124e-01; structural check (dims/vars/attrs/file sets/SAC headers): PASS; SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|
| coord_px0_pz0.nc: x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| coord_px0_pz0.nc: z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: rho | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: lambda | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: mu | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: jac | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| volume_vel.nc: time | 1.248442e-03 | 2.037829e-03 | FAIL (>1e-4) |
| volume_vel.nc: Vx | 1.414718e-01 | 1.771072e-01 | FAIL (>1e-4) |
| volume_vel.nc: Vz | 1.424577e-01 | 1.765706e-01 | FAIL (>1e-4) |
| SAC station: Exx | 1.775770e-01 | 1.751829e-01 | FAIL (>1e-4) |
| SAC station: Exz | 2.113602e-01 | 1.993124e-01 | FAIL (>1e-4) |
| SAC station: Ezz | 1.996840e-01 | 1.978946e-01 | FAIL (>1e-4) |
| SAC station: Txx | 1.776080e-01 | 1.752483e-01 | FAIL (>1e-4) |
| SAC station: Txz | 2.113602e-01 | 1.993124e-01 | FAIL (>1e-4) |
| SAC station: Tzz | 1.966270e-01 | 1.971629e-01 | FAIL (>1e-4) |
| SAC station: Vx | 1.792152e-01 | 1.759620e-01 | FAIL (>1e-4) |
| SAC station: Vz | 1.801039e-01 | 1.759712e-01 | FAIL (>1e-4) |
| SAC line: Txx | 1.335924e-01 | 1.579555e-01 | FAIL (>1e-4) |
| SAC line: Txz | 2.114439e-01 | 1.992947e-01 | FAIL (>1e-4) |
| SAC line: Tzz | 1.480856e-01 | 1.664667e-01 | FAIL (>1e-4) |
| SAC line: Vx | 1.785147e-01 | 1.766509e-01 | FAIL (>1e-4) |
| SAC line: Vz | 1.914215e-01 | 1.747771e-01 | FAIL (>1e-4) |

## b04_import_ablexp_analytic_code

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/b04_import_ablexp_analytic_code`  
Candidate: `benchmark/gpu_baseline/b04_import_ablexp_analytic_code`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 2.114439e-01; worst `rel_L2` = 1.993356e-01; structural check (dims/vars/attrs/file sets/SAC headers): PASS; SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|
| coord_px0_pz0.nc: x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| coord_px0_pz0.nc: z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: rho | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: lambda | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: mu | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: jac | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| volume_vel.nc: time | 1.248442e-03 | 2.037829e-03 | FAIL (>1e-4) |
| volume_vel.nc: Vx | 1.414718e-01 | 1.772689e-01 | FAIL (>1e-4) |
| volume_vel.nc: Vz | 1.424577e-01 | 1.766875e-01 | FAIL (>1e-4) |
| SAC station: Exx | 1.775770e-01 | 1.751829e-01 | FAIL (>1e-4) |
| SAC station: Exz | 2.113602e-01 | 1.993124e-01 | FAIL (>1e-4) |
| SAC station: Ezz | 1.996840e-01 | 1.978946e-01 | FAIL (>1e-4) |
| SAC station: Txx | 1.776080e-01 | 1.752483e-01 | FAIL (>1e-4) |
| SAC station: Txz | 2.113602e-01 | 1.993124e-01 | FAIL (>1e-4) |
| SAC station: Tzz | 1.966270e-01 | 1.971629e-01 | FAIL (>1e-4) |
| SAC station: Vx | 1.792152e-01 | 1.759620e-01 | FAIL (>1e-4) |
| SAC station: Vz | 1.801039e-01 | 1.759712e-01 | FAIL (>1e-4) |
| SAC line: Txx | 1.335924e-01 | 1.575733e-01 | FAIL (>1e-4) |
| SAC line: Txz | 2.114439e-01 | 1.993356e-01 | FAIL (>1e-4) |
| SAC line: Tzz | 1.480856e-01 | 1.664671e-01 | FAIL (>1e-4) |
| SAC line: Vx | 1.785147e-01 | 1.762116e-01 | FAIL (>1e-4) |
| SAC line: Vz | 1.914215e-01 | 1.747682e-01 | FAIL (>1e-4) |

## b05_cart_cfspml_discrete_code

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/b05_cart_cfspml_discrete_code`  
Candidate: `benchmark/gpu_baseline/b05_cart_cfspml_discrete_code`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 6.255407e-01; worst `rel_L2` = 2.866583e-01; structural check (dims/vars/attrs/file sets/SAC headers): PASS; SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|
| coord_px0_pz0.nc: x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| coord_px0_pz0.nc: z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: rho | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: lambda | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: mu | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: jac | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| volume_vel.nc: time | 1.248442e-03 | 2.037829e-03 | FAIL (>1e-4) |
| volume_vel.nc: Vx | 1.414567e-01 | 1.770706e-01 | FAIL (>1e-4) |
| volume_vel.nc: Vz | 1.426591e-01 | 1.765060e-01 | FAIL (>1e-4) |
| SAC station: Exx | 1.790698e-01 | 1.752546e-01 | FAIL (>1e-4) |
| SAC station: Exz | 1.893455e-01 | 1.975258e-01 | FAIL (>1e-4) |
| SAC station: Ezz | 2.024085e-01 | 1.973291e-01 | FAIL (>1e-4) |
| SAC station: Txx | 1.792193e-01 | 1.752302e-01 | FAIL (>1e-4) |
| SAC station: Txz | 1.893455e-01 | 1.975258e-01 | FAIL (>1e-4) |
| SAC station: Tzz | 1.983778e-01 | 1.973954e-01 | FAIL (>1e-4) |
| SAC station: Vx | 1.795833e-01 | 1.758563e-01 | FAIL (>1e-4) |
| SAC station: Vz | 1.804149e-01 | 1.760336e-01 | FAIL (>1e-4) |
| SAC line: Txx | 1.253269e-01 | 1.375579e-01 | FAIL (>1e-4) |
| SAC line: Txz | 6.255407e-01 | 2.866583e-01 | FAIL (>1e-4) |
| SAC line: Tzz | 1.227152e-01 | 1.370111e-01 | FAIL (>1e-4) |
| SAC line: Vx | 1.791644e-01 | 1.785161e-01 | FAIL (>1e-4) |
| SAC line: Vz | 1.957766e-01 | 1.703697e-01 | FAIL (>1e-4) |

## b06_cart_cfspml_analytic_import_media

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/b06_cart_cfspml_analytic_import_media`  
Candidate: `benchmark/gpu_baseline/b06_cart_cfspml_analytic_import_media`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 6.255423e-01; worst `rel_L2` = 2.866585e-01; structural check (dims/vars/attrs/file sets/SAC headers): PASS; SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|
| coord_px0_pz0.nc: x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| coord_px0_pz0.nc: z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: rho | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: lambda | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: mu | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: jac | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| volume_vel.nc: time | 1.248442e-03 | 2.037829e-03 | FAIL (>1e-4) |
| volume_vel.nc: Vx | 1.414568e-01 | 1.770706e-01 | FAIL (>1e-4) |
| volume_vel.nc: Vz | 1.426590e-01 | 1.765059e-01 | FAIL (>1e-4) |
| SAC station: Exx | 1.790698e-01 | 1.752547e-01 | FAIL (>1e-4) |
| SAC station: Exz | 1.893432e-01 | 1.975256e-01 | FAIL (>1e-4) |
| SAC station: Ezz | 2.024100e-01 | 1.973291e-01 | FAIL (>1e-4) |
| SAC station: Txx | 1.792193e-01 | 1.752302e-01 | FAIL (>1e-4) |
| SAC station: Txz | 1.893432e-01 | 1.975256e-01 | FAIL (>1e-4) |
| SAC station: Tzz | 1.983792e-01 | 1.973955e-01 | FAIL (>1e-4) |
| SAC station: Vx | 1.795831e-01 | 1.758563e-01 | FAIL (>1e-4) |
| SAC station: Vz | 1.804149e-01 | 1.760336e-01 | FAIL (>1e-4) |
| SAC line: Txx | 1.253267e-01 | 1.375579e-01 | FAIL (>1e-4) |
| SAC line: Txz | 6.255423e-01 | 2.866585e-01 | FAIL (>1e-4) |
| SAC line: Tzz | 1.227153e-01 | 1.370111e-01 | FAIL (>1e-4) |
| SAC line: Vx | 1.791640e-01 | 1.785161e-01 | FAIL (>1e-4) |
| SAC line: Vz | 1.957766e-01 | 1.703697e-01 | FAIL (>1e-4) |

## b07_cart_cfspml_analytic_layer_media

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/b07_cart_cfspml_analytic_layer_media`  
Candidate: `benchmark/gpu_baseline/b07_cart_cfspml_analytic_layer_media`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 6.255537e-01; worst `rel_L2` = 2.866584e-01; structural check (dims/vars/attrs/file sets/SAC headers): PASS; SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|
| coord_px0_pz0.nc: x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| coord_px0_pz0.nc: z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: rho | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: lambda | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: mu | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: jac | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| volume_vel.nc: time | 1.248442e-03 | 2.037829e-03 | FAIL (>1e-4) |
| volume_vel.nc: Vx | 1.414571e-01 | 1.770706e-01 | FAIL (>1e-4) |
| volume_vel.nc: Vz | 1.426588e-01 | 1.765060e-01 | FAIL (>1e-4) |
| SAC station: Exx | 1.790695e-01 | 1.752547e-01 | FAIL (>1e-4) |
| SAC station: Exz | 1.893453e-01 | 1.975256e-01 | FAIL (>1e-4) |
| SAC station: Ezz | 2.024090e-01 | 1.973291e-01 | FAIL (>1e-4) |
| SAC station: Txx | 1.792190e-01 | 1.752302e-01 | FAIL (>1e-4) |
| SAC station: Txz | 1.893453e-01 | 1.975256e-01 | FAIL (>1e-4) |
| SAC station: Tzz | 1.983783e-01 | 1.973955e-01 | FAIL (>1e-4) |
| SAC station: Vx | 1.795832e-01 | 1.758563e-01 | FAIL (>1e-4) |
| SAC station: Vz | 1.804150e-01 | 1.760336e-01 | FAIL (>1e-4) |
| SAC line: Txx | 1.253268e-01 | 1.375579e-01 | FAIL (>1e-4) |
| SAC line: Txz | 6.255537e-01 | 2.866584e-01 | FAIL (>1e-4) |
| SAC line: Tzz | 1.227153e-01 | 1.370111e-01 | FAIL (>1e-4) |
| SAC line: Vx | 1.791640e-01 | 1.785161e-01 | FAIL (>1e-4) |
| SAC line: Vz | 1.957772e-01 | 1.703698e-01 | FAIL (>1e-4) |

## b08_cart_cfspml_analytic_grid_media

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/b08_cart_cfspml_analytic_grid_media`  
Candidate: `benchmark/gpu_baseline/b08_cart_cfspml_analytic_grid_media`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 6.255537e-01; worst `rel_L2` = 2.866584e-01; structural check (dims/vars/attrs/file sets/SAC headers): PASS; SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|
| coord_px0_pz0.nc: x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| coord_px0_pz0.nc: z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: rho | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: lambda | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: mu | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: jac | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| volume_vel.nc: time | 1.248442e-03 | 2.037829e-03 | FAIL (>1e-4) |
| volume_vel.nc: Vx | 1.414571e-01 | 1.770706e-01 | FAIL (>1e-4) |
| volume_vel.nc: Vz | 1.426588e-01 | 1.765060e-01 | FAIL (>1e-4) |
| SAC station: Exx | 1.790695e-01 | 1.752547e-01 | FAIL (>1e-4) |
| SAC station: Exz | 1.893453e-01 | 1.975256e-01 | FAIL (>1e-4) |
| SAC station: Ezz | 2.024090e-01 | 1.973291e-01 | FAIL (>1e-4) |
| SAC station: Txx | 1.792190e-01 | 1.752302e-01 | FAIL (>1e-4) |
| SAC station: Txz | 1.893453e-01 | 1.975256e-01 | FAIL (>1e-4) |
| SAC station: Tzz | 1.983783e-01 | 1.973955e-01 | FAIL (>1e-4) |
| SAC station: Vx | 1.795832e-01 | 1.758563e-01 | FAIL (>1e-4) |
| SAC station: Vz | 1.804150e-01 | 1.760336e-01 | FAIL (>1e-4) |
| SAC line: Txx | 1.253268e-01 | 1.375579e-01 | FAIL (>1e-4) |
| SAC line: Txz | 6.255537e-01 | 2.866584e-01 | FAIL (>1e-4) |
| SAC line: Tzz | 1.227153e-01 | 1.370111e-01 | FAIL (>1e-4) |
| SAC line: Vx | 1.791640e-01 | 1.785161e-01 | FAIL (>1e-4) |
| SAC line: Vz | 1.957772e-01 | 1.703698e-01 | FAIL (>1e-4) |

## b09_import_ablexp_discrete_layer_media

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/b09_import_ablexp_discrete_layer_media`  
Candidate: `benchmark/gpu_baseline/b09_import_ablexp_discrete_layer_media`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 2.114439e-01; worst `rel_L2` = 1.993355e-01; structural check (dims/vars/attrs/file sets/SAC headers): PASS; SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|
| coord_px0_pz0.nc: x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| coord_px0_pz0.nc: z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: rho | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: lambda | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| media_px0_pz0.nc: mu | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: jac | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: xi_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_x | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| metric_px0_pz0.nc: zeta_z | 0.000000e+00 | 0.000000e+00 | PASS (<=5e-5) |
| volume_vel.nc: time | 1.248442e-03 | 2.037829e-03 | FAIL (>1e-4) |
| volume_vel.nc: Vx | 1.414722e-01 | 1.772689e-01 | FAIL (>1e-4) |
| volume_vel.nc: Vz | 1.424575e-01 | 1.766875e-01 | FAIL (>1e-4) |
| SAC station: Exx | 1.775767e-01 | 1.751829e-01 | FAIL (>1e-4) |
| SAC station: Exz | 2.113575e-01 | 1.993124e-01 | FAIL (>1e-4) |
| SAC station: Ezz | 1.996839e-01 | 1.978946e-01 | FAIL (>1e-4) |
| SAC station: Txx | 1.776080e-01 | 1.752483e-01 | FAIL (>1e-4) |
| SAC station: Txz | 2.113575e-01 | 1.993124e-01 | FAIL (>1e-4) |
| SAC station: Tzz | 1.966263e-01 | 1.971628e-01 | FAIL (>1e-4) |
| SAC station: Vx | 1.792151e-01 | 1.759620e-01 | FAIL (>1e-4) |
| SAC station: Vz | 1.801038e-01 | 1.759712e-01 | FAIL (>1e-4) |
| SAC line: Txx | 1.335917e-01 | 1.575732e-01 | FAIL (>1e-4) |
| SAC line: Txz | 2.114439e-01 | 1.993355e-01 | FAIL (>1e-4) |
| SAC line: Tzz | 1.480861e-01 | 1.664671e-01 | FAIL (>1e-4) |
| SAC line: Vx | 1.785147e-01 | 1.762116e-01 | FAIL (>1e-4) |
| SAC line: Vz | 1.914215e-01 | 1.747682e-01 | FAIL (>1e-4) |

## p2_acoustic_code_loc_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_code_loc_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_code_loc_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.P.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac', 'event_p2.line_x_1.no1.P.sac', 'event_p2.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_code_loc_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_code_loc_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_code_loc_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.P.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac', 'event_p2d.line_x_1.no1.P.sac', 'event_p2d.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_code_loc_ablexp_discrete_force

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_code_loc_ablexp_discrete_force`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_code_loc_ablexp_discrete_force`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2fd.line_x_1.no0.P.sac', 'event_p2fd.line_x_1.no0.Vx.sac', 'event_p2fd.line_x_1.no0.Vz.sac', 'event_p2fd.line_x_1.no1.P.sac', 'event_p2fd.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_code_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_code_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_code_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.P.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac', 'event_p2.line_x_1.no1.P.sac', 'event_p2.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_code_loc_cfspml_analytic_force

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_code_loc_cfspml_analytic_force`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_code_loc_cfspml_analytic_force`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2f.line_x_1.no0.P.sac', 'event_p2f.line_x_1.no0.Vx.sac', 'event_p2f.line_x_1.no0.Vz.sac', 'event_p2f.line_x_1.no1.P.sac', 'event_p2f.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_code_loc_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_code_loc_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_code_loc_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.P.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac', 'event_p2d.line_x_1.no1.P.sac', 'event_p2d.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_grid_ari_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_grid_ari_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_grid_ari_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.P.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac', 'event_p2d.line_x_1.no1.P.sac', 'event_p2d.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_grid_ari_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_grid_ari_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_grid_ari_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.P.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac', 'event_p2.line_x_1.no1.P.sac', 'event_p2.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_grid_har_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_grid_har_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_grid_har_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.P.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac', 'event_p2.line_x_1.no1.P.sac', 'event_p2.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_grid_har_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_grid_har_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_grid_har_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.P.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac', 'event_p2d.line_x_1.no1.P.sac', 'event_p2d.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_grid_loc_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_grid_loc_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_grid_loc_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.P.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac', 'event_p2d.line_x_1.no1.P.sac', 'event_p2d.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_grid_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_grid_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_grid_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.P.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac', 'event_p2.line_x_1.no1.P.sac', 'event_p2.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_import_loc_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_import_loc_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_import_loc_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.P.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac', 'event_p2.line_x_1.no1.P.sac', 'event_p2.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_import_loc_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_import_loc_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_import_loc_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.P.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac', 'event_p2d.line_x_1.no1.P.sac', 'event_p2d.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_import_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_import_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_import_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.P.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac', 'event_p2.line_x_1.no1.P.sac', 'event_p2.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_import_loc_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_import_loc_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_import_loc_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.P.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac', 'event_p2d.line_x_1.no1.P.sac', 'event_p2d.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_layer_ari_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_layer_ari_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_layer_ari_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.P.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac', 'event_p2d.line_x_1.no1.P.sac', 'event_p2d.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_layer_ari_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_layer_ari_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_layer_ari_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.P.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac', 'event_p2.line_x_1.no1.P.sac', 'event_p2.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_layer_har_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_layer_har_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_layer_har_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.P.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac', 'event_p2.line_x_1.no1.P.sac', 'event_p2.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_layer_har_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_layer_har_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_layer_har_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.P.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac', 'event_p2d.line_x_1.no1.P.sac', 'event_p2d.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_layer_loc_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_layer_loc_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_layer_loc_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.P.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac', 'event_p2d.line_x_1.no1.P.sac', 'event_p2d.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_acoustic_layer_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_acoustic_layer_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_acoustic_layer_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.P.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac', 'event_p2.line_x_1.no1.P.sac', 'event_p2.line_x_1.no1.Vx.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_code_loc_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_code_loc_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_code_loc_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_code_loc_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_code_loc_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_code_loc_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_code_loc_ablexp_discrete_force

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_code_loc_ablexp_discrete_force`  
Candidate: `benchmark/gpu_baseline/p2_aniso_code_loc_ablexp_discrete_force`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2fd.line_x_1.no0.Txx.sac', 'event_p2fd.line_x_1.no0.Txz.sac', 'event_p2fd.line_x_1.no0.Tzz.sac', 'event_p2fd.line_x_1.no0.Vx.sac', 'event_p2fd.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_code_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_code_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_code_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_code_loc_cfspml_analytic_force

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_code_loc_cfspml_analytic_force`  
Candidate: `benchmark/gpu_baseline/p2_aniso_code_loc_cfspml_analytic_force`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2f.line_x_1.no0.Txx.sac', 'event_p2f.line_x_1.no0.Txz.sac', 'event_p2f.line_x_1.no0.Tzz.sac', 'event_p2f.line_x_1.no0.Vx.sac', 'event_p2f.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_code_loc_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_code_loc_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_code_loc_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_cij_ari_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_cij_ari_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_cij_ari_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_cij_har_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_cij_har_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_cij_har_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_cij_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_cij_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_cij_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_iso_ari_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_iso_ari_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_iso_ari_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_iso_har_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_iso_har_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_iso_har_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_iso_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_iso_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_iso_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_iso_tti_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_iso_tti_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_iso_tti_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_tti_bond_ari_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_tti_bond_ari_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_tti_bond_ari_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_tti_bond_har_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_tti_bond_har_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_tti_bond_har_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_tti_bond_loc_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_tti_bond_loc_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_tti_bond_loc_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_tti_thomsen_ari_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_tti_thomsen_ari_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_tti_thomsen_ari_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_tti_thomsen_har_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_tti_thomsen_har_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_tti_thomsen_har_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_tti_thomsen_loc_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_tti_thomsen_loc_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_tti_thomsen_loc_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_vti_ari_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_vti_ari_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_vti_ari_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_vti_har_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_vti_har_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_vti_har_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_grid_vti_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_grid_vti_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_grid_vti_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_import_loc_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_import_loc_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_import_loc_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_import_loc_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_import_loc_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_import_loc_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_import_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_import_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_import_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_import_loc_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_import_loc_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_import_loc_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_cij_ari_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_cij_ari_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_cij_ari_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_cij_har_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_cij_har_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_cij_har_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_cij_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_cij_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_cij_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_iso_ari_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_iso_ari_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_iso_ari_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_iso_har_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_iso_har_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_iso_har_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_iso_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_iso_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_iso_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_iso_tti_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_iso_tti_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_iso_tti_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_tti_bond_ari_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_tti_bond_ari_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_tti_bond_ari_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_tti_bond_har_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_tti_bond_har_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_tti_bond_har_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_tti_bond_loc_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_tti_bond_loc_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_tti_bond_loc_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_tti_thomsen_ari_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_tti_thomsen_ari_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_tti_thomsen_ari_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_tti_thomsen_har_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_tti_thomsen_har_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_tti_thomsen_har_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_tti_thomsen_loc_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_tti_thomsen_loc_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_tti_thomsen_loc_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_vti_ari_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_vti_ari_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_vti_ari_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_vti_har_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_vti_har_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_vti_har_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_vti_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_vti_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_vti_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_aniso_layer_vti_tti_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_aniso_layer_vti_tti_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_aniso_layer_vti_tti_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_code_loc_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_code_loc_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_code_loc_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_code_loc_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_code_loc_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_code_loc_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_code_loc_ablexp_discrete_force

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_code_loc_ablexp_discrete_force`  
Candidate: `benchmark/gpu_baseline/p2_vti_code_loc_ablexp_discrete_force`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2fd.line_x_1.no0.Txx.sac', 'event_p2fd.line_x_1.no0.Txz.sac', 'event_p2fd.line_x_1.no0.Tzz.sac', 'event_p2fd.line_x_1.no0.Vx.sac', 'event_p2fd.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_code_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_code_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_code_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_code_loc_cfspml_analytic_force

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_code_loc_cfspml_analytic_force`  
Candidate: `benchmark/gpu_baseline/p2_vti_code_loc_cfspml_analytic_force`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2f.line_x_1.no0.Txx.sac', 'event_p2f.line_x_1.no0.Txz.sac', 'event_p2f.line_x_1.no0.Tzz.sac', 'event_p2f.line_x_1.no0.Vx.sac', 'event_p2f.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_code_loc_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_code_loc_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_code_loc_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_grid_cij_ari_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_grid_cij_ari_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_grid_cij_ari_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_grid_cij_har_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_grid_cij_har_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_grid_cij_har_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_grid_cij_loc_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_grid_cij_loc_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_grid_cij_loc_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_grid_prem_ari_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_grid_prem_ari_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_grid_prem_ari_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_grid_prem_har_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_grid_prem_har_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_grid_prem_har_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_grid_prem_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_grid_prem_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_grid_prem_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_grid_thomsen_ari_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_grid_thomsen_ari_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_grid_thomsen_ari_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_grid_thomsen_har_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_grid_thomsen_har_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_grid_thomsen_har_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_grid_thomsen_loc_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_grid_thomsen_loc_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_grid_thomsen_loc_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_import_loc_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_import_loc_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_import_loc_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_import_loc_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_import_loc_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_import_loc_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_import_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_import_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_import_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_import_loc_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_import_loc_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_import_loc_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_layer_cij_ari_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_layer_cij_ari_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_layer_cij_ari_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_layer_cij_har_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_layer_cij_har_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_layer_cij_har_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_layer_cij_loc_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_layer_cij_loc_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_layer_cij_loc_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_layer_prem_ari_cfspml_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_layer_prem_ari_cfspml_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_layer_prem_ari_cfspml_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_layer_prem_har_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_layer_prem_har_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_layer_prem_har_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_layer_prem_loc_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_layer_prem_loc_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_layer_prem_loc_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_layer_thomsen_ari_ablexp_discrete

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_layer_thomsen_ari_ablexp_discrete`  
Candidate: `benchmark/gpu_baseline/p2_vti_layer_thomsen_ari_ablexp_discrete`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2d.line_x_1.no0.Txx.sac', 'event_p2d.line_x_1.no0.Txz.sac', 'event_p2d.line_x_1.no0.Tzz.sac', 'event_p2d.line_x_1.no0.Vx.sac', 'event_p2d.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_layer_thomsen_har_cfspml_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_layer_thomsen_har_cfspml_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_layer_thomsen_har_cfspml_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

## p2_vti_layer_thomsen_loc_ablexp_analytic

Reference: `/data/lihl/code/CGFD2D-elastic/benchmark/output/p2_vti_layer_thomsen_loc_ablexp_analytic`  
Candidate: `benchmark/gpu_baseline/p2_vti_layer_thomsen_loc_ablexp_analytic`

- Overall: **FAIL**; worst `max_abs/max|ref|` = 0.000000e+00; worst `rel_L2` = 0.000000e+00; structural check (dims/vars/attrs/file sets/SAC headers): FAIL (file set differs: missing=[] extra=['coord_px0_pz0.nc', 'media_px0_pz0.nc', 'metric_px0_pz0.nc', 'volume.nc']; SAC file set differs: missing=[] extra=['event_p2.line_x_1.no0.Txx.sac', 'event_p2.line_x_1.no0.Txz.sac', 'event_p2.line_x_1.no0.Tzz.sac', 'event_p2.line_x_1.no0.Vx.sac', 'event_p2.line_x_1.no0.Vz.sac']); SAC header-difference files: 0

| Component | max_abs/max|ref| | rel_L2 | Result |
|---|---|---|---|

