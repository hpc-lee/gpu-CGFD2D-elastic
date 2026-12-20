# GPU Baseline vs CPU Baseline Numerical Comparison

- Generated: 2026-12-20 16:17:17 UTC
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

