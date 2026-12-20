# Time-Aligned GPU-vs-CPU Diagnostic (SAC)

Diagnostic only. GPU sample index i is compared with CPU sample index i-2 for i >= 2, matching the CUDA driver's pre-RK sampling and w_pre/w_end swap order. The official comparison in `COMPARISON.md` uses raw sample alignment.

| Case | Group/component | max_abs/max|ref| | rel_L2 |
|---|---|---|---|
| b01_cart_cfspml_analytic_code | station/Txx | 4.567328e-04 | 4.250162e-04 |
| b01_cart_cfspml_analytic_code | line/Txz | 1.607010e-02 | 6.689584e-03 |
| b02_cart_ablexp_analytic_code | station/Txx | 4.567328e-04 | 4.250162e-04 |
| b02_cart_ablexp_analytic_code | line/Txz | 1.607010e-02 | 6.692741e-03 |
| b03_import_cfspml_analytic_code | station/Txx | 4.563876e-04 | 4.351422e-04 |
| b03_import_cfspml_analytic_code | line/Txz | 6.209307e-03 | 1.600390e-03 |
| b04_import_ablexp_analytic_code | station/Txx | 4.563876e-04 | 4.351422e-04 |
| b04_import_ablexp_analytic_code | line/Txz | 6.209307e-03 | 1.600915e-03 |
| b05_cart_cfspml_discrete_code | station/Txx | 4.568107e-04 | 4.250202e-04 |
| b05_cart_cfspml_discrete_code | line/Txz | 1.605929e-02 | 6.689815e-03 |
| b06_cart_cfspml_analytic_import_media | station/Txx | 4.569368e-04 | 4.249687e-04 |
| b06_cart_cfspml_analytic_import_media | line/Txz | 1.603822e-02 | 6.689750e-03 |
| b07_cart_cfspml_analytic_layer_media | station/Txx | 4.567328e-04 | 4.250162e-04 |
| b07_cart_cfspml_analytic_layer_media | line/Txz | 1.607010e-02 | 6.689584e-03 |
| b08_cart_cfspml_analytic_grid_media | station/Txx | 4.567328e-04 | 4.250162e-04 |
| b08_cart_cfspml_analytic_grid_media | line/Txz | 1.607010e-02 | 6.689584e-03 |
| b09_import_ablexp_discrete_layer_media | station/Txx | 4.562562e-04 | 4.351541e-04 |
| b09_import_ablexp_discrete_layer_media | line/Txz | 6.206371e-03 | 1.601027e-03 |
