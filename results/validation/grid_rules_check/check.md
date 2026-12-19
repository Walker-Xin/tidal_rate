# Grid rules check

Rules: `configs/grid_rules.toml`.
Estimate = policy estimate from the production/half pair (relative for totals, ratios, fractions; absolute max for profiles). Actual = production error against the extrapolated one-level-finer reference.

| case | q | order | quantity | value | estimate | actual | covers | meets target | unknowns | s |
|---|---|---|---|---|---|---|---|---|---|---|
| kerr_capture | 0.0001 | 2 | total | 0.173612 | 6.90e-06 | 3.76e-07 | True | True | 275968 | 0.67 |
| kerr_capture | 0.0001 | 2 | ratio | 1.36761 | 6.44e-05 | 2.24e-05 | True | True | 275968 | 0.67 |
| kerr_capture | 0.0001 | 2 | profile | nan | 1.55e-03 | 9.74e-04 | True | True | 275968 | 0.67 |
| kerr_capture | 0.01 | 2 | total | 0.17223 | 2.23e-06 | 1.18e-06 | True | True | 184576 | 0.46 |
| kerr_capture | 0.01 | 2 | ratio | 1.39056 | 2.26e-05 | 1.12e-05 | True | True | 184576 | 0.46 |
| kerr_capture | 0.01 | 2 | profile | nan | 1.61e-04 | 9.36e-05 | True | True | 184576 | 0.46 |
| kerr_capture | 1 | 2 | total | 0.154528 | 3.20e-05 | 1.82e-05 | True | True | 76288 | 0.16 |
| kerr_capture | 1 | 2 | ratio | 1.77753 | 4.71e-05 | 3.05e-05 | True | True | 76288 | 0.16 |
| kerr_capture | 1 | 2 | profile | nan | 1.98e-04 | 9.89e-05 | True | True | 76288 | 0.16 |
| kerr_capture | 100 | 2 | total | 0.0178557 | 3.38e-06 | 1.86e-06 | True | True | 76288 | 0.16 |
| kerr_capture | 100 | 2 | ratio | 1.92835 | 1.05e-06 | 6.28e-07 | True | True | 76288 | 0.16 |
| kerr_capture | 100 | 2 | profile | nan | 2.25e-06 | 1.29e-06 | True | True | 76288 | 0.16 |
| kerr_capture | 10000 | 2 | total | 0.00019976 | 3.78e-08 | 2.08e-08 | True | True | 76288 | 0.16 |
| kerr_capture | 10000 | 2 | ratio | 1.93041 | 1.06e-08 | 6.33e-09 | True | True | 76288 | 0.16 |
| kerr_capture | 10000 | 2 | profile | nan | 2.25e-08 | 1.29e-08 | True | True | 76288 | 0.16 |
| hills_8e7 | 0.01 | 2 | total | 0.143698 | 1.66e-06 | 8.74e-07 | True | True | 189440 | 0.48 |
| hills_8e7 | 0.01 | 2 | ratio | 1.2592 | 1.78e-05 | 9.19e-06 | True | True | 189440 | 0.48 |
| hills_8e7 | 0.01 | 2 | np_fraction | 0.350576 | 4.69e-05 | 2.57e-05 | True | True | 189440 | 0.48 |
| hills_8e7 | 0.01 | 2 | profile | nan | 2.68e-04 | 1.40e-04 | True | True | 189440 | 0.48 |
| hills_8e7 | 1 | 2 | total | 0.131157 | 2.68e-05 | 1.52e-05 | True | True | 80896 | 0.18 |
| hills_8e7 | 1 | 2 | ratio | 1.46414 | 3.02e-05 | 2.07e-05 | True | True | 80896 | 0.18 |
| hills_8e7 | 1 | 2 | np_fraction | 0.107225 | 1.32e-04 | 7.47e-05 | True | True | 80896 | 0.18 |
| hills_8e7 | 1 | 2 | profile | nan | 1.68e-04 | 8.46e-05 | True | True | 80896 | 0.18 |
| island_5.7e8 | 0.01 | 2 | total | 0.14373 | 1.78e-06 | 9.66e-07 | True | True | 189184 | 0.47 |
| island_5.7e8 | 0.01 | 2 | ratio | 1.39055 | 2.38e-05 | 1.16e-05 | True | True | 189184 | 0.47 |
| island_5.7e8 | 0.01 | 2 | np_fraction | 6.28822e-05 | 4.52e-04 | 4.27e-05 | True | True | 189184 | 0.47 |
| island_5.7e8 | 0.01 | 2 | profile | nan | 6.94e-04 | 3.90e-04 | True | True | 189184 | 0.47 |
| deep_8e7 | 1e-06 | 1 | total | 0.511342 | 9.88e-04 | 1.82e-04 | True | True | 260352 | 0.71 |
| deep_8e7 | 1e-06 | 1 | ratio | 1.25511 | 5.60e-04 | 1.50e-04 | True | True | 260352 | 0.71 |
| deep_8e7 | 1e-06 | 1 | np_fraction | 0.631456 | 1.44e-02 | 3.84e-03 | True | False | 260352 | 0.71 |
| deep_8e7 | 1e-06 | 1 | profile | nan | 9.40e-02 | 2.52e-02 | True | False | 260352 | 0.71 |
| deep_8e7 | 1e-08 | 1 | total | 0.511578 | 1.67e-03 | 4.17e-04 | True | False | 260352 | 0.72 |
| deep_8e7 | 1e-08 | 1 | ratio | 1.25554 | 2.63e-03 | 9.73e-04 | True | False | 260352 | 0.72 |
| deep_8e7 | 1e-08 | 1 | np_fraction | 0.666714 | 1.24e-02 | 9.11e-03 | True | False | 260352 | 0.72 |
| deep_8e7 | 1e-08 | 1 | profile | nan | 2.93e-01 | 1.22e-01 | True | False | 260352 | 0.72 |
| deep_8e7 | 1e-10 | 1 | total | 0.511624 | 1.70e-03 | 4.22e-04 | True | False | 260352 | 0.69 |
| deep_8e7 | 1e-10 | 1 | ratio | 1.25567 | 2.86e-03 | 4.92e-04 | True | False | 260352 | 0.69 |
| deep_8e7 | 1e-10 | 1 | np_fraction | 0.667073 | 6.23e-02 | 2.97e-03 | True | False | 260352 | 0.69 |
| deep_8e7 | 1e-10 | 1 | profile | nan | 3.57e-01 | 1.75e-01 | True | False | 260352 | 0.69 |
