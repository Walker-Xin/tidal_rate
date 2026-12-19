# Periodic convergence and rules check

Space: production grid of `configs/grid_rules.toml` (dipole: its dipole grid). N is the production step count for each case (pair N/2). Estimates use the production safety factors. Reference errors use extrapolated finer solutions. All errors relative.

| case | quantity | N | value | order (time) | est time | act time | est space | act space | covers | est total | meets 1e-3 | unknowns | s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| kerr_capture R0=1e-05 q=1 Lambda=0.0 | total | 256 | 0.156668 | 1.00 | 4.8e-04 | 1.2e-04 | 2.4e-05 | 1.3e-05 | True | 5.0e-04 | True | 76288 | 2.8 |
| kerr_capture R0=1e-05 q=1 Lambda=0.0 | ratio | 256 | 1.10712 | 1.00 | 2.5e-04 | 6.4e-05 | 4.5e-06 | 3.6e-06 | True | 2.6e-04 | True | 76288 | 2.8 |
| kerr_capture R0=1e-05 q=1 Lambda=1.0 | total | 256 | 0.158888 | 1.00 | 4.4e-04 | 1.1e-04 | 2.6e-05 | 1.4e-05 | True | 4.7e-04 | True | 76288 | 10.7 |
| kerr_capture R0=1e-05 q=1 Lambda=1.0 | ratio | 256 | 1.7984 | 1.00 | 4.8e-04 | 1.2e-04 | 5.9e-05 | 3.1e-05 | True | 5.4e-04 | True | 76288 | 10.7 |
| kerr_capture R0=1e-05 q=1 Lambda=inf | total | 2048 | 0.160086 | 1.00 | 4.9e-05 | 1.2e-05 | 2.5e-05 | 1.4e-05 | True | 7.4e-05 | True | 298 | 0.1 |
| kerr_capture R0=1e-05 q=1 Lambda=inf | ratio | 2048 | 2.31477 | 1.00 | 1.3e-04 | 3.2e-05 | 8.7e-05 | 4.3e-05 | True | 2.1e-04 | True | 298 | 0.1 |
| kerr_capture R0=1e-05 q=0.01 Lambda=1.0 | total | 256 | 0.172503 | 1.00 | 2.6e-05 | 6.5e-06 | 1.9e-06 | 9.7e-07 | True | 2.8e-05 | True | 184576 | 31.2 |
| kerr_capture R0=1e-05 q=0.01 Lambda=1.0 | ratio | 256 | 1.38553 | 1.00 | 5.8e-05 | 1.5e-05 | 2.2e-05 | 1.1e-05 | True | 8.0e-05 | True | 184576 | 31.2 |
| kerr_capture R0=1e-05 q=100 Lambda=1.0 | total | 256 | 0.0185096 | 1.00 | 2.3e-04 | 5.8e-05 | 1.6e-06 | 7.7e-07 | True | 2.4e-04 | True | 76288 | 10.0 |
| kerr_capture R0=1e-05 q=100 Lambda=1.0 | ratio | 256 | 1.93039 | 1.01 | 5.8e-07 | 1.4e-07 | 3.7e-08 | 1.6e-08 | True | 6.1e-07 | True | 76288 | 10.0 |
| hills_8e7 R0=1e-06 q=0.01 Lambda=1.0 | total | 256 | 0.143888 | 1.00 | 2.2e-05 | 5.4e-06 | 1.4e-06 | 7.0e-07 | True | 2.3e-05 | True | 189440 | 31.0 |
| hills_8e7 R0=1e-06 q=0.01 Lambda=1.0 | ratio | 256 | 1.25625 | 1.00 | 3.8e-05 | 9.4e-06 | 1.8e-05 | 9.0e-06 | True | 5.6e-05 | True | 189440 | 31.0 |
| hills_8e7 R0=1e-06 q=0.01 Lambda=1.0 | np_fraction | 256 | 0.366728 | 1.00 | 7.2e-04 | 1.8e-04 | 2.5e-05 | 1.2e-05 | True | 7.4e-04 | True | 189440 | 31.0 |
| hills_8e7 R0=1e-06 q=0.01 Lambda=inf | total | 2048 | 0.146307 | 1.00 | 1.2e-06 | 3.1e-07 | 7.5e-07 | 3.8e-07 | True | 2.0e-06 | True | 740 | 0.2 |
| hills_8e7 R0=1e-06 q=0.01 Lambda=inf | ratio | 2048 | 40.7147 | 1.00 | 5.6e-04 | 1.4e-04 | 3.1e-04 | 1.5e-04 | True | 8.6e-04 | True | 740 | 0.2 |
| hills_8e7 R0=1e-06 q=0.01 Lambda=inf | np_fraction | 2048 | 0.0195109 | 1.00 | 3.0e-04 | 7.4e-05 | 1.8e-04 | 8.8e-05 | True | 4.7e-04 | True | 740 | 0.2 |
| hills_8e7 R0=1e-06 q=1 Lambda=1.0 | total | 256 | 0.134286 | 1.00 | 3.8e-04 | 9.4e-05 | 2.1e-05 | 1.1e-05 | True | 4.0e-04 | True | 80896 | 11.4 |
| hills_8e7 R0=1e-06 q=1 Lambda=1.0 | ratio | 256 | 1.4725 | 1.00 | 2.8e-04 | 7.1e-05 | 4.0e-05 | 2.1e-05 | True | 3.2e-04 | True | 80896 | 11.4 |
| hills_8e7 R0=1e-06 q=1 Lambda=1.0 | np_fraction | 256 | 0.101545 | 1.00 | 1.2e-03 | 3.1e-04 | 5.2e-05 | 2.6e-05 | True | 1.3e-03 | False | 80896 | 11.4 |
| hills_8e7 R0=1e-06 q=1 Lambda=inf | total | 2048 | 0.13471 | 1.00 | 4.4e-05 | 1.1e-05 | 2.1e-05 | 1.1e-05 | True | 6.5e-05 | True | 316 | 0.1 |
| hills_8e7 R0=1e-06 q=1 Lambda=inf | ratio | 2048 | 1.77109 | 1.00 | 1.0e-04 | 2.6e-05 | 6.0e-05 | 3.0e-05 | True | 1.6e-04 | True | 316 | 0.1 |
| hills_8e7 R0=1e-06 q=1 Lambda=inf | np_fraction | 2048 | 0.0877559 | 1.00 | 4.7e-05 | 1.2e-05 | 5.1e-05 | 2.6e-05 | True | 9.8e-05 | True | 316 | 0.1 |
| island_5.7e8 R0=1e-06 q=0.01 Lambda=1.0 | total | 256 | 0.14392 | 1.00 | 2.2e-05 | 5.4e-06 | 1.5e-06 | 8.0e-07 | True | 2.3e-05 | True | 189184 | 31.0 |
| island_5.7e8 R0=1e-06 q=0.01 Lambda=1.0 | ratio | 256 | 1.38552 | 1.00 | 5.8e-05 | 1.5e-05 | 2.3e-05 | 1.1e-05 | True | 8.1e-05 | True | 189184 | 31.0 |
| island_5.7e8 R0=1e-06 q=0.01 Lambda=1.0 | np_fraction | 256 | 6.2553e-05 | 1.00 | 8.8e-05 | 2.2e-05 | 3.6e-04 | 4.2e-05 | True | 4.5e-04 | True | 189184 | 31.0 |
| deep_8e7 R0=0.02 q=1e-06 Lambda=1.0 | total | 256 | 0.511356 | 0.94 | 6.5e-07 | 2.4e-07 | 9.5e-04 | 1.6e-04 | True | 9.5e-04 | True | 260352 | 42.8 |
| deep_8e7 R0=0.02 q=1e-06 Lambda=1.0 | ratio | 256 | 1.25509 | 3.26 | 1.5e-07 | 1.7e-08 | 5.2e-04 | 1.3e-04 | True | 5.2e-04 | True | 260352 | 42.8 |
| deep_8e7 R0=0.02 q=1e-06 Lambda=1.0 | np_fraction | 256 | 0.632434 | 1.00 | 2.6e-05 | 6.3e-06 | 1.0e-02 | 6.8e-03 | True | 1.0e-02 | False | 260352 | 42.8 |
| deep_8e7 R0=0.02 q=1e-08 Lambda=1.0 | total | 256 | 0.511578 | 2.67 | 3.1e-06 | 1.2e-05 | 1.7e-03 | 4.2e-04 | False | 1.7e-03 | False | 260352 | 27.2 |
| deep_8e7 R0=0.02 q=1e-08 Lambda=1.0 | ratio | 256 | 1.25554 | -0.06 | 2.5e-06 | 5.6e-07 | 2.6e-03 | 9.8e-04 | True | 2.6e-03 | False | 260352 | 27.2 |
| deep_8e7 R0=0.02 q=1e-08 Lambda=1.0 | np_fraction | 256 | 0.666714 | 2.55 | 2.5e-06 | 1.0e-05 | 1.2e-02 | 9.1e-03 | False | 1.2e-02 | False | 260352 | 27.2 |
| dipole q=0.0001 Lambda=0.0 | A_phase | 2048 | 0.0726289 | 1.03 | 1.4e-06 | 3.6e-07 | 2.6e-04 | 1.3e-04 | True | 2.6e-04 | True | 1924 | 9.3 |
| dipole q=0.0001 Lambda=0.0 | F_phase | 2048 | 0.144678 | 1.34 | 2.6e-07 | 5.7e-08 | 1.9e-09 | 1.9e-10 | True | 2.7e-07 | True | 1924 | 9.3 |
| dipole q=0.001 Lambda=0.0 | A_phase | 2048 | 0.073198 | 1.00 | 4.9e-06 | 1.2e-06 | 2.5e-05 | 1.3e-05 | True | 3.0e-05 | True | 1924 | 9.3 |
| dipole q=0.001 Lambda=0.0 | F_phase | 2048 | 0.144491 | 1.01 | 8.3e-07 | 2.1e-07 | 1.6e-09 | 1.2e-09 | True | 8.3e-07 | True | 1924 | 9.3 |
| dipole q=0.01 Lambda=0.0 | A_phase | 2048 | 0.0750357 | 1.00 | 1.6e-05 | 4.0e-06 | 7.7e-06 | 3.8e-06 | True | 2.4e-05 | True | 1754 | 7.5 |
| dipole q=0.01 Lambda=0.0 | F_phase | 2048 | 0.143888 | 1.00 | 2.7e-06 | 6.8e-07 | 9.9e-09 | 4.0e-09 | True | 2.7e-06 | True | 1754 | 7.5 |
| dipole q=0.1 Lambda=0.0 | A_phase | 2048 | 0.0815908 | 1.00 | 5.7e-05 | 1.4e-05 | 4.6e-06 | 2.3e-06 | True | 6.2e-05 | True | 1472 | 6.5 |
| dipole q=0.1 Lambda=0.0 | F_phase | 2048 | 0.141896 | 1.00 | 9.3e-06 | 2.3e-06 | 8.3e-08 | 4.2e-08 | True | 9.4e-06 | True | 1472 | 6.5 |
| dipole q=1 Lambda=0.0 | A_phase | 2048 | 0.116745 | 1.00 | 3.4e-04 | 8.4e-05 | 9.3e-07 | 5.2e-07 | True | 3.4e-04 | True | 1188 | 5.4 |
| dipole q=1 Lambda=0.0 | F_phase | 2048 | 0.134299 | 1.00 | 4.7e-05 | 1.2e-05 | 8.2e-07 | 4.2e-07 | True | 4.8e-05 | True | 1188 | 5.4 |
| dipole q=10 Lambda=0.0 | A_phase | 2048 | 0.450716 | 1.00 | 6.3e-05 | 1.6e-05 | 3.4e-07 | 1.7e-07 | True | 6.4e-05 | True | 1188 | 6.4 |
| dipole q=10 Lambda=0.0 | F_phase | 2048 | 0.0888385 | 1.00 | 1.2e-04 | 2.9e-05 | 4.0e-07 | 2.0e-07 | True | 1.2e-04 | True | 1188 | 6.4 |
| dipole q=30 Lambda=0.0 | A_phase | 2048 | 0.723888 | 1.00 | 6.5e-05 | 1.6e-05 | 8.5e-08 | 4.1e-08 | True | 6.5e-05 | True | 1188 | 6.7 |
| dipole q=30 Lambda=0.0 | F_phase | 2048 | 0.0481745 | 1.00 | 7.2e-05 | 1.8e-05 | 8.0e-08 | 3.8e-08 | True | 7.2e-05 | True | 1188 | 6.7 |
| dipole q=100 Lambda=0.0 | A_phase | 2048 | 0.906362 | 1.00 | 2.8e-05 | 7.0e-06 | 7.4e-08 | 3.8e-08 | True | 2.8e-05 | True | 1188 | 36.4 |
| dipole q=100 Lambda=0.0 | F_phase | 2048 | 0.0181243 | 1.00 | 2.9e-05 | 7.1e-06 | 7.8e-08 | 4.0e-08 | True | 2.9e-05 | True | 1188 | 36.4 |
| dipole q=10000 Lambda=0.0 | A_phase | 2048 | 0.999424 | 1.00 | 3.2e-07 | 8.0e-08 | 5.3e-09 | 2.7e-09 | True | 3.3e-07 | True | 1188 | 27.4 |
| dipole q=10000 Lambda=0.0 | F_phase | 2048 | 0.000199885 | 1.00 | 3.2e-07 | 8.0e-08 | 5.3e-09 | 2.7e-09 | True | 3.3e-07 | True | 1188 | 27.4 |
| dipole q=0.0001 Lambda=1.0 | A_phase | 2048 | 0.502006 | 1.03 | 1.7e-06 | 4.2e-07 | 2.7e-04 | 1.3e-04 | True | 2.7e-04 | True | 1924 | 9.3 |
| dipole q=0.0001 Lambda=1.0 | F_phase | 2048 | 0.144678 | 1.34 | 2.6e-07 | 5.7e-08 | 1.9e-09 | 1.9e-10 | True | 2.7e-07 | True | 1924 | 9.3 |
| dipole q=0.001 Lambda=1.0 | A_phase | 2048 | 0.506626 | 1.00 | 5.9e-06 | 1.5e-06 | 3.2e-05 | 1.6e-05 | True | 3.7e-05 | True | 1924 | 9.2 |
| dipole q=0.001 Lambda=1.0 | F_phase | 2048 | 0.144491 | 1.01 | 8.3e-07 | 2.1e-07 | 1.6e-09 | 1.2e-09 | True | 8.3e-07 | True | 1924 | 9.2 |
| dipole q=0.01 Lambda=1.0 | A_phase | 2048 | 0.521855 | 1.00 | 2.0e-05 | 5.1e-06 | 1.3e-05 | 6.5e-06 | True | 3.3e-05 | True | 1754 | 7.5 |
| dipole q=0.01 Lambda=1.0 | F_phase | 2048 | 0.143888 | 1.00 | 2.7e-06 | 6.8e-07 | 9.9e-09 | 4.0e-09 | True | 2.7e-06 | True | 1754 | 7.5 |
| dipole q=0.1 Lambda=1.0 | A_phase | 2048 | 0.580892 | 1.00 | 1.0e-04 | 2.5e-05 | 5.4e-06 | 2.7e-06 | True | 1.0e-04 | True | 1472 | 6.5 |
| dipole q=0.1 Lambda=1.0 | F_phase | 2048 | 0.141896 | 1.00 | 9.3e-06 | 2.3e-06 | 8.3e-08 | 4.2e-08 | True | 9.4e-06 | True | 1472 | 6.5 |
| dipole q=1 Lambda=1.0 | A_phase | 2048 | 0.884903 | 1.00 | 9.4e-05 | 2.4e-05 | 3.6e-06 | 1.9e-06 | True | 9.8e-05 | True | 1188 | 5.4 |
| dipole q=1 Lambda=1.0 | F_phase | 2048 | 0.134299 | 1.00 | 4.7e-05 | 1.2e-05 | 8.2e-07 | 4.2e-07 | True | 4.8e-05 | True | 1188 | 5.4 |
| dipole q=10 Lambda=1.0 | A_phase | 2048 | 0.997517 | 1.00 | 9.2e-06 | 2.3e-06 | 3.5e-07 | 1.7e-07 | True | 9.5e-06 | True | 1188 | 6.2 |
| dipole q=10 Lambda=1.0 | F_phase | 2048 | 0.0888385 | 1.00 | 1.2e-04 | 2.9e-05 | 4.0e-07 | 2.0e-07 | True | 1.2e-04 | True | 1188 | 6.2 |
| dipole q=30 Lambda=1.0 | A_phase | 2048 | 0.999705 | 1.00 | 1.2e-06 | 3.0e-07 | 5.1e-08 | 2.6e-08 | True | 1.3e-06 | True | 1188 | 6.2 |
| dipole q=30 Lambda=1.0 | F_phase | 2048 | 0.0481745 | 1.00 | 7.2e-05 | 1.8e-05 | 8.0e-08 | 3.8e-08 | True | 7.2e-05 | True | 1188 | 6.2 |
| dipole q=100 Lambda=1.0 | A_phase | 2048 | 0.999973 | 1.00 | 1.1e-07 | 2.9e-08 | 5.9e-10 | 2.1e-10 | True | 1.2e-07 | True | 1188 | 27.8 |
| dipole q=100 Lambda=1.0 | F_phase | 2048 | 0.0181243 | 1.00 | 2.9e-05 | 7.1e-06 | 7.8e-08 | 4.0e-08 | True | 2.9e-05 | True | 1188 | 27.8 |
| dipole q=10000 Lambda=1.0 | A_phase | 2048 | 1 | 1.00 | 1.2e-11 | 2.9e-12 | 1.0e-12 | 5.1e-13 | True | 1.3e-11 | True | 1188 | 6.5 |
| dipole q=10000 Lambda=1.0 | F_phase | 2048 | 0.000199885 | 1.00 | 3.2e-07 | 8.0e-08 | 5.3e-09 | 2.7e-09 | True | 3.3e-07 | True | 1188 | 6.5 |
