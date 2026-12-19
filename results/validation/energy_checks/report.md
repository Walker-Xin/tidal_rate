# Energy quadrature and truncation

Errors relative to the largest node count; Lambda = 0 exact slices and Lambda -> inf ODE.

| M_bh | Lambda | n | Gamma_tot | Gamma_np | nested est (np) | lost np outer | lost np inner | inner limit |
|---|---|---|---|---|---|---|---|---|
| 1e+07 | 0 | 25 | +1.8e-05 | +2.2e-05 | 8.3e-04 | 8.2e-06 | 1.5e-05 | weight_cutoff |
| 1e+07 | 0 | 49 | -1.4e-08 | -1.6e-08 | 2.2e-05 | 8.2e-06 | 1.5e-05 | weight_cutoff |
| 1e+07 | 0 | 97 | +0.0e+00 | +0.0e+00 | 1.6e-08 | 8.2e-06 | 1.5e-05 | weight_cutoff |
| 1e+07 | inf | 25 | +1.8e-05 | +2.2e-05 | 7.5e-04 | 8.2e-06 | 1.5e-05 | weight_cutoff |
| 1e+07 | inf | 49 | -1.4e-08 | -1.6e-08 | 2.2e-05 | 8.2e-06 | 1.5e-05 | weight_cutoff |
| 1e+07 | inf | 97 | +0.0e+00 | +0.0e+00 | 1.6e-08 | 8.2e-06 | 1.5e-05 | weight_cutoff |
| 8e+07 | 0 | 25 | +3.0e-05 | -1.9e-05 | 5.7e-03 | 4.5e-06 | 1.5e-05 | weight_cutoff |
| 8e+07 | 0 | 49 | -1.4e-08 | -1.1e-08 | 1.9e-05 | 4.5e-06 | 1.5e-05 | weight_cutoff |
| 8e+07 | 0 | 97 | +0.0e+00 | +0.0e+00 | 1.1e-08 | 4.5e-06 | 1.5e-05 | weight_cutoff |
| 8e+07 | inf | 25 | +3.0e-05 | +6.8e-05 | 1.3e-02 | 4.5e-06 | 1.5e-05 | weight_cutoff |
| 8e+07 | inf | 49 | -1.4e-08 | -1.2e-08 | 6.8e-05 | 4.5e-06 | 1.5e-05 | weight_cutoff |
| 8e+07 | inf | 97 | +0.0e+00 | +0.0e+00 | 1.2e-08 | 4.5e-06 | 1.5e-05 | weight_cutoff |
| 3e+08 | 0 | 25 | +4.6e-05 | -1.4e-05 | 7.3e-03 | 2.7e-06 | 1.5e-05 | weight_cutoff |
| 3e+08 | 0 | 49 | -1.1e-08 | -7.8e-09 | 1.4e-05 | 2.7e-06 | 1.5e-05 | weight_cutoff |
| 3e+08 | 0 | 97 | +0.0e+00 | +0.0e+00 | 7.8e-09 | 2.7e-06 | 1.5e-05 | weight_cutoff |
| 3e+08 | inf | 25 | +4.6e-05 | -3.0e-04 | 1.0e-02 | 2.7e-06 | 1.5e-05 | weight_cutoff |
| 3e+08 | inf | 49 | -1.1e-08 | -1.2e-07 | 3.0e-04 | 2.7e-06 | 1.5e-05 | weight_cutoff |
| 3e+08 | inf | 97 | +0.0e+00 | +0.0e+00 | 1.2e-07 | 2.7e-06 | 1.5e-05 | weight_cutoff |
| 5.6e+08 | 0 | 25 | +1.4e-04 | -1.2e-04 | 1.4e-02 | 1.6e-06 | 1.4e-05 | weight_cutoff |
| 5.6e+08 | 0 | 49 | -4.6e-09 | -1.9e-08 | 1.2e-04 | 1.6e-06 | 1.4e-05 | weight_cutoff |
| 5.6e+08 | 0 | 97 | +0.0e+00 | +0.0e+00 | 1.9e-08 | 1.6e-06 | 1.4e-05 | weight_cutoff |
| 5.6e+08 | inf | 25 | +1.4e-04 | +4.1e-04 | 2.9e-02 | 1.6e-06 | 1.4e-05 | weight_cutoff |
| 5.6e+08 | inf | 49 | -4.1e-09 | -1.2e-07 | 4.1e-04 | 1.6e-06 | 1.4e-05 | weight_cutoff |
| 5.6e+08 | inf | 97 | +0.0e+00 | +0.0e+00 | 1.2e-07 | 1.6e-06 | 1.4e-05 | weight_cutoff |
| 5.88e+08 | 0 | 25 | +2.9e-04 | +1.7e-04 | 5.3e-03 | 1.5e-06 | 1.1e-03 | rlc_max |
| 5.88e+08 | 0 | 49 | -7.6e-08 | -1.4e-08 | 1.7e-04 | 1.5e-06 | 1.1e-03 | rlc_max |
| 5.88e+08 | 0 | 97 | +0.0e+00 | +0.0e+00 | 1.4e-08 | 1.5e-06 | 1.1e-03 | rlc_max |
| 5.88e+08 | inf | 25 | +3.0e-04 | +3.0e-04 | 1.2e-02 | 1.5e-06 | 1.1e-03 | rlc_max |
| 5.88e+08 | inf | 49 | -7.6e-08 | -1.3e-07 | 3.0e-04 | 1.5e-06 | 1.1e-03 | rlc_max |
| 5.88e+08 | inf | 97 | +0.0e+00 | +0.0e+00 | 1.3e-07 | 1.5e-06 | 1.1e-03 | rlc_max |
