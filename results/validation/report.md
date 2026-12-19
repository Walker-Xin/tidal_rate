# Validation report

- [sink_convergence](sink_convergence/report.md)
- [grid_rules_check](grid_rules_check/check.md)
- [periodic_convergence](periodic_convergence/report.md)
- [energy_checks](energy_checks/report.md)

An estimate covers when it is at least the error against an extrapolated finer reference. Values that miss the accuracy target are reported with their estimates (`configs/grid_rules.toml`).

- grid_rules_check: estimate covers in 39/39 rows; target met in 29/39 (missed: deep_8e7 q=1e-06; deep_8e7 q=1e-08; deep_8e7 q=1e-10).
- periodic_convergence: space estimate covers in 67/67, time in 65/67, total in 67/67 rows; target met in 62/67 (missed: hills_8e7 R0=1e-06 q=1 Lambda=1.0; deep_8e7 R0=0.02 q=1e-06 Lambda=1.0; deep_8e7 R0=0.02 q=1e-08 Lambda=1.0).
