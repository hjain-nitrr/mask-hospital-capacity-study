# Mask campaigns and hospital capacity

Replication files for *When can a temporary mask campaign end in lasting disease elimination under limited hospital capacity? A four-compartment model*, by Himanshu Jain and Arvind Kumar Sinha.

The Italian Department of Civil Protection supplied the public aggregate surveillance data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [source repository](https://github.com/pcm-dpc/COVID-19), extraction dates, source hash, data dictionary, and exact 114-row extract are recorded under `italy/empirical/`. The two pre-window rows initialize occupancy. The other 112 rows supply daily new positives and occupancy in symptomatic wards and intensive care in two 2020 windows.

| Results | Underlying data |
| --- | --- |
| Equilibria and periodic orbits, Fig 1 | `dynamics/equilibria/` and `dynamics/hopf/` |
| Campaign outcomes, Fig 2 | `campaign/data/` and `campaign/checks/` |
| Observed duration transitions and solver checks, Fig 3 | `certificate/results/` |
| Primary forecast errors and fits, Table 1 and Fig 4 | `italy/empirical/validation_05/` |
| Cutoff, capacity, and reporting sensitivity, Fig 5 | `italy/rolling/` |
| Intervention schedules and sensitivity, Fig 6 | `italy/empirical/feasible_06/` and `italy/results/policy_sensitivity.csv` |

## Reproduce the analyses

Run from the directory containing this README. Use fresh output paths when rerunning. Dependencies are specified in `requirements.txt`. Results use counts or model days unless specified otherwise. Weekly intervention effort is dimensionless.

```sh
python -m pip install -r requirements.txt
python italy/empirical/validate_two_waves.py --output reruns/primary
python italy/empirical/rolling_validation.py --output reruns/rolling
python italy/empirical/feasible_control.py --fits reruns/primary/results.json --output reruns/weekly
python italy/empirical/policy_sensitivity.py --fits reruns/primary/results.json --bootstrap reruns/primary/bootstrap.csv --policies reruns/weekly/policies.json --output reruns/policy_sensitivity.csv
python italy/empirical/check_control_adjoint.py --fits reruns/primary/results.json --output reruns/adjoint_checks.json
python dynamics/theoretical_branches.py --config campaign/data/configuration.json --output reruns/equilibria
python dynamics/hopf_checks.py --config campaign/data/configuration.json --output reruns/hopf
python certificate/duration_study.py --config campaign/data/configuration.json --output reruns/certificate
python render_plos_results.py --previews reruns/figures_png --tiff reruns/figures_tiff --manuscript reruns/latex
python certificate/figure_and_checks.py --previews reruns/figures_png --tiff reruns/figures_tiff
```

The two figure commands use the archived results. The fitting scripts use fixed random seeds. Numerical results can differ slightly across platforms.

```matlab
addpath('campaign/code');
run_mask_pulse_study('reruns/campaign','pilot',false);
verify_pulse_study('reruns/campaign/study_inputs_and_results.mat','reruns/campaign_check');
```

The cutoff comparison is retrospective and its test dates overlap. Policy sensitivity applies fixed schedules to block-residual refits. The campaigns and local Hopf calculations use illustrative rates.
