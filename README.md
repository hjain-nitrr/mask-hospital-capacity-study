# Bifurcation and budget-constrained optimal control of airborne disease transmission under limited hospital capacity

Himanshu Jain and Arvind Kumar Sinha

This branch accompanies the full-length analysis. All surveillance inputs, numerical outputs and replication scripts for the quantitative analyses are here. The abstract and tables use rounded values. No monetary cost or mask-adherence series was observed.

The Italian Department of Civil Protection supplied the public aggregate surveillance data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [source repository](https://github.com/pcm-dpc/COVID-19), extraction dates, source hash, data dictionary, and exact 114-row extract are recorded under `italy/empirical/`. The two pre-window rows initialize occupancy. The other 112 rows supply daily new positives and occupancy in symptomatic wards and intensive care in two 2020 windows.

| Manuscript | Source |
| --- | --- |
| Fig 1 | Balance equations drawn in extension/plots.py |
| Figs 2–3 | italy/empirical/validation_05 and italy/rolling |
| Figs 4–7 | legacy/ contains twelve original MATLAB vector panels. The private path in each EPS title was replaced with the file name. Original continuation grids and full settings are unavailable. These are qualitative illustrations only. Do not infer precise thresholds or global bifurcations from them. |
| Fig 8 | dynamics/equilibria and dynamics/hopf, including eigenvalue scans and 20 periodic orbit checks |
| Figs 9–10 | extension/mask_paths.csv and the reproduction number formula in extension/plots.py |
| Figs 11–12 | campaign/data and campaign/checks |
| Figs 13–14 | certificate/results and extension/run1/release.csv |
| Figs 15–16 | italy/empirical/feasible_06 and italy/results |
| Fig 17 and comparative costs | extension/run1/cost.csv, prices.csv, frontiers.csv |

## Reading the additional analyses

Use the archived results as inputs to the extension. The 36 optimized rows have a first-order gap normalized by baseline burden in checks.csv. Blank gaps denote preset schedules. The gap is the maximum decrease in the linearized normalized objective over that policy's convex feasible schedules. It checks first-order stationarity only. The comparison integrates the equations again in counts. Relative error is the larger of the two differences relative to the archived burden and exposures. The order of rows in policies.json and policy_sensitivity.csv comes from the published generation scripts.

For a 42-day schedule, U = 70 sum(u) is the number of days of a 10 percentage point reduction in transmission. V = 70 sum(v) is measured in thousands of added bed-days. A unit price ratio p prices V relative to U. Relative program cost is U + p V. All estimates describe fixed schedules. ACER and ICER are in normalized units per 1,000 infectious or hospitalized person-days averted, with no discounting or downstream costs. The frontier starts at no intervention. A final incremental ratio based on a very small difference should not guide decisions. In prices.csv the break-even ratio equates the two single-control average ratios. Numeric draws are paired block refits. transfer.csv reuses the same controls with 42-day fits across reporting fractions, capacity assumptions and the linear comparator. The latter has no bed input.

In release.csv switch_upper is a numerical upper bracket endpoint. original_time and sharper_time use 99% of the respective analytical bounds while the campaign remains active. The comparison uses continuous event detection and two solvers. Days are illustrative. These bounds are sufficient and generally conservative.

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
python italy/empirical/plot_control_trajectories.py --fits italy/empirical/validation_05/results.json --policies italy/empirical/feasible_06/policies.json --output reruns/paths
python extension/evaluate.py reruns/extension
python extension/plots.py reruns/article
```

The last three commands use the archived results. The current figures are numbered by extension/plots.py. The earlier standalone renderers use a different numbering system. For the original EPS panels, install epstopdf with Ghostscript and Poppler pdftoppm on PATH. Arial is used for new figures. The local author package also supplies converted PDFs. The original MATLAB campaign study uses the commands below. The fitting scripts use fixed random seeds. Numerical results can differ slightly across platforms.

```matlab
addpath('campaign/code');
run_mask_pulse_study('reruns/campaign','pilot',false);
verify_pulse_study('reruns/campaign/study_inputs_and_results.mat','reruns/campaign_check');
```

The cutoff comparison is retrospective and its test dates overlap. Policy sensitivity applies fixed schedules to block-residual refits. The campaigns and local Hopf calculations use illustrative rates.

## Provenance

The previous analysis remains accessible at 2fe2b77f8580d23bf39a6a3f18f60dff815d05fc. SHA256SUMS.txt covers the replication inputs, outputs and code tracked for this version. Use the exact file bytes (disable Git newline conversion or download the repository ZIP). The run manifest records the execution environment and input/output hashes of the additional comparisons. Computational assistance from OpenAI ChatGPT and Codex was used to develop and run analyses and plotting code. Interpretive responsibility remains with the authors.
