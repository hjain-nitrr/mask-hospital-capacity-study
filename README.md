# Bifurcation and budget-constrained optimal control of airborne disease transmission under limited hospital capacity

Himanshu Jain and Arvind Kumar Sinha

This branch accompanies the full-length analysis. All surveillance inputs, numerical outputs and replication scripts for the quantitative analyses are here. The abstract and tables use rounded values. No monetary cost or mask-adherence series was observed.

The Italian Department of Civil Protection supplied the public aggregate surveillance data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [source repository](https://github.com/pcm-dpc/COVID-19), extraction dates, source hash, data dictionary, and exact 114-row extract are recorded under `italy/empirical/`. The two pre-window rows initialize occupancy. The other 112 rows supply daily new positives and occupancy in symptomatic wards and intensive care in two 2020 windows.

| Manuscript | Source |
| --- | --- |
| Fig 1 | Balance equations drawn in continuation/figures.py |
| Figs 2–3 | italy/empirical/validation_05 and italy/rolling |
| Figs 4–8 | continuation/results and dynamics/hopf. Equilibria are obtained from the mass balance in dynamics/hopf_checks.py. |
| Figs 9–10 | extension/mask_paths.csv and the reproduction number formula in continuation/figures.py |
| Figs 11–12 | campaign/data and campaign/checks |
| Figs 13–14 | certificate/results and extension/run1/release.csv |
| Figs 15–16 | italy/empirical/feasible_06 and italy/results |
| Fig 17 and comparative costs | extension/run1/cost.csv, prices.csv, frontiers.csv |

## Bifurcation calculations

Run the Python commands below from the repository root with the versions in requirements.txt. The numerical work used Python 3.14.3. All rates for the illustrative dynamics come from campaign/data/configuration.json with kappa and effective transmission varied as specified. In dynamics/hopf_checks.py the argument named beta is the effective transmission coefficient m. For these diagrams beta in the manuscript equals m/0.77. The Italian fits are separate.

- continuation/isolate.py uses rational polynomial arithmetic for the numerator of the third Hurwitz determinant. The table roots.csv stores rational endpoints and numerical diagnostics. The column accepted checks the upper branch, a conjugate pair and the two other eigenvalues. For all-real spectra the reported real part belongs to the first eigenvalue returned. counts.csv gives turning points and counts for eight coefficients. Zero Iturn denotes a forward branch.
- continuation/compute.py solves a periodic boundary value problem. Branches 1 and 2 approach the same supercritical family from opposite ends. Branch 3 gives the single supercritical case. Branches 4 and 5 are locally subcritical. The two negative target flags on branch 4 request fixed R0 = 1.07. Each row of cycles.csv gives the amplitude above endemic I, period, extrema, largest nontrivial multiplier modulus rho, distance of the trivial multiplier from one, one-period return error, maximum sampled path difference and maximum normalized RMS residual. The corresponding branch files contain S and I in row order, in 201 equally spaced samples including both endpoints. The renderer interpolates along each individual orbit for display.
- continuation/validate.py independently refines the two cycles at R0 = 1.07 using RK45 and Newton shooting. shooting.csv contains peak states, periods, nontrivial multiplier moduli, residuals and equilibrium spectral abscissa. The 177 collocation results and 20 local shooting results are separate calculations, not a pooled sample. All fold locations for periodic orbits are approximate. No global continuation or homoclinic connection is claimed.
- continuation/local_check.py refines the first collocation point from each of the five Hopf points using RK45 and Newton shooting at fixed transmission. See local_check.csv. These five refinements are checks of existing collocation solutions. The earlier set of 20 accepted shooting orbits only covers the first four Hopf points.
- The new article renderer generates 17 numbered TIFFs, previews and each panel in EPS, PNG and TIFF. It does not read the older EPS panels. The archived manifest records inputs and outputs for the new numerical run. Compare numerical values with tolerances across platforms.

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
python continuation/run.py reruns/continuation
python continuation/local_check.py reruns/continuation
python continuation/figures.py reruns/article
```

The article renderer reads the archived results, including continuation/results. For plotting a fresh continuation run, change src in continuation/figures.py to the new output folder. Install Arial or provide a compatible font. The older extension/plots.py and legacy/ are retained solely for provenance. They do not produce the current figures. The original MATLAB campaign study uses the commands below. The fitting scripts use fixed random seeds. Numerical results can differ slightly across platforms.

```matlab
addpath('campaign/code');
run_mask_pulse_study('reruns/campaign','pilot',false);
verify_pulse_study('reruns/campaign/study_inputs_and_results.mat','reruns/campaign_check');
```

The cutoff comparison is retrospective and its test dates overlap. Policy sensitivity applies fixed schedules to block-residual refits. The campaigns and local Hopf calculations use illustrative rates.

## Provenance

The previous analysis remains accessible at 7e1ec5f6c2e31b70ae9b42d0e0a529af5245a90a. SHA256SUMS.txt covers the replication inputs, outputs and code tracked for this version. Use the exact file bytes (disable Git newline conversion or download the repository ZIP). The run manifest records the execution environment and input/output hashes of the additional comparisons. Computational assistance from OpenAI ChatGPT and Codex was used to develop and run analyses and plotting code. Interpretive responsibility remains with the authors.
