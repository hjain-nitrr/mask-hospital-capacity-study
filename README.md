# Bifurcation and budget-constrained optimal control of airborne disease transmission under limited hospital capacity

Himanshu Jain and Arvind Kumar Sinha

This branch accompanies the full-length analysis. All surveillance inputs, numerical outputs and replication scripts for the quantitative analyses are here. The abstract and tables use rounded values. No monetary cost or mask-adherence series was observed.

The Italian Department of Civil Protection supplied the public aggregate surveillance data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [source repository](https://github.com/pcm-dpc/COVID-19), extraction dates, source hash, data dictionary, and exact 114-row extract are recorded under `italy/empirical/`. The two pre-window rows initialize occupancy. The other 112 rows supply daily new positives and occupancy in symptomatic wards and intensive care in two 2020 windows.

| Manuscript | Source |
| --- | --- |
| Fig 1 | Balance equations drawn in continuation/figures.py |
| Figs 2–3 | italy/empirical/validation_05 and italy/rolling |
| Figs 4–8 | matcont/results/plot_data.mat, MatCont runs and MATLAB plotting code. Independent calculations in continuation/results and dynamics/hopf. |
| Figs 9–10 | extension/mask_paths.csv and the reproduction number formula in continuation/figures.py |
| Figs 11–12 | campaign/data and campaign/checks |
| Figs 13–14 | certificate/results and extension/run1/release.csv |
| Figs 15–16 | italy/empirical/feasible_06 and italy/results |
| Fig 17 and comparative costs | extension/run1/prices.csv for Fig 17. revision/results/cost.csv and revision/results/frontier.csv for the expanded comparisons |

## Revised empirical and economic analysis

See [revision/README.md](revision/README.md) for the additional 2021 extract, fitting diagnostics, mortality scenarios, execution commands and checks. The 114 original daily records and 57 additional daily records include one initialization day for each interval. The 2020 runs remain available for reproducibility. Use revision/results/frontier.csv with comparison equal to expanded for the manuscript's incremental results. The earlier restricted set in extension/run1/frontiers.csv omits the early and uniform schedules.

## MatCont diagrams in Figs 4–8

The five bifurcation figures use MatCont 7.6 in MATLAB R2024b Update 10. Install MatCont separately with its compiled limit-cycle routines. See Dhooge et al. [Mathematical and Computer Modelling of Dynamical Systems 14, 147–175](https://doi.org/10.1080/13873950701742754). Run from this repository root. Replace the example MatCont path with the absolute path to the folder containing init.m. Use a fresh MATLAB session.

```matlab
base = pwd;
src = fullfile(base,'matcont');
addpath(src);
mc = fullfile(base,'MatCont7p6');
raw = fullfile(base,'reruns','raw');
data = fullfile(base,'reruns','derived');
target = fullfile(base,'reruns','article');
mask_run(mc,raw,'ed12345');
mkdir(fullfile(raw,'fine'));
copyfile(fullfile(raw,'eq7.mat'),fullfile(raw,'fine','eq7.mat'));
mask_run(mc,fullfile(raw,'fine'),'fine4');
mask_extract(raw,data);
portrait_data(raw,data);
hom_run(mc,raw);
original_data(raw,data);
phase_sides(data);
mask_plot(data,target);
section_run(mc,raw,data);
phase_plot(data,target);
hom_extract(raw,fullfile(data,'hom_data'));
hom_plot(fullfile(data,'hom_data'),target);
```

For an exact replot of the archived numerical data, set base, src and target as above, add src to the MATLAB path, then set `data=fullfile(src,'results');` and run `mask_plot(data,target); phase_plot(data,target); hom_plot(fullfile(src,'hom_data'),target);`. The phase script also regenerates the MATLAB trajectory summaries in data. To preserve the exact bytes of the archived results, use a working copy of the results folder. This replot uses MATLAB and needs no new continuation run. From the repository root run `python matcont/assemble.py reruns/article` to assemble the TIFF figures and PNG previews. Run `python matcont/check.py` to compare the archived MatCont results against the independent results. Install the Python packages in requirements.txt and the Times New Roman font.

The model file uses R0 as active parameter and kappa as fixed parameter. The disease-free branch and endemic branch are followed separately. The first point of each periodic family is the Hopf predictor, excluded from cycle extrema and stability summaries. The plot uses the calculated Hopf point itself at zero amplitude. The runs starting from either end of the two-Hopf family overlap. Fig 5A joins the two sets of calculated points at R0 = 0.978. The two interpolated peaks agree within 0.00004 people there. For the remaining branches, endpoints away from a labelled bifurcation reflect the chosen continuation range.

The saved MAT file contains all equilibrium coordinates, mesh summaries, cycle extrema, periods, multiplier moduli and the S and I projections used in the figures. The equilibrium structures contain the coordinates in rows S, E, I, H and R0, along with spectral abscissae, turning point and Hopf indices. The five cycle structures follow the order of hopf.csv. The last column of hopf.csv divides the MatCont coefficient by the angular frequency to match the manuscript convention. In sections.csv, branches 4 and 5 are the two subcritical cases, while 6 repeats branch 4 at the higher resolution. The fixed R0 sections in Figs 6 and 7 were located by MatCont user functions. Fold estimates at 60 and 90 intervals are given in fold.csv. For Fig 8 the peak displacement is relative to the upper equilibrium interpolated along the MatCont branch. The square at the fold denotes a stability boundary and is excluded from the stable and unstable subsets.

The Python script continuation/figures.py renders the other figures. It skips Figs 4–8 so it cannot overwrite the MATLAB outputs.

## Figure conventions

The equilibrium branches in Figs 4–7 are blue when stable and red when unstable. The vertical lines in Fig 5A–B span the range of I, with shape-preserving interpolation between the MatCont samples for display. The same ranges are plotted at individual cycles in the insets of Figs 6A and 7A. Fig 6B uses red and blue for the two stability classes. The single colours in Fig 5C–F and Fig 7B identify families. Stability is reported only where multipliers were checked.

The two arrays portrait4.mat and portrait5.mat contain S and I for the 116 and 67 periodic solutions in the original runs (predictors excluded). original_data.m extracts additional segments of the existing long runs from hom_run.m. range3.mat extends Fig 5B with indices 61 through 115. range5.mat extends Fig 7A–B with indices 54 through 168. The extrema use the local collocation polynomials. No new continuation or sensitivity estimates are included in the earlier counts. The two starting states in Fig 7E are identified by red (660) and blue (840). Both trajectories in Fig 7F are blue. Black curves in Fig 6C–D and Fig 7E denote computed periodic orbits.

In Fig 6C–D, phase_sides.m uses the equilibrium and the smaller cycle at its maximum I in continuation/results/shooting.csv. The displacements from equilibrium are multiplied by 0.94 and 1.06. Both initial states are followed for 12000 model days. sides.csv gives each initial condition and the minimum and maximum of I during the final 1000 days. sides1.mat and sides2.mat retain the plotted trajectories up to days 6000 and 6700 respectively at quarter-day intervals. The red inner trajectory in D is the blue trajectory in C. Run `python matcont/check_sides.py` to check the plotted projections, the late extrema and the long-cycle indices. Use `mask_plot(data,target,true); phase_plot(data,target);` to regenerate only the twelve panels corresponding to the old artwork. Files in legacy preserve the historical figures and are not used as numerical inputs.

## Homoclinic bifurcations in Fig 5C–F

The new calculations use the same constants as Figs 4–8. Starting at the Hopf points in eq6.mat and eq8.mat, long_cycles.m extends the periodic families with 60 intervals, four collocation points per interval and adaptive meshes. The labels 3 and 5 identify kappa = 0.00180 and 0.01000. In hom_data/cycles3.csv and cycles5.csv the predictor is excluded. Periods are in model days. No new Floquet classifications are assigned in the long-period extensions. These runs are separate from the 177 SciPy periodic solutions.

hom_run.m calls hom_correct.m. MatCont 7.6 init_LC_Hom cuts a long cycle near the saddle. A Newton iteration uses MatCont's homoclinic residual and Jacobian, fixes kappa by deleting its correction column and solves for R0, the orbit, the equilibrium, endpoint distances and subspace variables. The time interval is fixed within a solve. An integral phase condition fixes the time shift. This is a fixed-kappa solution of MatCont's Hom equations. No two-parameter Hom curve is inferred. If a different solver build changes the continuation point sequence, inspect the seed periods and saddle proximity before reusing indices.

The hom_data files hom3_1.mat through hom5_3.mat have suffix 1 for the shorter interval, 2 for the longer one and 3 for the refined mesh on the longer interval. Each includes t (model days), orbit (rows S,E,I,H), saddle, R (R0), k (kappa), eigvals, duration, ix (cycle index), nmesh, res (infinity norm) and proj (endpoint projection errors). refinement.csv tabulates all six calculations. From 80 to 140 intervals both estimates change by less than 1e-9. The numerical estimates are 0.980097 and 0.951868. The corresponding lower endemic equilibria have I = 0.814876 and 0.093486.

Run `python matcont/hom_verify.py matcont/hom_data reruns/hom_check` after installing requirements.txt. The solver uses the independent model in dynamics/hopf_checks.py and initializes two arcs from the refined MatCont orbit, adding 500 model days to each end. It recomputes the lower equilibrium and its right and left unstable eigenvectors at each R0. The initial displacement is parallel to the right vector and the final displacement is orthogonal to the left vector. At an outgoing maximum of I, E, I and H agree between the arcs. The remaining signed gap in S reverses sign at offsets of +/- 1e-6 from each estimate. hom_results/matching.csv gives all six solutions. d_start and d_end are Euclidean distances from the same saddle. max_RMS is the largest relative collocation residual in SciPy and max_BC is the maximum absolute boundary residual. See hom_contract.json and hom_results/manifest.json for the numerical checks. These are finite-interval tests, without a proof of existence, global completeness or long-period stability. The legacy plot at kappa = 0.00157 is inconsistent with the common parameter set. No Italian rates enter this calculation.

## Added phase portraits in Fig 7E and F

The extra section of the unstable cycle at R0 = 0.75 uses mask_section.m with the same equations and a single new MatCont user function. The mesh coordinates z, period T, maximum nontrivial multiplier modulus rho and error in the neutral multiplier are in section075.mat. The two starting states for the MATLAB ode45 trajectories are (660,12,35,94) and (840,12,35,94). These are illustrative choices and have different total populations. The plots use a quarter-day sampling interval to day 3000. In phase11.csv, phase12.csv, phase21.csv and phase22.csv the first digit selects R0 (0.75 or 1.12), the second selects the starting state in the order given, and the three columns give day, S and I at two-day intervals. The trajectories are projections of four-dimensional solutions.

phase_summary.csv gives the equilibria and individual final states. certificate.csv checks the sufficient condition for the disease-free outcome at day 600 for the second trajectory at R0 = 0.75. In this example the parameters remain fixed, so the sufficient bound can be applied at any observation time. Run `python matcont/check_phase.py` for an independent one-period return and Floquet calculation and comparison of all four trajectories against DOP853.

## Independent bifurcation calculations

Run the Python commands below from the repository root with the versions in requirements.txt. The numerical work used Python 3.14.3. All rates for the illustrative dynamics come from campaign/data/configuration.json with kappa and effective transmission varied as specified. In dynamics/hopf_checks.py the argument named beta is the effective transmission coefficient m. For these diagrams beta in the manuscript equals m/0.77. The Italian fits are separate.

- continuation/isolate.py uses rational polynomial arithmetic for the numerator of the third Hurwitz determinant. The table roots.csv stores rational endpoints and numerical diagnostics. The column accepted checks the upper branch, a conjugate pair and the two other eigenvalues. For all-real spectra the reported real part belongs to the first eigenvalue returned. counts.csv gives turning points and counts for eight coefficients. Zero Iturn denotes a forward branch.
- continuation/compute.py solves a periodic boundary value problem. Branches 1 and 2 approach the same supercritical family from opposite ends. Branch 3 gives the single supercritical case. Branches 4 and 5 are locally subcritical. The two negative target flags on branch 4 request fixed R0 = 1.07. Each row of cycles.csv gives the amplitude above endemic I, period, extrema, largest nontrivial multiplier modulus rho, distance of the trivial multiplier from one, one-period return error, maximum sampled path difference and maximum normalized RMS residual. The corresponding branch files contain S and I in row order, in 201 equally spaced samples including both endpoints. The renderer interpolates along each individual orbit for display.
- continuation/validate.py independently refines the two cycles at R0 = 1.07 using RK45 and Newton shooting. shooting.csv contains peak states, periods, nontrivial multiplier moduli, residuals and equilibrium spectral abscissa. The 177 collocation results and 20 local shooting results are separate calculations, not a pooled sample. All fold locations for periodic orbits are approximate. This periodic-orbit study alone does not identify homoclinic connections. The additional Hom calculations are described above.
- continuation/local_check.py refines the first collocation point from each of the five Hopf points using RK45 and Newton shooting at fixed transmission. See local_check.csv. These five refinements are checks of existing collocation solutions. The earlier set of 20 accepted shooting orbits only covers the first four Hopf points.
- The archived manifest records the independent collocation run. Compare numerical values with tolerances across platforms.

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

Install Times New Roman for the figures. The older extension/plots.py and legacy/ are retained solely for provenance. The original MATLAB campaign study uses the commands below. The fitting scripts use fixed random seeds. Numerical results can differ slightly across platforms.

```matlab
addpath('campaign/code');
run_mask_pulse_study('reruns/campaign','pilot',false);
verify_pulse_study('reruns/campaign/study_inputs_and_results.mat','reruns/campaign_check');
```

The cutoff comparison is retrospective and its test dates overlap. Policy sensitivity applies fixed schedules to block-residual refits. The campaigns and local Hopf calculations use illustrative rates.

## Provenance

The previous analysis remains accessible at b29aa9e0776532abc8ec453ee2f306cc63dacd7b. SHA256SUMS.txt covers the replication inputs, outputs and code tracked for this version. Use the exact file bytes (disable Git newline conversion or download the repository ZIP). The run manifest records the execution environment and input/output hashes of the additional comparisons. Computational assistance from OpenAI ChatGPT and Codex was used to develop and run analyses and plotting code. Interpretive responsibility remains with the authors.
