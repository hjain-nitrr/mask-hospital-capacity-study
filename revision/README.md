# Italian fits, mortality and programme costs

Run these commands from the repository root with the pinned requirements. Use a new output folder. The archived 2020 fits, residual refits and weekly schedules are fixed inputs. The two original 2020 fits per interval are repeated and checked before profiling. The full original workflow is in the root README.

    python revision/fit.py reruns/revision
    python revision/policy.py reruns/revision
    python revision/check.py reruns/revision

To check the published tables directly use `python revision/check.py revision/results`. The archived results were produced with Python 3.14.3, NumPy 2.5.1, SciPy 1.18.1 and pandas 3.0.5. Comparisons at very small differences are sensitive to rounding. The check script uses unrounded values.

## Data and design

Source: [Italian Department of Civil Protection](https://github.com/pcm-dpc/COVID-19), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The common national CSV is identified by its URL and SHA-256 in italy/empirical/source_provenance.json. The file downloaded on 1 January 2027 had the same SHA-256. The archive includes the original 114 rows in italy/empirical/italy_national_raw.csv. The additional extract italy_2021.csv retains all fields from 9 March through 4 May 2021, inclusive, with CSV serialization normalized. These 57 rows can be reselected by the first ten characters of data. Use the data dictionary under italy/empirical. Initial occupancy is taken from the preceding day. The outcomes are nuovi_positivi and totale_ospedalizzati. Differences of deceduti give a separate cumulative diagnostic in 2020 only.

The earlier pilot scripts explored spring 2020 before the smooth specification was adopted. The autumn comparison reused this form with its own fitted parameters. The additional retrospective interval uses the same spring calendar dates one year later. Parameters are fitted anew on 10 March through 20 April 2021. The subsequent 14 observations enter scoring only. There is no claim of prospective prediction. The 2021 interval does not enter schedule selection, the 2020 rolling analysis or the residual refits.

## Output guide

- errors.csv gives paired 14-day RMSEs. The additional interval is labelled check. check_2021.csv lists forecasts and observed counts. The training data and older forecasts are retained separately.
- profile.csv uses free for the original six-parameter fits. Each 2020 restricted fit holds c at the reciprocal of the indicated days, profiles the five remaining log parameters from three starts and divides the weighted residual sum of squares by the free value. The starts use the free solution, training-based centre and first random start, with c removed. Converged gives the number of successful restricted starts. Solver differences are reported for the free fits. E0 and I0 are per 100,000. refits.csv reports 10th, 50th and 90th percentiles and log-bound hits from the original 48 residual refits per period and admission law.
- exit_schedules.csv applies each of the original equal-weight schedules to the limited-bed profile fits. All counterfactual results compare a fixed schedule with the baseline at the same parameters. The 2020 schedules were not reoptimized for each scenario.
- mortality.csv contains 80 evaluations, including baselines. For xi=10 both conventions coincide. For xi=1 and 0.5 the fixed_exit convention offsets a changed hospital death hazard by adjusting recovery. The fixed_recovery convention retains hospital recovery and changes total exit. All states are reintegrated. delta_deaths is scenario minus baseline, and percent_J_saved is positive for lower person-days. deaths_check.csv compares 42-day model totals with the change in cumulative reported deaths. No mortality series entered fitting. Model deaths are scenario outcomes. The single infectious compartment does not distinguish severity.
- cost.csv contains the ten active schedules per interval. The primary frontier.csv comparison is expanded and includes the baseline, uniform and early prevention, prevention alone, beds alone and joint schedules at both effort limits. The restricted calculation retains only the three optimized strategy classes plus baseline. front_loaded is early prevention. The five price ratios are hypothetical. An independent willingness-to-pay comparison checks every retained point. The first-step switch prices are printed by check.py. Fig 17 concerns the two single-control average ratios only.
- Results are deterministic conditional on the saved inputs and software. No additional model forecasts were chosen by their performance on the new test dates.
