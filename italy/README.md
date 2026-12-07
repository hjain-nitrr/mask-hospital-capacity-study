# Italian COVID-19 fits and intervention comparison

The source is the Italian Department of Civil Protection national CSV at <https://github.com/pcm-dpc/COVID-19>. The extract contains the two analysis periods and the preceding initialization day for each. Source attribution, CC BY 4.0, and hashes are recorded in `empirical/source_provenance.json`. The data dictionary describes the source columns.

`empirical/validation_05` contains fit estimates, predictions, and residual-block refits. `empirical/feasible_06` contains the control schedules and outcomes. `results/matched_policy_trajectories.csv` contains paths for the policies in the manuscript figure. The runs use Python 3.14.3 and the libraries in `requirements.txt`.

From the archive root, use fresh output directories for reruns:

```sh
python empirical/validate_two_waves.py --output reruns/fits
python empirical/feasible_control.py --fits reruns/fits/results.json --output reruns/control
python plot_fits.py --fit reruns/fits --output reruns/figures
python empirical/plot_control_trajectories.py --fits reruns/fits/results.json --policies reruns/control/policies.json --output reruns/figures
```

The model is fitted to the first 42 observations of each interval. The next 14 observations are used for temporal comparison. The spring interval was used during model development. Each interval has independently fitted coefficients. The reporting fraction, available beds, and relative effort weights are assumptions. The policies are retrospective scenarios. The data do not provide monetary costs or estimate the causal effect of mask use.
