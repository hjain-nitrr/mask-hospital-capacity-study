Supplementary material for Bifurcation and Budget-Constrained Optimal Control of Airborne Disease Transmission under Limited Hospital Beds.

The accompanying supplementary_material.pdf contains Tables S1–S4. The archive contains the underlying files.

Italian case study: see italy/README.md. The exact surveillance extract is italy/empirical/italy_national_raw.csv. The fitted parameter values and predictions are under italy/empirical/validation_05/. The intervention schedules and outcomes are under italy/empirical/feasible_06/.

Theoretical campaign study: from the archive root in MATLAB R2024a, run the following commands. Choose fresh result directories.

  addpath('campaign/code');
  run_mask_pulse_study('campaign_rerun','pilot',false);
  verify_pulse_study('campaign_rerun/study_inputs_and_results.mat','campaign_refinement_rerun');

Render the campaign figures with Python and the libraries listed in italy/requirements.txt:

  python campaign/code/plot_publication_figures.py --data campaign_rerun --output campaign_figures_rerun

Archived campaign results are under campaign/data/. The exact source snapshot used in the original verification is included under campaign/checks/.

The Italy data are from the Department of Civil Protection under CC BY 4.0. See italy/empirical/source_provenance.json. SHA256SUMS.txt lists checksums for the included data, code, results and figures.
