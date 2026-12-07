# Mask and hospital-capacity study

Replication materials for **Bifurcation and Budget-Constrained Optimal Control of Airborne Disease Transmission under Limited Hospital Beds**, by Arvind Kumar Sinha and Himanshu Jain.

| File or folder | Contents |
| --- | --- |
| [Study notes and tables](supplementary_material.pdf) | Parameter estimates, intervention comparisons and finite-campaign checks |
| [Italian analysis](italy/) | Exact data extract, source documentation, Python fitting and control code, estimates, predictions, policy schedules and figures |
| [Finite-campaign analysis](campaign/) | MATLAB simulation and solver verification code, parameters, run results and figures |
| [Reproduction instructions](README.txt) | Commands and software versions for both analyses |
| [Checksums](SHA256SUMS.txt) | SHA-256 checksums for the archived files |

The surveillance observations come from the [Italian Department of Civil Protection](https://github.com/pcm-dpc/COVID-19) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The date-filtered extract is in `italy/empirical/italy_national_raw.csv`. Details of the source snapshot and transformations are in `italy/empirical/source_provenance.json`.

The weekly intervention results are conditional on fitted transmission and assumed bed capacity, reporting, and effort limits. The numerical checks cover the Italian case study and the finite-campaign experiment. The original continuation inputs and legacy joint-control program were unavailable for archiving.
