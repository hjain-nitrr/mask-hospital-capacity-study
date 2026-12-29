"""Check the release classifications and plot the observed duration switches."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--previews", type=Path, required=True)
    parser.add_argument("--tiff", type=Path, required=True)
    args = parser.parse_args()
    for output in (args.previews, args.tiff):
        output.mkdir(exist_ok=True, parents=True)
    directory = ROOT/"certificate/results"
    runs = pd.read_csv(directory/"sampled_durations.csv")
    brackets = pd.read_csv(directory/"duration_brackets.csv")
    endpoints = pd.read_csv(directory/"solver_checks.csv")
    equal_effort = pd.read_csv(directory/"equal_effort.csv")
    assert list(equal_effort.outcome) == [
        "endemic", "endemic", "disease_free", "endemic", "disease_free", "disease_free"
    ]
    assert ((equal_effort.coverage-.46)*equal_effort.duration-equal_effort.added_coverage_days).abs().max() < 1e-12
    legacy = pd.read_csv(ROOT/"campaign/data/pulse_runs.csv").rename(
        columns={"pulse_coverage":"coverage","pulse_duration":"duration"}
    )
    keys = ["beds","coverage","seed_factor","duration"]
    matched = runs.merge(legacy, on=keys, validate="one_to_one", suffixes=("_cert","_old"))
    assert len(matched) == 162
    mapping = {"elimination":"disease_free", "persistent":"endemic"}
    assert (matched.outcome_cert == matched.outcome_old.map(mapping)).all()
    assert len(runs) == 648 and len(brackets) == 27 and len(endpoints) == 54
    assert len(runs.drop_duplicates(keys)) == len(runs)
    assert (brackets.bracket_width < .05).all()
    for row in brackets.itertuples(index=False):
        data = endpoints[
            (endpoints.beds==row.beds) & (endpoints.coverage==row.coverage) &
            (endpoints.seed_factor==row.seed_factor)
        ]
        assert list(data.duration) == [row.last_endemic,row.first_disease_free]
        assert list(data.outcome) == ["endemic","disease_free"]
    stored = dict(
        sampled_campaign_durations=len(runs), detected_transitions=len(brackets),
        maximum_bracket_width=float(brackets.bracket_width.max()),
        independent_endpoint_matches=len(endpoints), matches_with_original_subset=len(matched),
        longest_endpoint_followup=float(endpoints.time_after_release.max()),
        maximum_release_state_solver_difference=float(endpoints.release_state_max_difference.max()),
        equal_effort_scenarios=len(equal_effort),
        input_sha256={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                      for p in [ROOT/"campaign/data/configuration.json",ROOT/"campaign/data/pulse_runs.csv",
                                directory/"sampled_durations.csv",directory/"duration_brackets.csv",
                                directory/"solver_checks.csv",directory/"equal_effort.csv"]},
    )
    (directory/"verification.json").write_text(json.dumps(stored,indent=2)+"\n")

    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.grid":False})
    fig, axes = plt.subplots(1,3,figsize=(7.1,2.7),sharex=True,sharey=True,layout="constrained")
    for ax,(coverage,panel),letter in zip(axes,brackets.groupby("coverage"),"ABC"):
        for (factor,d),color,marker in zip(panel.groupby("seed_factor"),
                                          ["#235789","#a04022","#126650"],["o","s","^"]):
            center=(d.first_disease_free+d.last_endemic)/2
            ax.errorbar(d.beds,center,yerr=d.bracket_width/2,marker=marker,ms=4,
                        lw=1.1,color=color,label=f"{factor:g}×",zorder=3)
        ax.set_xticks([99,100,101])
        ax.set_xlabel("Total bed capacity")
        ax.set_ylim(0,64)
        ax.text(.03,1.055,f"{letter}    {coverage:.0%} coverage",transform=ax.transAxes,
                fontweight="bold")
    axes[0].set_ylabel("Campaign duration (model days)")
    axes[2].legend(title="Initial-state scale",loc="upper right",frameon=False)
    png=args.previews/"Fig3.png"
    fig.savefig(png,dpi=300,facecolor="white")
    plt.close(fig)
    with Image.open(png) as source:
        source.convert("RGB").save(args.tiff/"Fig3.tif",compression="tiff_lzw",dpi=(300,300))
    print(json.dumps({k:v for k,v in stored.items() if k!="input_sha256"}))


if __name__ == "__main__":
    main()
