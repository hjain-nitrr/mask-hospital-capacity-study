"""Evaluate the baseline candidate schedules under paired residual refits."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

import feasible_control as control


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--fits", type=Path, required=True)
    cli.add_argument("--bootstrap", type=Path, required=True)
    cli.add_argument("--policies", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    windows = json.loads(args.fits.read_text())["windows"]
    policies = json.loads(args.policies.read_text())
    with args.bootstrap.open(newline="", encoding="utf-8") as stream:
        draws = [row for row in csv.DictReader(stream) if row["model"] == "smooth_limited"]
    assert len({(row["wave"], row["draw"]) for row in draws}) == 96
    fields = ("beta0", "alpha", "hospital_exit", "E0", "I0", "q")
    rows = []
    for draw in draws:
        wave = draw["wave"]
        parameters = [float(draw[field]) for field in fields]
        assert parameters[2] >= control.base.DH + control.base.MU
        initial = windows[wave]["initial_occupancy"] * control.base.SCALE
        base = control.simulate(parameters, initial, np.zeros(12), strict=True)["burden"]
        for policy in policies:
            if (policy["wave"] != wave or policy["bed_weight"] != 1
                    or policy["policy"] not in {"prevention_only", "beds_only", "joint"}):
                continue
            schedule = np.r_[policy["prevention"], policy["bed_fraction"]]
            assert np.diff(schedule[6:]).min() >= -1e-10
            assert control.effort(schedule, 1) <= policy["budget"] + 1e-10
            out = control.simulate(parameters, initial, schedule, strict=True)
            assert out["minimum_spare_beds"] >= -1e-7 and out["minimum_scaled_state"] >= -1e-8
            rows.append(dict(wave=wave, draw=draw["draw"], budget=policy["budget"],
                             policy=policy["policy"], reduction=100*(1-out["burden"]/base),
                             peak_occupancy=out["peak_occupancy"],
                             minimum_spare_beds=out["minimum_spare_beds"]))
    assert len(rows) == 576
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with args.output.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"Checked {len(rows)} scenario trajectories.", flush=True)


if __name__ == "__main__":
    main()
