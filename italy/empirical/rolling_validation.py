"""Check 14-day forecasts across origins and unmeasured scenario inputs."""
import argparse
import csv
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import least_squares

import validate_two_waves as primary

ORIGINS = (28, 35, 42)
BED_COUNTS = (40000, 50000, 75000)
FRACTIONS = (.10, .25, .50)
HORIZON = 14
SEED = 86271


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def forecast(log_parameters, name, beds, rho, days, strict=False, method="RK45"):
    cases, occupancy, states = primary.BASE.predict(
        log_parameters, primary.MODELS[name], beds * primary.BASE.SCALE,
        rho, days, strict=strict, method=method,
    )
    if strict:
        assert np.min(states[:4]) >= -1e-7
        if name == "smooth_limited":
            assert np.max(states[3]) <= beds * primary.BASE.SCALE + 1e-7
    return np.column_stack([cases, occupancy])


def fit_forecast(name, beds, rho, train, starts):
    origin = len(train)
    weights = train.mean(axis=0)

    def residual(log_parameters):
        return ((forecast(log_parameters, name, beds, rho, origin) - train) / weights).ravel()

    candidates = [
        least_squares(residual, np.clip(start, primary.LOW + 1e-7, primary.HIGH - 1e-7),
                      bounds=(primary.LOW, primary.HIGH), max_nfev=220,
                      ftol=1e-7, xtol=1e-7, gtol=1e-7)
        for start in starts
    ]
    best = min(candidates, key=lambda candidate: candidate.cost)
    assert best.success, (name, beds, rho, origin, best.message)
    days = origin + HORIZON
    pred = forecast(best.x, name, beds, rho, days, strict=True)
    verification = forecast(best.x, name, beds, rho, days, strict=True, method="DOP853")
    error = np.max(np.max(np.abs(pred - verification), axis=0)
                   / np.maximum(pred.max(axis=0), 1e-9))
    assert error < 1e-5, (name, beds, rho, origin, error)
    return pred[-HORIZON:], {
        **dict(zip(("beta0", "alpha", "hospital_exit", "E0", "I0", "q"), np.exp(best.x))),
        "fit_sse_scaled": 2 * best.cost,
        "converged_starts": sum(candidate.success for candidate in candidates),
        "max_relative_solver_difference": error,
        "near_bound_count": int(np.count_nonzero(
            np.minimum(best.x - primary.LOW, primary.HIGH - best.x) < 1e-4
        )),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    output = parser.parse_args().output
    output.mkdir(parents=True, exist_ok=True)
    if (output / "metrics.csv").exists():
        raise FileExistsError(output / "metrics.csv")
    with (primary.BASE.ROOT / "italy_national_raw.csv").open(encoding="utf-8-sig") as stream:
        raw = list(csv.DictReader(stream))
    scores, series, fits = [], [], []
    rng = np.random.default_rng(SEED)
    scale = primary.BASE.SCALE
    for wave, dates in primary.WINDOWS.items():
        rows, observed = primary.load_window(raw, *dates)
        primary.BASE.H0 = int(rows[0]["totale_ospedalizzati"]) * scale
        for origin in ORIGINS:
            train, test = observed[:origin], observed[origin:origin + HORIZON]
            assert len(test) == HORIZON
            origin_date = rows[origin]["data"][:10]
            test_dates = [row["data"][:10] for row in rows[origin + 1:origin + HORIZON + 1]]

            def save(name, beds, rho, predicted):
                key = dict(wave=wave, origin=origin, train_end=origin_date,
                           model=name, beds=beds, reporting_fraction=rho)
                differences = (test - predicted) / scale
                rmse = np.sqrt(np.mean(differences**2, axis=0))
                mae = np.mean(np.abs(differences), axis=0)
                scores.append(dict(key, rmse_cases=rmse[0], rmse_occupancy=rmse[1],
                                   mae_cases=mae[0], mae_occupancy=mae[1]))
                for day, date, actual, estimate in zip(range(1, HORIZON + 1), test_dates,
                                                       test / scale, predicted / scale):
                    series.append(dict(key, lead=day, date=date, observed_cases=actual[0],
                                       observed_occupancy=actual[1], predicted_cases=estimate[0],
                                       predicted_occupancy=estimate[1]))
                return key

            recent = np.arange(origin - 14, origin)
            slopes, intercepts = np.polyfit(recent, train[-14:], 1)
            trend = np.maximum(np.arange(origin, origin + HORIZON)[:, None] * slopes + intercepts, 0)
            save("local_trend", "", "", trend)
            save("persistence", "", "", np.broadcast_to(train[-7:].mean(axis=0), test.shape))
            for rho in FRACTIONS:
                center = np.log([.38, .045, .075, max(.01, train[0, 0] / (rho * primary.BASE.SIGMA)),
                                 max(.01, primary.BASE.H0 / .15), .024])
                starts = [center, *(center + rng.normal(0, .65, 6) for _ in range(4))]
                for name, beds in [("smooth_linear", 50000),
                                   *(("smooth_limited", b) for b in BED_COUNTS)]:
                    predicted, diagnostics = fit_forecast(name, beds, rho, train, starts)
                    key = save(name, beds if name == "smooth_limited" else "", rho, predicted)
                    fits.append(dict(key, **diagnostics))
            print(f"{wave}, origin {origin}: completed", flush=True)
    assert len(scores) == 84 and len(fits) == 72 and len(series) == 84 * HORIZON
    write_csv(output / "metrics.csv", scores)
    write_csv(output / "forecasts.csv", series)
    write_csv(output / "fitted_parameters.csv", fits)
    (output / "manifest.json").write_text(json.dumps({
        "training_days": ORIGINS, "forecast_days": HORIZON, "capacity_assumptions": BED_COUNTS,
        "reporting_assumptions": FRACTIONS, "starts": 5, "random_seed": SEED,
        "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
        "note": "Retrospective sensitivity analysis. Forecast windows overlap.",
    }, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
