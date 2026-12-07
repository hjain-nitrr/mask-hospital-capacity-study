"""Locked autumn replication and block-residual sensitivity for the smooth models."""
import argparse
import csv
import datetime as dt
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

import linear_smooth as comparator

BASE = comparator.base
WINDOWS = {'spring': ('2020-03-10', '2020-05-04'),
           'autumn': ('2020-10-14', '2020-12-08')}
MODELS = {'smooth_limited': 'smooth_transmission', 'smooth_linear': 'smooth_linear'}
BED = 50000 * BASE.SCALE
RHO = 0.25
LOW = np.r_[BASE.LOW, np.log(0.000001)]
HIGH = np.r_[BASE.HIGH, np.log(0.08)]


def load_window(raw, start, end):
    prior = (dt.date.fromisoformat(start) - dt.timedelta(days=1)).isoformat()
    rows = [r for r in raw if prior <= r['data'][:10] <= end]
    dates = [dt.date.fromisoformat(r['data'][:10]) for r in rows]
    assert len(dates) == 57 and all((r - l).days == 1 for l, r in zip(dates, dates[1:]))
    assert all(int(r['totale_ospedalizzati']) == int(r['ricoverati_con_sintomi']) +
               int(r['terapia_intensiva']) for r in rows)
    assert all(int(r[k]) >= 0 for r in rows for k in ('nuovi_positivi', 'totale_ospedalizzati'))
    return rows, np.array([[int(r['nuovi_positivi']), int(r['totale_ospedalizzati'])]
                           for r in rows[1:]]) * BASE.SCALE


def predictions(params, variant, days=56, strict=False, method='RK45'):
    c, h, states = BASE.predict(params, variant, BED, RHO, days, strict, method)
    if strict:
        assert states[:4].min() >= -1e-7
        assert variant != MODELS['smooth_limited'] or states[3].max() <= BED + 1e-7
    return np.column_stack((c, h))


def fit(variant, target, weights, starts):
    def residual(params):
        return ((predictions(params, variant, 42) - target) / weights).ravel()

    solutions = [least_squares(residual, np.clip(start, LOW+1e-7, HIGH-1e-7),
                               bounds=(LOW, HIGH), max_nfev=140, ftol=1e-7,
                               xtol=1e-7, gtol=1e-7) for start in starts]
    return min(solutions, key=lambda sol: sol.cost)


def rmses(observed, predicted):
    return (np.sqrt(np.mean((observed - predicted)**2, axis=0)) / BASE.SCALE).tolist()


def block_indices(rng, size=42, block=7):
    starts = rng.integers(0, size, size=(size + block - 1)//block)
    return ((starts[:, None] + np.arange(block)) % size).ravel()[:size]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    out = args.output
    out.mkdir(exist_ok=True, parents=True)
    if (out/'results.json').exists():
        raise FileExistsError(out/'results.json')
    with open(BASE.ROOT/'italy_national_raw.csv', encoding='utf-8-sig') as source:
        raw = list(csv.DictReader(source))
    rng = np.random.default_rng(641064)
    result = {'seed': 641064, 'block_days': 7, 'draws': 48,
              'parameter_order': ['beta0', 'alpha', 'hospital_exit', 'E0', 'I0', 'q'],
              'bounds': [np.exp(LOW).tolist(), np.exp(HIGH).tolist()], 'windows': {}}
    outputs = []
    bootstrap = []
    for wave, dates in WINDOWS.items():
        raw_window, observed = load_window(raw, *dates)
        BASE.H0 = int(raw_window[0]['totale_ospedalizzati']) * BASE.SCALE
        train, test = observed[:42], observed[42:]
        weights = train.mean(axis=0)
        center = np.log([.38, .045, .075, max(.01,train[0,0]/(RHO*BASE.SIGMA)),
                         max(.01,BASE.H0/.15), .024])
        starts = [center] + [center + rng.normal(0,.65,6) for _ in range(7)]
        plans = {}
        report = {'dates': list(dates), 'initial_date': raw_window[0]['data'][:10],
                  'initial_occupancy': BASE.H0/BASE.SCALE, 'fits': {}}
        starts_by_draw = [block_indices(rng) for _ in range(result['draws'])]
        for name, variant in MODELS.items():
            best = fit(variant, train, weights, starts)
            pred = predictions(best.x, variant, strict=True)
            alt = predictions(best.x, variant, strict=True, method='DOP853')
            discrepancy = (np.max(abs(pred-alt),axis=0)/np.max(abs(pred),axis=0)).max()
            assert discrepancy < 1e-5 and best.success
            plans[name] = pred
            eps = train - pred[:42]
            eps -= eps.mean(axis=0)
            bootstrap_predictions = []
            for index, sample in enumerate(starts_by_draw):
                synthetic = np.maximum(pred[:42] + eps[sample], 0.)
                refit = fit(variant, synthetic, weights, [best.x])
                if refit.success:
                    boot_pred = predictions(refit.x, variant, strict=True)
                    bootstrap_predictions.append(boot_pred)
                    bootstrap.append([wave,name,index,*np.exp(refit.x),*rmses(test,boot_pred[42:])])
            assert len(bootstrap_predictions) >= 40
            bands = np.quantile(bootstrap_predictions, [.1,.9], axis=0)
            report['fits'][name] = {'parameters': np.exp(best.x).tolist(),
                                    'loss': 2*best.cost, 'fit_rmse': rmses(train,pred[:42]),
                                    'later_rmse': rmses(test,pred[42:]),
                                    'later_mae': (np.mean(abs(test-pred[42:]),axis=0)/BASE.SCALE).tolist(),
                                    'max_relative_solver_discrepancy': discrepancy,
                                    'bootstrap_successes': len(bootstrap_predictions),
                                    'terminal_occupancy_sensitivity_p10_p90': (bands[:,55,1]/BASE.SCALE).tolist()}
            for k, edge in enumerate(['p10','p90']):
                plans[name+'_'+edge] = bands[k]
        plans['persistence'] = np.tile(train[-7:].mean(axis=0), (56,1))
        coefficients = np.polyfit(np.arange(28,42),train[-14:],1)
        plans['local_trend'] = np.maximum(np.arange(56)[:,None]*coefficients[0]+coefficients[1],0)
        for name in ['persistence','local_trend']:
            report['fits'][name] = {'later_rmse':rmses(test,plans[name][42:]),
                                    'later_mae': (np.mean(abs(test-plans[name][42:]),axis=0)/BASE.SCALE).tolist()}
            plans[name][:42] = np.nan
        result['windows'][wave] = report
        for i, row in enumerate(raw_window[1:]):
            outputs.append([wave,row['data'][:10],'train' if i<42 else 'later',
                            int(row['nuovi_positivi']),int(row['totale_ospedalizzati']),
                            *[v/BASE.SCALE if np.isfinite(v) else '' for series in plans.values() for v in series[i]]])
    with open(out/'predictions.csv','w',newline='') as f:
        w = csv.writer(f)
        w.writerow(['wave','date','split','cases','occupancy']+
                   [name+'_'+kind for name in plans for kind in ['cases','occupancy']])
        w.writerows(outputs)
    with open(out/'bootstrap.csv','w',newline='') as f:
        w = csv.writer(f)
        w.writerow(['wave','model','draw']+result['parameter_order']+['later_rmse_cases','later_rmse_occupancy'])
        w.writerows(bootstrap)
    (out/'results.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2),flush=True)


if __name__ == '__main__':
    main()
