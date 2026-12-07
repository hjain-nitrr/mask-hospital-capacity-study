"""Finite-horizon intervention comparisons with irreversible weekly bed deployment."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

import pilot_real_data as base

WEEKS = 6
BASE_BEDS = 50000 * base.SCALE
ADDITIONAL_BEDS = 10000 * base.SCALE
BUDGETS = (.04, .09)
WEIGHTS = (.25, 1., 4.)


def effort(schedule, bed_weight):
    return np.mean(schedule[:WEEKS]**2 + bed_weight * schedule[WEEKS:]**2)


def simulate(params, h_initial, schedule, strict=False, method='RK45', trajectory=None):
    beta, alpha, hospital_exit, e_initial, i_initial, decay = params
    initial = [base.N-e_initial-i_initial-h_initial, e_initial, i_initial,
               h_initial, 0., 0., 0.]
    occupancy, capacity, minimum_state = [], [], float('inf')
    for week in range(WEEKS):
        control = schedule[week]
        beds = BASE_BEDS + ADDITIONAL_BEDS * schedule[WEEKS+week]

        def dynamics(t, y):
            s, e, i, h = y[:4]
            infections = beta*np.exp(-decay*t)*(1-control)*s*i/base.N
            admissions = alpha*(beds-h)*i/BASE_BEDS
            return [base.MU*base.N-infections+base.RECOVERY*i+
                    (hospital_exit-base.DH-base.MU)*h-base.MU*s,
                    infections-(base.SIGMA+base.MU)*e,
                    base.SIGMA*e-admissions-(base.RECOVERY+base.DI+base.MU)*i,
                    admissions-hospital_exit*h, i, h, infections]

        solution = solve_ivp(dynamics, (7*week, 7*(week+1)), initial, method=method,
                             rtol=2e-9 if strict else 2e-6, atol=1e-10 if strict else 1e-8,
                             max_step=.25 if strict else 2.)
        if not solution.success:
            raise RuntimeError(solution.message)
        if trajectory is not None:
            select = slice(1,None) if week else slice(None)
            trajectory.extend(zip(solution.t[select], solution.y[2,select]/base.SCALE,
                                  solution.y[3,select]/base.SCALE))
        initial = solution.y[:, -1]
        minimum_state = min(minimum_state, solution.y[:4].min())
        occupancy.extend(solution.y[3])
        capacity.extend([beds]*len(solution.t))
    counts = np.array(occupancy)/base.SCALE
    spare = (np.array(capacity)-occupancy)/base.SCALE
    infectious_days, bed_days, infections = initial[4:]/base.SCALE
    return dict(burden=infectious_days+bed_days, infectious_person_days=infectious_days,
                hospital_bed_days=bed_days, new_exposures=infections, peak_occupancy=max(counts),
                minimum_spare_beds=min(spare), minimum_scaled_state=minimum_state)


def solve(params, h_initial, weight, budget, baseline, policy, seeds):
    lower = np.zeros(2*WEEKS)
    upper = np.r_[np.full(WEEKS,.5), np.ones(WEEKS)]
    if policy == 'beds_only':
        upper[:WEEKS] = 0
    if policy == 'prevention_only':
        upper[WEEKS:] = 0
    constraints = [{'type':'ineq','fun':lambda x:budget-effort(x,weight)}]
    if policy != 'prevention_only':
        constraints.append({'type':'ineq','fun':lambda x:np.diff(x[WEEKS:])})

    def objective(x):
        return simulate(params,h_initial,x)['burden']/baseline

    candidates = []
    succeeded = 0
    for seed in seeds:
        trial = minimize(objective, seed, method='SLSQP', bounds=list(zip(lower,upper)),
                         constraints=constraints, options={'maxiter':100,'ftol':2e-9})
        succeeded += int(trial.success)
        x = np.clip(trial.x, lower, upper)
        x[WEEKS:] = np.maximum.accumulate(x[WEEKS:])
        if effort(x,weight) > budget:
            x *= np.sqrt(budget/effort(x,weight))
        candidates.extend([seed,x])
    chosen = min(candidates,key=lambda x:simulate(params,h_initial,x,strict=True)['burden'])
    return chosen, succeeded


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--fits', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    if (args.output/'policies.json').exists():
        raise FileExistsError(args.output/'policies.json')
    windows = json.loads(args.fits.read_text())['windows']
    rows = []
    for wave, fitted in windows.items():
        params = fitted['fits']['smooth_limited']['parameters']
        h_initial = fitted['initial_occupancy']*base.SCALE
        zero = np.zeros(2*WEEKS)
        baseline = simulate(params,h_initial,zero,strict=True)['burden']
        for g in BUDGETS:
            uniform = np.r_[np.full(WEEKS,np.sqrt(g)), np.zeros(WEEKS)]
            front = np.zeros(2*WEEKS)
            for j in range(WEEKS):
                front[j] = min(.5, np.sqrt(max(0.,WEEKS*g-sum(front[:j]**2))))
            for weight in WEIGHTS:
                uniform_beds = np.r_[np.zeros(WEEKS),np.full(WEEKS,min(1.,np.sqrt(g/weight)))]
                prevention, n_p = solve(params,h_initial,weight,g,baseline,'prevention_only',[uniform,front,zero])
                beds, n_b = solve(params,h_initial,weight,g,baseline,'beds_only',[uniform_beds,zero])
                mixed = (uniform+uniform_beds)/np.sqrt(2.)
                joint, n_j = solve(params,h_initial,weight,g,baseline,'joint',[prevention,beds,mixed,zero])
                for label,schedule,successes in [('none',zero,None),('uniform',uniform,None),
                        ('front_loaded',front,None),('prevention_only',prevention,n_p),
                        ('beds_only',beds,n_b),('joint',joint,n_j)]:
                    outcomes = simulate(params,h_initial,schedule,strict=True)
                    reference = simulate(params,h_initial,schedule,strict=True,method='DOP853')
                    delta = abs(outcomes['burden']-reference['burden'])/baseline
                    assert delta<1e-6 and outcomes['minimum_scaled_state']>=-1e-8
                    assert np.diff(schedule[WEEKS:]).min()>=-1e-10
                    assert effort(schedule,weight)<=g+1e-10 and outcomes['minimum_spare_beds']>=-1e-7
                    rows.append(dict(wave=wave,budget=g,bed_weight=weight,policy=label,
                                     prevention=schedule[:WEEKS].tolist(),bed_fraction=schedule[WEEKS:].tolist(),
                                     effort=effort(schedule,weight),optimizer_successes=successes,
                                     relative_solver_error=delta,reduction=100*(1-outcomes['burden']/baseline),
                                     **outcomes))
                assert rows[-1]['burden'] <= min(rows[-2]['burden'],rows[-3]['burden'])*(1+1e-10)
    (args.output/'policies.json').write_text(json.dumps(rows,indent=2))
    columns = ['wave','budget','bed_weight','policy','effort','burden','reduction',
               'infectious_person_days','hospital_bed_days','new_exposures','peak_occupancy','minimum_spare_beds']
    with open(args.output/'policies.csv','w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=columns,extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    print(f'Checked {len(rows)} policy/setting pairs using two solvers.')


if __name__ == '__main__':
    main()
