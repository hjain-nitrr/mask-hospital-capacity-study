"""Check the weekly adjoint gradients against centered finite differences."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

import feasible_control as main


def adjoint_gradient(params, h0, schedule):
    beta0, alpha, c, e0, i0, decay = params
    kappa = alpha / main.BASE_BEDS
    b = main.base.RECOVERY + main.base.DI + main.base.MU
    rh = c - main.base.DH - main.base.MU
    sigma, mu, r = main.base.SIGMA, main.base.MU, main.base.RECOVERY
    size = main.base.N
    solutions = []
    x = np.array([size-e0-i0-h0,e0,i0,h0])
    for j in range(6):
        B = main.BASE_BEDS + main.ADDITIONAL_BEDS*schedule[6+j]
        u = schedule[j]

        def rhs(t,y):
            S,E,I,H = y
            v = beta0*np.exp(-decay*t)*(1-u)*S*I/size
            a = kappa*(B-H)*I
            return [mu*size-v+rh*H+r*I-mu*S, v-(sigma+mu)*E,
                    sigma*E-a-b*I, a-c*H]

        sol = solve_ivp(rhs,(7*j,7*(j+1)),x,method='DOP853',rtol=1e-11,atol=1e-12,dense_output=True)
        assert sol.success
        solutions.append((sol,B,u))
        x = sol.y[:,-1]
    x = np.zeros(4)
    gradient = np.zeros(12)
    for j in reversed(range(6)):
        state,B,u = solutions[j]

        def rhs(t,z):
            S, _, I, H = state.sol(t)
            lS, lE, lI, lH = z[:4]
            beta = beta0*np.exp(-decay*t)/size
            m = beta*(1-u)
            transfer = kappa*(B-H)
            return [(lS-lE)*m*I+mu*lS, (mu+sigma)*lE-sigma*lI,
                    -1-r*lS+(lS-lE)*m*S+(b+transfer)*lI-transfer*lH,
                    -1-rh*lS-kappa*I*lI+(c+kappa*I)*lH,
                    -(lS-lE)*beta*S*I, -main.ADDITIONAL_BEDS*kappa*I*(lH-lI)]

        sol = solve_ivp(rhs,(7*(j+1),7*j),np.r_[x,0.,0.],method='DOP853',rtol=1e-11,atol=1e-12)
        assert sol.success
        x=sol.y[:4,-1]
        gradient[[j,6+j]]=sol.y[4:,-1]/main.base.SCALE
    return gradient


def run(fits):
    rows = []
    for wave, data in fits['windows'].items():
        params = data['fits']['smooth_limited']['parameters']
        h0 = data['initial_occupancy']*main.base.SCALE
        for effort in [.04,.09]:
            schedule = np.r_[np.full(6,np.sqrt(effort/2)),np.linspace(.025,.12,6)]
            adj = adjoint_gradient(params,h0,schedule)
            step = 1e-4
            d = np.eye(12)*step
            fd = np.array([(main.simulate(params,h0,schedule+y,strict=True)['burden']-
                            main.simulate(params,h0,schedule-y,strict=True)['burden'])/(2*step) for y in d])
            discrepancy = np.max(abs(adj-fd))/np.max(abs(fd))
            assert discrepancy<1e-6
            rows.append(dict(wave=wave,effort_label=effort,schedule=schedule.tolist(),
                             adjoint=adj.tolist(),finite_difference=fd.tolist(),relative_error=discrepancy))
    return rows


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--fits',type=Path,required=True)
    cli.add_argument('--output',type=Path,required=True)
    args=cli.parse_args()
    results=run(json.loads(args.fits.read_text()))
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(results,indent=2)+'\n')
    print('Max relative gradient discrepancy:',max(r['relative_error'] for r in results))
