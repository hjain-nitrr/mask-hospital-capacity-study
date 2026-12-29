"""Endemic eigenvalue crossings and local periodic orbits for the original model."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eig
from scipy.optimize import brentq, root


def model(kappa, cfg):
    lam, mu, sigma, r, rh, di, xi, beds = [cfg[k] for k in
        ('Lambda', 'mu', 'sigma', 'r', 'rh', 'mui', 'xi', 'Href')]
    a, b, c = sigma+mu, r+di+mu, rh+xi*di+mu

    def field(x, beta):
        S, E, I, H = x
        new = beta*S*I
        transfer = kappa*(beds-H)*I
        return np.array([lam-new+rh*H+r*I-mu*S, new-a*E,
                         sigma*E-transfer-b*I, transfer-c*H])

    def jacobian(x, beta):
        S, _, I, H = x
        return np.array([[-beta*I-mu, 0, r-beta*S, rh], [beta*I, -a, beta*S, 0],
                         [0,sigma,-b-kappa*(beds-H),kappa*I],
                         [0,0,kappa*(beds-H),-c-kappa*I]])

    def equilibrium(I):
        H = kappa*beds*I/(c+kappa*I)
        E = (b+kappa*(beds-H))*I/sigma
        S = lam/mu - (E+I+H) - di*(I+xi*H)/mu
        beta = a*(b+kappa*(beds-H))/(sigma*S)
        return np.array([S,E,I,H]), beta

    def R(beta):
        return lam*sigma*beta/(mu*a*(b+kappa*beds))

    def hessian(x,y,beta):
        infection = beta*(x[0]*y[2]+x[2]*y[0])
        capacity = kappa*(x[3]*y[2]+x[2]*y[3])
        return np.array([-infection,infection,capacity,-capacity])

    return field, jacobian, equilibrium, R, hessian


def analyze(kappa,cfg):
    f, jac, eq, R, B = model(kappa,cfg)
    i_max = brentq(lambda i:eq(i)[0][0],0.,cfg['Lambda']/(cfg['mu']+cfg['mui']))

    def spectral(i):
        x, beta = eq(i)
        return np.linalg.eigvals(jac(x,beta))

    def pair(i):
        return max(spectral(i),key=lambda value:value.imag)

    grid = np.linspace(.00001,.99*i_max,3201)
    records = []
    for i in grid:
        x, beta = eq(i)
        ev = spectral(i)
        if R(beta) <= 1.22:
            assert np.max(np.abs(f(x,beta))) < 1e-11
            records.append([kappa,R(beta),i,float(ev.real.max())])

    crossings, orbits = [], []
    values = [pair(i) for i in grid]
    for i0,i1,z0,z1 in zip(grid,grid[1:],values,values[1:]):
        if min(z0.imag,z1.imag)<=1e-8 or z0.real*z1.real>=0:
            continue
        i = brentq(lambda s:pair(s).real,i0,i1,xtol=1e-12)
        x, beta = eq(i)
        A = jac(x,beta)
        lam, left, right = eig(A,left=True,right=True)
        k = np.argmax(lam.imag)
        w = lam[k].imag
        q = right[:,k]
        p = left[:,k]/np.conjugate(np.vdot(left[:,k],q))
        assert abs(np.vdot(p,q)-1)<1e-10
        assert np.all(np.delete(lam,[k,np.argmin(lam.imag)]).real<0.)
        quadratic = -2*B(q,np.linalg.solve(A,B(q,q.conj(),beta)),beta)
        quadratic += B(q.conj(),np.linalg.solve(2j*w*np.eye(4)-A,B(q,q,beta)),beta)
        lyapunov = np.vdot(p,quadratic).real/(2*w)
        h = 1e-4
        crossing = (pair(i+h).real-pair(i-h).real)/(R(eq(i+h)[1])-R(eq(i-h)[1]))
        assert abs(lam[k].real)<1e-9 and abs(crossing)>1e-5 and abs(lyapunov)>1e-12
        record = dict(kappa=kappa,R0=R(beta),infectious=i,frequency=w,period=2*np.pi/w,
                      slope=crossing,l1=lyapunov,classification='supercritical' if lyapunov<0 else 'subcritical')
        crossings.append(record)

        # Shoot from a fixed small displacement along the critical eigenvector.
        # Scaling the residual by that displacement avoids accepting an equilibrium root.
        previous = None
        direction = 2*q.real
        for amplitude in [.04,.08,.16,.32,.64,1.28]:
            guess = np.r_[direction,2*np.pi/w,i] if previous is None else previous
            def equations(z):
                center, coef = eq(z[5])
                initial = center+amplitude*z[:4]
                trajectory = solve_ivp(lambda t,y:f(y,coef),(0,z[4]),initial,
                                       method='DOP853',rtol=2e-10,atol=1e-11)
                closure = (trajectory.y[:,-1]-initial)/amplitude
                coord = np.vdot(p,z[:4])
                return np.r_[closure,coord.real-1,coord.imag]

            shot = root(equations,guess,tol=1e-9)
            if not shot.success or np.max(np.abs(equations(shot.x)))>1e-6:
                break
            center, coef = eq(shot.x[5]); period = shot.x[4]
            if not .75*record['period'] < period < 1.5*record['period']:
                break
            initial = center+amplitude*shot.x[:4]
            t = np.linspace(0,period,301)
            ref = solve_ivp(lambda t,y:f(y,coef),(0,period),initial,t_eval=t,method='RK45',rtol=4e-11,atol=1e-12)
            if np.max(abs(ref.y[:,-1]-initial))>2e-6 or np.ptp(ref.y[2])<1e-4:
                break
            assert np.min(ref.y)>=-1e-7 and np.max(ref.y[3])<=cfg['Href']+1e-7
            def variational(t, state):
                y, M = state[:4],state[4:].reshape(4,4)
                return np.r_[f(y,coef),(jac(y,coef)@M).ravel()]
            monodromy = solve_ivp(variational,(0,period),np.r_[initial,np.eye(4).ravel()],
                                  method='DOP853',rtol=2e-10,atol=1e-11)
            multipliers = np.linalg.eigvals(monodromy.y[4:,-1].reshape(4,4))
            trivial = np.argmin(abs(multipliers-1))
            assert abs(multipliers[trivial]-1)<1e-6
            nontrivial = float(max(abs(np.delete(multipliers,trivial))))
            orbits.append(dict(kappa=kappa,hopf_R0=record['R0'],R0=R(coef),amplitude=amplitude,
                period=period,infectious_min=float(ref.y[2].min()),infectious_max=float(ref.y[2].max()),
                closure=float(np.max(abs(ref.y[:,-1]-initial))),initial=initial.tolist(),
                nontrivial_floquet_radius=nontrivial,S=ref.y[0].tolist(),I=ref.y[2].tolist()))
            previous = shot.x
    return records,crossings,orbits


def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('--config',type=Path,required=True)
    cli.add_argument('--output',type=Path,required=True)
    args=cli.parse_args()
    cfg=json.loads(args.config.read_text())['parameters']
    args.output.mkdir(parents=True,exist_ok=True)
    branches, crossings, orbits = [], [], []
    for kappa in [.0015,.00157,.00165,.0018,.0039,.01]:
        branch, hopf, cycle = analyze(kappa,cfg)
        branches.extend(branch); crossings.extend(hopf); orbits.extend(cycle)
    with (args.output/'hopf_branches.csv').open('w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['kappa','R0','I','maximum_real_eigenvalue'])
        writer.writerows(branches)
    (args.output/'hopf_points.json').write_text(json.dumps(crossings,indent=2)+'\n')
    (args.output/'local_periodic_orbits.json').write_text(json.dumps(orbits,indent=2)+'\n')
    for x in crossings: print(x)
    print(len(orbits),'local periodic orbits cross-checked.')


if __name__=='__main__':main()
