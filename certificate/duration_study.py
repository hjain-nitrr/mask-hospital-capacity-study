"""Bracket campaign-duration transitions using two attraction tests."""
import argparse
import csv
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.linalg import solve_continuous_lyapunov
from scipy.optimize import brentq

GRID = [*range(0, 101, 5), 120, 160, 240]
CAP = 50000.0
TOL = .05


class Model:
    def __init__(self, p, beds):
        self.beds = beds
        self.k = p["kappa"]
        self.lam, self.mu, self.sigma, self.r, self.rh, self.di, self.xi = (
            p[key] for key in ("Lambda", "mu", "sigma", "r", "rh", "mui", "xi")
        )
        self.a = self.sigma + self.mu
        self.b = self.r + self.di + self.mu
        self.c = self.rh + self.xi*self.di + self.mu
        self.smax = self.lam/self.mu
        self.beta, self.efficacy, self.p0 = p["beta"], p["em"], p["p0"]
        self.m0 = self.transmission(self.p0)
        threshold = beds - (self.sigma*self.m0*self.smax/self.a - self.b)/self.k
        assert 0 < threshold < beds
        self.h_limit = threshold
        self.w_limit = self.c*threshold/(self.k*(beds-threshold))
        self.r0 = self.sigma*self.m0*self.smax/(self.a*(self.b+self.k*beds))

        def branch(i):
            h = self.k*beds*i/(self.c+self.k*i)
            e = (self.b+self.k*(beds-h))*i/self.sigma
            s = self.smax-e-i-h-self.di*(i+self.xi*h)/self.mu
            return np.array([s, e, i, h])

        def balance(i):
            s, _, _, h = branch(i)
            return self.m0*self.sigma*s - self.a*(self.b+self.k*(beds-h))

        imax = brentq(lambda i: branch(i)[0], 0, self.lam/(self.di+self.mu))
        grid = np.linspace(0, imax, 1001)
        roots = [brentq(balance, lo, hi, xtol=1e-13)
                 for lo, hi in zip(grid[:-1], grid[1:]) if balance(lo)*balance(hi)<0]
        assert len(roots) == 2
        self.saddle, self.endemic = map(branch, roots)
        for x in (self.saddle, self.endemic):
            assert np.linalg.norm(self.field(x, self.m0), ord=np.inf) < 1e-11
        assert sum(np.linalg.eigvals(self.jac(self.saddle, self.m0)).real > 0) == 1
        j = self.jac(self.endemic, self.m0)
        assert np.max(np.linalg.eigvals(j).real) < 0
        matrix = solve_continuous_lyapunov(j.T, -np.eye(4))
        self.P = (matrix + matrix.T)/2
        eig = np.linalg.eigvalsh(self.P)
        error = np.linalg.norm(j.T@self.P + self.P@j + np.eye(4), 2)
        assert eig[0] > 0 and error < 1e-8
        radius = (1-error)/(4*eig[-1]*(self.m0+self.k))
        self.limit = eig[0]*radius**2

    def transmission(self, coverage):
        return self.beta*(1-self.efficacy*coverage)

    def field(self, x, m):
        s,e,i,h = x
        infections = m*s*i
        admissions = self.k*(self.beds-h)*i
        return np.array([self.lam-infections+self.r*i+self.rh*h-self.mu*s,
                         infections-self.a*e, self.sigma*e-admissions-self.b*i,
                         admissions-self.c*h])

    def jac(self, x, m):
        s,_,i,h = x
        return np.array([[-m*i-self.mu, 0, self.r-m*s, self.rh],
                         [m*i, -self.a, m*s, 0],
                         [0, self.sigma, -self.k*(self.beds-h)-self.b, self.k*i],
                         [0, 0, self.k*(self.beds-h), -self.k*i-self.c]])

    def seed(self, ratio):
        x = self.endemic.copy()
        x[1:] *= ratio
        x[0] = self.endemic.sum()-x[1:].sum()
        return x

    def tests(self, x):
        _,e,i,h = x
        w = i+self.sigma/self.a*e
        z = x-self.endemic
        # Evaluate strictly inside each set so event rounding leaves slack.
        return (max(w/self.w_limit, h/self.h_limit)-.99, z@self.P@z/self.limit-.9)

    def solve(self, x, m, length, method, *, events=None, dense=False, strict=False):
        out = solve_ivp(lambda t,y: self.field(y,m), (0,length), x, method=method,
                        rtol=8e-11 if strict else 3e-9, atol=1e-12 if strict else 2e-10,
                        max_step=np.inf if method == "LSODA" else 25,
                        events=events, dense_output=dense)
        assert out.success, out.message
        assert np.min(out.y) >= -1e-7 and np.max(out.y[3]) <= self.beds+1e-7
        assert np.max(out.y.sum(axis=0)) <= self.smax+1e-6
        return out

    def release(self, x, method="LSODA", strict=False):
        def disease_free(t, y):
            return self.tests(y)[0]

        def endemic(t, y):
            return self.tests(y)[1]

        for event in (disease_free, endemic):
            event.terminal = True
            event.direction = -1
        initial_tests = self.tests(x)
        events = (disease_free, endemic)
        states = ("disease_free", "endemic")
        for name, val in zip(states, initial_tests):
            if val <= 0:
                return name, 0.
        sol = self.solve(x,self.m0,CAP,method,events=events,strict=strict)
        for j, outcome in enumerate(states):
            if sol.t_events[j].size:
                assert self.tests(sol.y_events[j][0])[j] <= 1e-7
                return outcome, float(sol.t_events[j][0])
        return "unresolved", CAP


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def equal_effort(p):
    model = Model(p, 100)
    rows = []
    for exposure in (6., 6.24):
        for coverage in (.65, .85, 1.):
            duration = exposure/(coverage-model.p0)
            x0 = model.seed(1.)
            m1 = model.transmission(coverage)
            x = model.solve(x0,m1,duration,"LSODA").y[:,-1]
            y = model.solve(x0,m1,duration,"DOP853",strict=True).y[:,-1]
            status, when = model.release(x)
            verified, _ = model.release(y,method="DOP853",strict=True)
            assert status == verified and status != "unresolved"
            rows.append(dict(beds=100, seed_factor=1., coverage=coverage, duration=duration,
                             added_coverage_days=exposure, outcome=status, time_after_release=when))
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    p = config["parameters"]
    out = args.output
    out.mkdir(exist_ok=True, parents=True)
    if (out/"duration_brackets.csv").exists():
        raise FileExistsError(out)
    grid_rows, brackets, checks, details = [], [], [], []
    for beds in (99,100,101):
        model = Model(p,beds)
        details.append(dict(beds=beds, baseline_r0=model.r0, h_limit=model.h_limit,
                            w_limit=model.w_limit, saddle_I=model.saddle[2],
                            stable_endemic_I=model.endemic[2],
                            baseline_extinction_threshold=1-model.r0))
        for coverage in (.65,.85,1.):
            m1 = model.transmission(coverage)
            for factor in (.9,1.,1.1):
                x0 = model.seed(factor)
                pulse = model.solve(x0,m1,max(GRID),"LSODA",dense=True)
                key = dict(beds=beds, coverage=coverage, seed_factor=factor)

                def evaluate(t):
                    return model.release(pulse.sol(t))

                outcomes = []
                for t in GRID:
                    status, until = evaluate(t)
                    outcomes.append(status)
                    grid_rows.append(dict(key,duration=t,outcome=status,time_after_release=until))
                assert "unresolved" not in outcomes, (key, outcomes)
                indices = [j for j in range(1,len(GRID)) if outcomes[j]!=outcomes[j-1]]
                assert len(indices)==1 and outcomes[0]=="endemic" and outcomes[-1]=="disease_free"
                idx = indices[0]
                lo,hi = GRID[idx-1],GRID[idx]
                while hi-lo > TOL:
                    mid = (hi+lo)/2
                    status,_ = evaluate(mid)
                    if status == "unresolved":
                        raise RuntimeError((key,mid,"unresolved bisection"))
                    if status == "disease_free":
                        hi = mid
                    else:
                        lo = mid
                brackets.append(dict(key,last_endemic=lo,first_disease_free=hi,
                                     bracket_width=hi-lo, grid_transitions=len(indices)))
                for t, assumed in ((lo,"endemic"),(hi,"disease_free")):
                    alt = model.solve(x0,m1,t,"DOP853",strict=True).y[:,-1]
                    status, tp = model.release(alt,method="DOP853",strict=True)
                    assert status == assumed, (key,t,status,assumed)
                    checks.append(dict(key,duration=t,outcome=status,time_after_release=tp,
                                       release_state_max_difference=np.max(np.abs(alt-pulse.sol(t)))))
            print(beds,coverage,"checked",flush=True)
    save(out/"sampled_durations.csv",grid_rows)
    save(out/"duration_brackets.csv",brackets)
    save(out/"solver_checks.csv",checks)
    save(out/"baseline_certificates.csv",details)
    save(out/"equal_effort.csv",equal_effort(p))
    assert len(grid_rows)==27*len(GRID) and len(brackets)==27 and len(checks)==54
    (out/"manifest.json").write_text(json.dumps(dict(
        config=args.config.name, duration_grid=GRID, followup_cap=CAP, requested_width=TOL,
        python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
        classifying_solver="LSODA", endpoint_solver="DOP853",
        primary_rtol=3e-9, primary_atol=2e-10, check_rtol=8e-11, check_atol=1e-12,
        caveat="Finite bracket around the observed switch; no assertion of global monotonicity."
    ),indent=2)+"\n")


if __name__ == "__main__":
    main()
