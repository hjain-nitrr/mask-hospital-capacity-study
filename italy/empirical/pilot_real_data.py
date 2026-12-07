"""Bounded empirical pilot. Run from workspace; outputs must be a new directory.

The original manuscript and its numerical assets are never modified.
"""
import argparse, csv, datetime as dt, hashlib, json, platform, sys, time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
import scipy

ROOT = Path(__file__).resolve().parent
SCALE = 100000 / 60000000  # explicitly rounded reference population; not fitted
N = 100000.0
SIGMA, RECOVERY, DI, DH, MU = .25, 1/7, .0005, .005, 1/(80*365)
BREAK = 13.0  # 22 March, fixed before fitting; no attribution to masks
LOW = np.log([.015, .0005, .01, .01, .01])
HIGH = np.log([1.5, 1., .3, 5000., 5000.])

def read_data():
    rows = list(csv.DictReader(open(ROOT/'italy_national_raw.csv', encoding='utf-8-sig')))
    base = next(r for r in rows if r['data'][:10] == '2020-03-09')
    rows = [r for r in rows if '2020-03-10' <= r['data'][:10] <= '2020-05-04']
    dates = [r['data'][:10] for r in rows]
    cases = np.array([float(r['nuovi_positivi']) for r in rows]) * SCALE
    hosp = np.array([float(r['totale_ospedalizzati']) for r in rows]) * SCALE
    assert len(rows) == 56 and len(set(dates)) == 56
    assert all((dt.date.fromisoformat(dates[i+1])-dt.date.fromisoformat(dates[i])).days == 1 for i in range(55))
    assert np.all(cases >= 0) and np.all(hosp >= 0)
    assert all(float(r['totale_ospedalizzati']) == float(r['ricoverati_con_sintomi']) + float(r['terapia_intensiva']) for r in rows)
    previous = float(base['totale_casi'])
    for r in rows:
        assert float(r['nuovi_positivi']) == float(r['totale_casi']) - previous
        previous = float(r['totale_casi'])
    return dates, cases, hosp, float(base['totale_ospedalizzati'])*SCALE

DATES, CASES, HOSP, H0 = read_data()
TRAIN = 42
WEIGHTS = np.array([CASES[:TRAIN].mean(), HOSP[:TRAIN].mean()])

def rhs(t, y, pars, variant, bed, rho):
    beta, alpha, ch = pars[:3]
    if variant == 'changing_transmission' and t >= BREAK:
        beta = pars[5]
    s,e,i,h,c = y
    admission = alpha*i if variant == 'linear_admission' else alpha*(1-h/bed)*i
    inc = beta*s*i/N
    return [MU*N-inc+RECOVERY*i+(ch-DH-MU)*h-MU*s,
            inc-(SIGMA+MU)*e,
            SIGMA*e-admission-(RECOVERY+DI+MU)*i,
            admission-ch*h, rho*SIGMA*e]

def predict(logpars, variant, bed, rho, days=56, strict=False, method='RK45'):
    pars = np.exp(logpars)
    e0,i0 = pars[3:5]
    y0 = [N-e0-i0-H0,e0,i0,H0,0.]
    cuts = [0., BREAK, float(days)] if variant == 'changing_transmission' else [0.,float(days)]
    full = np.empty((5,days+1)); full[:,0]=y0
    for left,right in zip(cuts[:-1],cuts[1:]):
        grid = np.arange(int(left),int(right)+1,dtype=float)
        sol = solve_ivp(lambda t,y: rhs(t,y,pars,variant,bed,rho), (left,right), y0,
                        t_eval=grid, method=method,rtol=1e-8 if strict else 3e-6,
                        atol=1e-10 if strict else 1e-8)
        if not sol.success or sol.y.shape[1] != len(grid):
            raise RuntimeError('ODE integration failed')
        full[:,grid.astype(int)]=sol.y
        y0=sol.y[:,-1]
    cases=np.diff(full[4]); hosp=full[3,1:]
    if not np.all(np.isfinite(full)): raise RuntimeError('nonfinite states')
    return cases,hosp,full

def fit(variant, bed, rho, starts, seed, target=None, initial=None):
    lo,hi=LOW.copy(),HIGH.copy()
    if variant=='changing_transmission':
        lo=np.r_[lo,np.log(.005)]; hi=np.r_[hi,np.log(1.5)]
    target=target if target is not None else (CASES[:TRAIN],HOSP[:TRAIN])
    def residual(x):
        try:
            c,h,_=predict(x,variant,bed,rho,TRAIN)
            return np.r_[(c-target[0])/WEIGHTS[0],(h-target[1])/WEIGHTS[1]]
        except (ValueError,RuntimeError,FloatingPointError):
            return np.full(2*TRAIN,1e6)
    rng=np.random.default_rng(seed)
    guess=np.log([.3,.05,.06,max(CASES[0]/rho/SIGMA,.1),max(H0/.2,.1)])
    if variant=='changing_transmission':guess=np.r_[guess,np.log(.12)]
    if initial is not None:guess=initial.copy()
    solutions=[]
    for j in range(starts):
        x=guess if j==0 else guess+rng.normal(0,.75,len(guess))
        x=np.clip(x,lo+1e-6,hi-1e-6)
        result=least_squares(residual,x,bounds=(lo,hi),max_nfev=180,ftol=3e-7,xtol=3e-7,gtol=3e-7)
        solutions.append(result)
    best=min(solutions,key=lambda r:2*r.cost)
    return best, [{'loss':float(2*s.cost),'success':bool(s.success),'nfev':s.nfev} for s in solutions]

def scores(c,h):
    out={}
    for prefix,sl in [('train',slice(0,TRAIN)),('test',slice(TRAIN,None))]:
        for name,obs,pred,k in [('cases',CASES,c,0),('hospital',HOSP,h,1)]:
            out[f'{prefix}_{name}_rmse_count']=float(np.sqrt(np.mean((obs[sl]-pred[sl])**2))/SCALE)
            out[f'{prefix}_{name}_nrmse']=float(np.sqrt(np.mean((obs[sl]-pred[sl])**2))/WEIGHTS[k])
    return out

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',required=True);ap.add_argument('--starts',type=int,default=6)
    args=ap.parse_args();out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
    if (out/'fit_results.json').exists(): raise FileExistsError('Refusing to overwrite a completed run')
    results=[];preds={};fits={};t0=time.time()
    for variant in ['linear_admission','limited_capacity','changing_transmission']:
        best,multi=fit(variant,50000*SCALE,.25,args.starts,1047)
        c,h,states=predict(best.x,variant,50000*SCALE,.25,strict=True)
        cf,hf,_=predict(best.x,variant,50000*SCALE,.25,strict=True,method='DOP853')
        checks={'min_state':float(states[:4].min()),'max_occupancy':float(states[3].max()/SCALE),
                'solver_max_relative':float(max(np.max(abs(c-cf))/max(c.max(),1e-9),np.max(abs(h-hf))/max(h.max(),1e-9)))}
        if variant!='linear_admission':assert states[3].max() <= 50000*SCALE+1e-5
        assert states[:4].min() >= -1e-7 and checks['solver_max_relative']<1e-4
        rec={'variant':variant,'parameters':np.exp(best.x).tolist(),'parameter_order':['beta_pre','alpha','hospital_total_exit','E0','I0']+(['beta_post'] if len(best.x)==6 else []),
             'loss':float(2*best.cost),'optimizer_success':bool(best.success),'multistart':multi,'checks':checks,**scores(c,h)}
        results.append(rec);preds[variant]=(c,h);fits[variant]=best.x
        print(json.dumps(rec),flush=True)
    c=np.full(56,CASES[TRAIN-7:TRAIN].mean());h=np.full(56,HOSP[TRAIN-7:TRAIN].mean())
    results.append({'variant':'last_7_day_mean',**scores(c,h)});preds['last_7_day_mean']=(c,h)
    scenarios=[]
    for rho in [.1,.25,.5]:
        for beds in [40000,50000,75000]:
            best,multi=fit('changing_transmission',beds*SCALE,rho,3,2047,initial=fits['changing_transmission'])
            c,h,states=predict(best.x,'changing_transmission',beds*SCALE,rho,strict=True)
            scenarios.append({'rho':rho,'beds':beds,'parameters':np.exp(best.x).tolist(),'loss':float(2*best.cost),'success':bool(best.success),**scores(c,h)})
    with open(out/'daily_predictions.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['date','split','observed_cases','observed_hospital']+[v+'_'+x for v in preds for x in ['cases','hospital']])
        for i,d in enumerate(DATES):w.writerow([d,'train' if i<TRAIN else 'test',CASES[i]/SCALE,HOSP[i]/SCALE]+[a[i]/SCALE for pair in preds.values() for a in pair])
    config={'data_source':'https://github.com/pcm-dpc/COVID-19','downloaded_file_sha256':hashlib.sha256((ROOT/'italy_national_raw.csv').read_bytes()).hexdigest(),
            'window':['2020-03-10','2020-05-04'],'training_end':'2020-04-20','heldout_days':14,'initial_state_date':'2020-03-09',
            'reference_population':60000000,'reporting_fraction_primary':.25,'beds_primary_scenario':50000,'fixed':{'sigma':SIGMA,'r':RECOVERY,'mu_i':DI,'hospital_disease_death_rate':DH,'mu':MU},
            'transmission_change_date':'2020-03-22','objective':'sum of squared residuals separately divided by each training-series mean; not an independent-data likelihood',
            'warnings':['Beds and reporting fractions are sensitivity assumptions, not measured or inferred capacities or reporting rates.','Transmission changes combine all behavior, interventions, and reporting; no causal mask attribution.','The immediate-return recovery assumption limits COVID-19 interpretation.','Hospital occupancy is not hospital admissions.','No monetary cost or monetary optimal-control claim is estimated.'],
            'runtime_seconds':time.time()-t0,'software':{'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform()}}
    (out/'fit_results.json').write_text(json.dumps(results,indent=2))
    (out/'capacity_reporting_sensitivity.json').write_text(json.dumps(scenarios,indent=2))
    (out/'configuration.json').write_text(json.dumps(config,indent=2))
    print('COMPLETE',out,flush=True)

if __name__=='__main__':main()
