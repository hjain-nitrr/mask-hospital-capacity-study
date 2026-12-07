"""A prespecified second pilot after constant/step transmission failed validation.
No validation observation enters parameter estimation. Reuses the first pilot unchanged.
"""
import argparse,csv,json,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
import pilot_real_data as base

original_rhs=base.rhs
def smooth_rhs(t,y,pars,variant,bed,rho):
    if variant=='smooth_transmission':
        p=pars.copy();p[0]=pars[0]*np.exp(-pars[5]*t)
        return original_rhs(t,y,p,'limited_capacity',bed,rho)
    return original_rhs(t,y,pars,variant,bed,rho)
base.rhs=smooth_rhs

def fit(bed,rho,starts=8,initial=None):
    lo=np.r_[base.LOW,np.log(.000001)];hi=np.r_[base.HIGH,np.log(.08)]
    guess=np.log([.5,.05,.07,base.CASES[0]/rho/base.SIGMA,base.H0/.2,.015]) if initial is None else initial
    rng=np.random.default_rng(3047)
    def residual(x):
        c,h,_=base.predict(x,'smooth_transmission',bed,rho,base.TRAIN)
        return np.r_[(c-base.CASES[:base.TRAIN])/base.WEIGHTS[0],(h-base.HOSP[:base.TRAIN])/base.WEIGHTS[1]]
    sols=[]
    for j in range(starts):
        x=guess if j==0 else guess+rng.normal(0,.7,len(guess))
        x=np.clip(x,lo+1e-6,hi-1e-6)
        sols.append(least_squares(residual,x,bounds=(lo,hi),max_nfev=200,ftol=3e-7,xtol=3e-7,gtol=3e-7))
    return min(sols,key=lambda s:2*s.cost),[{'loss':float(2*s.cost),'success':bool(s.success),'nfev':s.nfev} for s in sols]

def independent_reference(logpars,bed,rho):
    # Independently written in raw person counts, no calls to the fitted RHS.
    beta,alpha,ch,e0,i0,q=np.exp(logpars);pop=60000000.;h0=base.H0/base.SCALE
    def f(t,y):
        s,e,i,h,c=y
        infection=beta*np.exp(-q*t)*s*i/pop
        admission=alpha*(1-h/(bed/base.SCALE))*i
        return [base.MU*pop-infection+base.RECOVERY*i+(ch-base.DH-base.MU)*h-base.MU*s,
                infection-(base.SIGMA+base.MU)*e,
                base.SIGMA*e-admission-(base.RECOVERY+base.DI+base.MU)*i,
                admission-ch*h,rho*base.SIGMA*e]
    e0/=base.SCALE;i0/=base.SCALE
    z=solve_ivp(f,(0,56),[pop-e0-i0-h0,e0,i0,h0,0.],t_eval=np.arange(57),method='DOP853',rtol=1e-10,atol=1e-8)
    assert z.success
    return np.diff(z.y[4])*base.SCALE,z.y[3,1:]*base.SCALE

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',required=True);args=ap.parse_args()
    out=Path(args.output);out.mkdir(exist_ok=True,parents=True)
    if (out/'smooth_fit.json').exists():raise FileExistsError(out)
    best,multi=fit(50000*base.SCALE,.25)
    c,h,states=base.predict(best.x,'smooth_transmission',50000*base.SCALE,.25,strict=True)
    cr,hr=independent_reference(best.x,50000*base.SCALE,.25)
    relative=max(np.max(abs(c-cr))/max(c.max(),1e-9),np.max(abs(h-hr))/max(h.max(),1e-9))
    assert relative<1e-5 and states[:4].min()>=-1e-7 and states[3].max()<=50000*base.SCALE+1e-5
    record={'variant':'smooth_transmission','parameters':np.exp(best.x).tolist(),'parameter_order':['beta0','alpha','hospital_total_exit','E0','I0','q'],
            'loss':float(2*best.cost),'optimizer_success':bool(best.success),'multistart':multi,'independent_raw_count_reference_max_relative':float(relative),**base.scores(c,h)}
    scenarios=[]
    for rho in [.1,.25,.5]:
        for beds in [40000,50000,75000]:
            b,m=fit(beds*base.SCALE,rho,starts=3,initial=best.x)
            c1,h1,_=base.predict(b.x,'smooth_transmission',beds*base.SCALE,rho,strict=True)
            scenarios.append({'rho':rho,'beds':beds,'parameters':np.exp(b.x).tolist(),'loss':float(2*b.cost),'success':bool(b.success),**base.scores(c1,h1)})
    with open(out/'smooth_predictions.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['date','cases','hospital'])
        for j,d in enumerate(base.DATES):w.writerow([d,c[j]/base.SCALE,h[j]/base.SCALE])
    (out/'smooth_fit.json').write_text(json.dumps(record,indent=2))
    (out/'smooth_sensitivity.json').write_text(json.dumps(scenarios,indent=2))
    print(json.dumps(record),flush=True)

if __name__=='__main__':main()
