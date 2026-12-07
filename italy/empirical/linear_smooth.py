"""Fair admission comparison: same smooth transmission, remove bed saturation only."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
import pilot_smooth as smooth
base=smooth.base
saved_rhs=base.rhs
def rhs(t,y,p,variant,bed,rho):
    if variant=='smooth_linear':
        pp=p.copy();pp[0]=p[0]*np.exp(-p[5]*t)
        return smooth.original_rhs(t,y,pp,'linear_admission',bed,rho)
    return saved_rhs(t,y,p,variant,bed,rho)
base.rhs=rhs
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',required=True);args=ap.parse_args()
    out=Path(args.output);out.mkdir(exist_ok=True,parents=True)
    if (out/'linear_smooth_fit.json').exists():raise FileExistsError(out)
    lo=np.r_[base.LOW,np.log(.000001)];hi=np.r_[base.HIGH,np.log(.08)]
    guess=np.log(json.loads((base.ROOT/'pilot_02/smooth_fit.json').read_text())['parameters'])
    def residual(x):
        c,h,_=base.predict(x,'smooth_linear',50000*base.SCALE,.25,base.TRAIN)
        return np.r_[(c-base.CASES[:base.TRAIN])/base.WEIGHTS[0],(h-base.HOSP[:base.TRAIN])/base.WEIGHTS[1]]
    rng=np.random.default_rng(4047);sols=[]
    for j in range(6):
        x=guess if j==0 else guess+rng.normal(0,.7,len(guess))
        sols.append(least_squares(residual,np.clip(x,lo+1e-6,hi-1e-6),bounds=(lo,hi),max_nfev=200,ftol=3e-7,xtol=3e-7,gtol=3e-7))
    best=min(sols,key=lambda s:2*s.cost)
    c,h,z=base.predict(best.x,'smooth_linear',50000*base.SCALE,.25,strict=True)
    cc,hh,_=base.predict(best.x,'smooth_linear',50000*base.SCALE,.25,strict=True,method='DOP853')
    rel=max(np.max(abs(c-cc))/c.max(),np.max(abs(h-hh))/h.max())
    assert rel<1e-5 and z[:4].min()>-1e-7
    rec={'variant':'smooth_linear','parameters':np.exp(best.x).tolist(),'loss':float(2*best.cost),'optimizer_success':bool(best.success),
         'solver_max_relative':float(rel),'multistart_losses':[float(2*s.cost) for s in sols],**base.scores(c,h)}
    (out/'linear_smooth_fit.json').write_text(json.dumps(rec,indent=2))
    import csv
    with open(out/'linear_smooth_predictions.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['date','cases','hospital'])
        for j,d in enumerate(base.DATES):w.writerow([d,c[j]/base.SCALE,h[j]/base.SCALE])
    print(json.dumps(rec),flush=True)
if __name__=='__main__':main()
