"""Run from the replication root: python revision/fit.py reruns/fit."""
from pathlib import Path
import sys,json,csv
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
base=Path(__file__).resolve().parent
emp=base.parent/'italy/empirical'
sys.path.insert(0,str(emp))
import validate_two_waves as v
def main(out):
 out.mkdir(exist_ok=True,parents=True)
 old=json.loads((emp/'validation_05/results.json').read_text())
 profiles=[];scores=[];predictions=[];grid=[]
 rng=np.random.default_rng(641064)
 for wave,(start,end) in dict(**v.WINDOWS,check=('2021-03-10','2021-05-04')).items():
  f=emp/'italy_national_raw.csv' if wave!='check' else base/'italy_2021.csv'
  with f.open(encoding='utf-8-sig') as fh:
   rows,y=v.load_window(list(csv.DictReader(fh)),start,end)
  v.BASE.H0=int(rows[0]['totale_ospedalizzati'])*v.BASE.SCALE
  train=y[:42];weights=train.mean(axis=0)
  center=np.log([.38,.045,.075,max(.01,train[0,0]/(v.RHO*v.BASE.SIGMA)),max(.01,v.BASE.H0/.15),.024])
  starts=[center]+[center+rng.normal(0,.65,6) for _ in range(7)]
  # Keep identical seeds for the two original fits (48 block samples per period).
  for i in range(48):v.block_indices(rng)
  def record(name,yp):
   metrics=v.rmses(y[42:],yp[42:])
   scores.append(dict(wave=wave,model=name,rmse_cases=metrics[0],rmse_H=metrics[1]))
   if wave=='check':
    for t,(a,b) in enumerate(zip(y[42:]/v.BASE.SCALE,yp[42:]/v.BASE.SCALE)):
     predictions.append(dict(date=rows[t+43]['data'][:10],method=name,cases=round(a[0]),H=round(a[1]),forecast_cases=b[0],forecast_H=b[1]))
  record('mean7',np.tile(train[-7:].mean(axis=0),(56,1)))
  z=np.polyfit(np.arange(28,42),train[-14:],1)
  record('trend14',np.maximum(0,np.arange(56)[:,None]*z[0]+z[1]))
  for name,variant in v.MODELS.items():
   best=v.fit(variant,train,weights,starts)
   assert best.success
   x=best.x
   yp=v.predictions(x,variant,strict=True)
   alt=v.predictions(x,variant,strict=True,method='DOP853')
   delta=(abs(yp-alt).max(axis=0)/abs(yp).max(axis=0)).max()
   assert delta<1e-5
   record(name,yp)
   if wave!='check':
    ref=old['windows'][wave]['fits'][name]
    np.testing.assert_allclose(np.exp(x),ref['parameters'],rtol=.001)
   print(wave,name,2*best.cost,np.exp(x),scores[-1],flush=True)
   def store(days,X,loss,ns):
    a,b,c,e,i,q=np.exp(X)
    profiles.append(dict(wave=wave,model=name,days=days,theta=a,alpha=b,c=c,E0=e,I0=i,q=q,sse=loss,ratio=loss/(2*best.cost),converged=ns,solver_diff=delta if days=='free' else ''))
   store('free',x,2*best.cost,'')
   if wave=='check':continue
   for days in (5,10,20,40,60):
    def vec(z):return np.insert(z,2,-np.log(days))
    def err(z):return ((v.predictions(vec(z),variant,42)-train)/weights).ravel()
    lo,hi=(np.delete(a,2) for a in [v.LOW,v.HIGH])
    fits=[least_squares(err,np.clip(np.delete(a,2),lo+1e-7,hi-1e-7),bounds=(lo,hi),max_nfev=180,ftol=1e-7,xtol=1e-7,gtol=1e-7) for a in [x,starts[0],starts[1]]]
    ok=[a for a in fits if a.success]
    assert ok
    sol=min(ok,key=lambda a:a.cost)
    store(days,vec(sol.x),sol.cost*2,len(ok))
  print('Finished',wave,flush=True)
 boot=pd.read_csv(emp/'validation_05/bootstrap.csv')
 lo,hi=old['bounds']
 for (wave,model),d in boot.groupby(['wave','model']):
  assert len(d)==48
  for j,k in enumerate(old['parameter_order']+['mean_days']):
   a=1/d.hospital_exit if k=='mean_days' else d[k]
   hits=sum((abs(np.log(a/lo[j]))<1e-4)|(abs(np.log(a/hi[j]))<1e-4)) if j<6 else ''
   grid.append(dict(wave=wave,model=model,variable=k,p10=a.quantile(.1),median=a.median(),p90=a.quantile(.9),bounds=hits))
 for name,arr in [('profile',profiles),('refits',grid),('errors',scores),('check_2021',predictions)]:
  pd.DataFrame(arr).to_csv(out/(name+'.csv'),index=False,lineterminator='\n')
if __name__=='__main__':main(Path(sys.argv[1]))

