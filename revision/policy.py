"""Re-evaluate fixed 2020 schedules. Run python revision/policy.py reruns/fit after fit.py."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
root=Path(__file__).resolve().parents[1]
emp=root/'italy/empirical'
pol=json.loads((emp/'feasible_06/policies.json').read_text())
fit=json.loads((emp/'validation_05/results.json').read_text())['windows']
raw=pd.read_csv(emp/'italy_national_raw.csv')
def integrate(w,pars,x,hazard,mode,method):
 theta,alpha,c,e,i,q=pars
 mu=1/(80*365); population=60000000; h=fit[w]['initial_occupancy']
 if mode=='fixed_recovery': c+=hazard-.005
 rh=c-mu-hazard
 assert rh>0
 y=[population-600*(e+i)-h,e*600,i*600,h,0.,0.,0.]
 for j,(u,v) in enumerate(zip(x['prevention'],x['bed_fraction'])):
  cap=50000+10000*v
  def f(t,y):
   S,E,I,H=y[:4]; new=theta*np.exp(-q*t)*(1-u)*S*I/population
   adm=alpha*(cap-H)*I/50000
   return mu*(population-S)-new+I/7+rh*H,new-(.25+mu)*E,.25*E-(1/7+.0005+mu)*I-adm,adm-c*H,I,H,.0005*I+hazard*H
  sol=solve_ivp(f,(j*7,j*7+7),y,method=method,rtol=1e-11,atol=1e-10,max_step=.5)
  assert sol.success and np.min(sol.y[:4])>=0 and sol.y[3].max()<=cap
  y=sol.y[:,-1]
 assert abs(.0005*y[4]+hazard*y[5]-y[6])<1e-6
 return y[4:]
def main(out):
 profile=pd.read_csv(out/'profile.csv')
 mortality=[];diagnostic=[];cost=[];front=[];sens=[]
 for wave in ['spring','autumn']:
  rates=fit[wave]['fits']['smooth_limited']['parameters']
  window=raw[raw.data.str[:10].between(fit[wave]['initial_date'],fit[wave]['dates'][1])]
  assert len(window)==57
  obs=window.deceduti.iloc[42]-window.deceduti.iloc[0]
  items=[p for p in pol if p['bed_weight']==1 and p['wave']==wave]
  def evaluate(pars,x,h,mode):
   a,b=[integrate(wave,pars,x,h,mode,m) for m in ('DOP853','RK45')]
   err=np.max(abs(a/b-1))
   assert err<1e-8
   return a,err
  for g in [.04,.09]:
   plans={x['policy']:x for x in items if x['budget']==g}
   assert len(plans)==6
   for mode,ratio in [('fixed_exit',10),('fixed_exit',1),('fixed_exit',.5),('fixed_recovery',1),('fixed_recovery',.5)]:
    for tag in ['none','prevention_only','beds_only','joint']:
     x=plans[tag]
     a,err=evaluate(rates,x,ratio*.0005,mode)
     if tag=='none':
      orig=a
      if g==.04:diagnostic.append(dict(wave=wave,mode=mode,xi=ratio,reported=obs,model_deaths=a[2]))
     if ratio==10:assert abs(a[:2].sum()-x['burden'])<.01
     diff=a-orig
     mortality.append(dict(wave=wave,g=g,mode=mode,xi=ratio,policy=tag,I_days=a[0],H_days=a[1],deaths=a[2],delta_deaths=diff[2],delta_I=diff[0],delta_H=diff[1],percent_J_saved=-100*diff[:2].sum()/orig[:2].sum(),solver_diff=err))
   for r in profile.query("wave==@wave and model=='smooth_limited' and days!='free'").itertuples():
    pars=[r.theta,r.alpha,r.c,r.E0,r.I0,r.q]
    for tag in ['none','prevention_only','beds_only','joint']:
     a,err=evaluate(pars,plans[tag],.005,'fixed_exit')
     if tag=='none':ref=a
     sens.append(dict(wave=wave,g=g,days=r.days,policy=tag,J=sum(a[:2]),percent_J_saved=100*(1-sum(a[:2])/sum(ref[:2])),delta_deaths=a[2]-ref[2],solver_diff=err))
   for tag in ['none','prevention_only','beds_only','joint','front_loaded','uniform']:
    x=plans[tag]
    U=70*sum(x['prevention']);V=70*sum(x['bed_fraction'])
    a,err=evaluate(rates,x,.005,'fixed_exit')
    if tag=='none':
     J0=sum(a[:2]);continue
    d=J0-sum(a[:2])
    assert abs(x['burden']-sum(a[:2]))<.01
    cost.append(dict(wave=wave,g=g,policy=tag,U=U,V=V,effect=d,ACER_1=1000*(U+V)/d))
  for price in [.001,.01,.1,1,10]:
   for group in ['expanded','restricted']:
    opts=[(0.,0.,'none')]+[(r['effect'],r['U']+price*r['V'],r['policy']+'_'+str(r['g'])) for r in cost if r['wave']==wave and (group=='expanded' or r['policy'] not in ['front_loaded','uniform'])]
    hull=[]
    for z in sorted(opts):
     while hull and hull[-1][1]>=z[1]:hull.pop()
     while len(hull)>1:
      a,b=hull[-2:]
      if (b[1]-a[1])*(z[0]-b[0])<(z[1]-b[1])*(b[0]-a[0]):break
      hull.pop()
     hull.append(z)
    for e,c,n in opts:
     lo=max([0]+[(c-v)/(e-u) for u,v,_ in opts if u<e])
     hi=min([np.inf]+[(c-v)/(e-u) for u,v,_ in opts if u>e])
     assert ((e,c,n) in hull)==(lo<hi)
    for (e,c,n),(ee,cc,nn) in zip(hull,hull[1:]):
     front.append(dict(wave=wave,p=price,comparison=group,previous=n,policy=nn,extra_cost=cc-c,extra_days=ee-e,ICER_1000=1000*(cc-c)/(ee-e)))
 for tag,rows in [('mortality',mortality),('deaths_check',diagnostic),('exit_schedules',sens),('cost',cost),('frontier',front)]:
  pd.DataFrame(rows).to_csv(out/(tag+'.csv'),index=False,lineterminator='\n')
 print('Mortality rows',len(mortality),'residence time checks',len(sens),'comparators excluding baseline',len(cost),'incremental steps',len(front))
if __name__=='__main__':main(Path(sys.argv[1]))

