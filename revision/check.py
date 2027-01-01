"""Check archived and new outputs. Run python revision/check.py reruns/fit."""
from pathlib import Path
import hashlib,json,sys
import numpy as np
import pandas as pd
p=Path(__file__).resolve().parent
r=Path(sys.argv[1]);old=p.parent/'italy/empirical'
def read(name):return pd.read_csv(r/(name+'.csv'))
src=pd.read_csv(p/'italy_2021.csv')
assert len(src)==57 and src.data.str[:10].tolist()==pd.date_range('2021-03-09',periods=57).strftime('%Y-%m-%d').tolist()
truth=src.iloc[-14:]
for name,g in read('check_2021').groupby('method'):
 assert g.date.tolist()==truth.data.str[:10].tolist()
 obs=g[['cases','H']].to_numpy()
 np.testing.assert_array_equal(obs,truth[['nuovi_positivi','totale_ospedalizzati']].values)
 err=np.sqrt(np.mean((obs-g[['forecast_cases','forecast_H']].values)**2,axis=0))
 a=read('errors').query("wave=='check' and model==@name")
 np.testing.assert_allclose(err,a[['rmse_cases','rmse_H']].values[0],rtol=1e-10)
profiles=read('profile')
assert len(profiles)==26 and min(profiles.ratio)>.999 and profiles.solver_diff.max()<1e-5
assert len(read('refits'))==28 and len(read('errors'))==12
m=read('mortality')
assert len(m)==80 and m.solver_diff.max()<1e-8
np.testing.assert_allclose(m.delta_deaths,.0005*(m.delta_I+m.xi*m.delta_H),atol=1e-7)
assert all((m[m.policy=='beds_only'].delta_deaths>0)==(m[m.policy=='beds_only'].xi==10))
exit=read('exit_schedules')
assert len(exit)==80 and exit.solver_diff.max()<1e-8
for frame,keys in [(exit,['wave','g','days']),(m,['wave','g','mode','xi'])]:
 v=frame.pivot(index=keys,columns='policy',values='percent_J_saved')
 assert (v.prevention_only>v.beds_only).all()
cost=read('cost')
pol=json.loads((old/'feasible_06/policies.json').read_text())
for i in cost.itertuples():
 group={u['policy']:u for u in pol if u['wave']==i.wave and u['budget']==i.g and u['bed_weight']==1}
 u=group[i.policy]
 assert abs(i.effect-(group['none']['burden']-u['burden']))<.01
 assert abs(i.U-70*sum(u['prevention']))<1e-8 and abs(i.V-70*sum(u['bed_fraction']))<1e-8
front=read('frontier')
prev=pd.read_csv(p.parent/'extension/run1/frontiers.csv')
assert len(prev)==len(front.query("comparison=='restricted'"))==32
for x in prev.itertuples():
 y=front.query("comparison=='restricted' and wave==@x.wave and p==@x.price and policy==@x.strategy")
 assert len(y)==1 and abs(y.ICER_1000.iloc[0]/x.ICER_per_1000-1)<.0001
for wave,g in cost.groupby('wave'):
 # B has the lowest average cost when p is below the threshold.
 # Every remaining schedule has nonnegative slope in p. Check the limiting
 # competitor throughout [0,p_cross] using its zero-price intercept.
 b=g.query("policy=='beds_only'").copy()
 a=g.query("policy!='beds_only'").copy()
 fastest=a.loc[(a.U/a.effect).idxmin()]
 cheapest=b.loc[(b.V/b.effect).idxmin()]
 assert fastest.policy=='front_loaded' and fastest.g==.04 and fastest.V==0 and cheapest.g==.04
 cut=(fastest.U/fastest.effect)/(cheapest.V/cheapest.effect)
 print(wave,'first-step switch price',cut)
 for price in (.001,.01,.1,1,10):
  t=front.query("wave==@wave and comparison=='expanded' and p==@price")
  assert any(t.policy.str.startswith('beds_only'))==(price<cut)
print('2021 outcomes, fixed schedules, mortality identities and comparator sets checked.')

