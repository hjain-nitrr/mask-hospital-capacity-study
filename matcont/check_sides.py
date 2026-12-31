"""Check the Fig 6C-D phase trajectories against an independent integrator."""
from pathlib import Path
import json,sys
from scipy.integrate import solve_ivp
from scipy.io import loadmat
import numpy as np
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'dynamics'))
from hopf_checks import model
data=base/'matcont/results'
p=json.loads((base/'campaign/data/configuration.json').read_text())['parameters']
f,J,eq,R,_=model(.0039,p)
m=1.07*.81*(.281+.39)/1200
z=np.loadtxt(base/'continuation/results/shooting.csv',delimiter=',',skiprows=1)
a=np.loadtxt(data/'sides.csv',delimiter=',',skiprows=1)
for j,row in enumerate(a,1):
    d=loadmat(data/f'sides{j}.mat',simplify_cells=True)
    e=d['e']
    assert np.max(np.abs(f(e,m)))<1e-9
    v=e+row[0]*(z[0,:4]-e)
    assert np.max(abs(v-row[1:5]))<1e-9
    t=np.arange(0,12000.125,.25)
    sol=solve_ivp(lambda t,x:f(x,m),(0,12000),v,method='DOP853',rtol=2e-11,atol=2e-12,t_eval=t)
    assert sol.success and sol.y.min()>0 and max(sol.y[3])<100
    y=sol.y[2,t>=11000]
    err=max(abs(y.min()-row[5]),abs(y.max()-row[6]))
    X=np.vstack([d['S'],d['I']])
    gap=np.max(abs(X-sol.y[[0,2],:len(d['T'])]))
    print('scale, last-interval error, S-I projection error',row[0],err,gap)
    assert err<1e-3 and gap<1e-3
    if j==1:assert max(abs(y-e[2]))<.01
    else:assert abs(max(y)-z[1,2])<.01
for j in (3,5):
    d=loadmat(data/f'range{j}.mat',simplify_cells=True)
    r=np.loadtxt(base/f'matcont/hom_data/cycles{j}.csv',delimiter=',',skiprows=1)
    assert np.max(abs(d['R']-r[d['ix']-2,1]))<1e-12
    assert np.all(d['peak']>d['low']) and np.min(d['low'])>0
    print('extension',j,d['R'][0],d['R'][-1],max(d['peak']))

