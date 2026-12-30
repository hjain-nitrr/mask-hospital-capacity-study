"""Cross-check Fig 7E-F with a second integrator. Run from repository root."""
from pathlib import Path
import json,sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.io import loadmat
sys.path.insert(0,str(Path('dynamics').resolve()))
from hopf_checks import model
p=Path('matcont/results')
cfg=json.loads(Path('campaign/data/configuration.json').read_text())['parameters']
f,J,eq,R,_=model(.01,cfg)
a=loadmat(p/'section075.mat',simplify_cells=True)
assert abs(a['R']-.75)<1e-7
m=.81*1.281*a['R']/1200
def rhs(t,y):
    return np.r_[f(y[:4],m),(J(y[:4],m)@y[4:].reshape(4,4)).ravel()]
x=a['z'][:,0]
sol=solve_ivp(rhs,(0,a['T']),np.r_[x,np.eye(4).ravel()],method='DOP853',rtol=2e-12,atol=1e-13)
end=sol.y[:,-1]
mu=np.linalg.eigvals(end[4:].reshape(4,4))
rho=max(abs(np.delete(mu,np.argmin(abs(mu-1)))))
print('Return error and multiplier modulus:',max(abs(x-end[:4])),rho)
assert sol.success and max(abs(x-end[:4]))<1e-5 and abs(rho-a['rho'])<1e-5 and rho>1
cert=np.genfromtxt(p/'certificate.csv',names=True,delimiter=',')
for j,r in enumerate([.75,1.12],1):
    m=.81*1.281*r/1200
    for l,s in enumerate([660,840],1):
        t,S,I=np.loadtxt(p/f'phase{j}{l}.csv',delimiter=',').T
        sol=solve_ivp(lambda t,y:f(y,m),(0,3000),[s,12,35,94],method='DOP853',rtol=5e-12,atol=2e-13,t_eval=t)
        err=np.max(abs(sol.y[[0,2]]-np.array([S,I])))
        print('R0, S0, max trajectory difference:',r,s,err)
        assert sol.success and err<1e-4
        if (j,l)==(1,2):
            y=sol.y[:,np.argmin(abs(t-cert['day']))];h0=1.281*(1-r)/.01;W=y[2]+.8*y[1]/.81
            assert y[3]<h0 and W<.012535*h0/(.01*(100-h0))
            assert abs(y[3]-cert['H'])<1e-5 and abs(W-cert['W'])<1e-5
