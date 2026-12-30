"""Run at the repository root. Check published MatCont data against independent solvers."""
from pathlib import Path
import json
import numpy as np
from scipy.io import loadmat
from scipy.interpolate import PchipInterpolator

p=Path('matcont/results')
d=loadmat(p/'plot_data.mat',simplify_cells=True)
h=d['hopf']
ref=json.loads(Path('dynamics/hopf/hopf_points.json').read_text())
r=np.array([[q[x] for x in ('kappa','R0','infectious','frequency','l1')] for q in ref])
np.testing.assert_allclose(h[:,[0,1,2,3,5]],r,atol=1e-11,rtol=1e-8)
assert np.max(abs(h[:,1]-r[:,1]))<1e-9
assert np.allclose(h[:,4]/h[:,3],h[:,5])
for e in d['eq']:
    y=e['X'];k=e['k']
    S,E,I,H,R=y
    m=R*.81*(.281+100*k)/1200
    v=k*(100-H)*I
    resid=np.array([15-m*S*I+.021*I+.00251*H-.01*S,m*S*I-.81*E,.8*E-.281*I-v,v-.012535*H])
    assert np.max(abs(resid))<1e-7
    assert (y>0).all() and np.all(H<100)
    df=e['df']
    assert df[4,0]<.30 and df[4,-1]>1.25 and np.all(np.diff(df[4])>0)
    assert np.allclose(df[:4],np.array([[1500],[0],[0],[0]]))
a,b,c,f,g=d['lc']
for u in (a,b,c):
    assert np.all(u['rho'][1:]<1)
assert np.all(g['rho'][1:]>1)
idx=int(f['lp'])-1
assert np.all(f['rho'][1:idx]>1) and np.all(f['rho'][idx+1:]<1)
assert f['R'][idx]==np.max(f['R'])
assert np.max(abs(np.diff(d['fold'][:,1])))<1e-8
assert np.max(abs(np.diff(d['fold'][:,2])))<1e-6
assert abs(c['R'][-1]-.998078228)<1e-6
shoot=np.genfromtxt('continuation/results/shooting.csv',names=True,delimiter=',')
for pair in (d['checks'][:2],d['checks'][-2:]):
    np.testing.assert_allclose(pair[:,2],1.07,atol=1e-8,rtol=0)
    for j,name,tol in [(3,'period',1e-5),(4,'I',1e-3),(6,'rho',1e-6)]:
        np.testing.assert_allclose(pair[:,j],shoot[name],atol=tol,rtol=0)
# Compare the peak and trough on the overlap between the two MatCont runs.
assert np.all(np.diff(a['R'])>0) and np.all(np.diff(b['R'])<0)
for key in ('peak','low'):
    y1=PchipInterpolator(a['R'][1:],a[key][1:])(.978)
    y2=PchipInterpolator(b['R'][:0:-1],b[key][:0:-1])(.978)
    assert abs(y1-y2)<.002
    print(key,'at the join:',y1,y2)
print('Hopf R0 maximum difference',max(abs(h[:,1]-r[:,1])))
print('LPC at two mesh sizes:',d['fold'][:,:3])
print('MatCont and shooting checks passed.')
