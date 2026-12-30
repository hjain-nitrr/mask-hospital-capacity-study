"""Periodic BVP along each branch. Run from repository root."""
import sys,json,csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_bvp,solve_ivp
from scipy.optimize import minimize_scalar,brentq
sys.path.insert(0,str(Path('dynamics').resolve()))
from hopf_checks import model
cfg=json.loads(Path('campaign/data/configuration.json').read_text(encoding='utf-8-sig'))['parameters']
roots=json.loads(Path('dynamics/hopf/hopf_points.json').read_text())
def cycles(j,amps,out):
    h=roots[j]; k=h['kappa']
    f,J,eq,R,_=model(k,cfg)
    ie=h['infectious']; T=h['period']; w=h['frequency']
    X,m=eq(ie)
    val,Q=np.linalg.eig(J(X,m)); q=Q[:,np.argmax(val.imag)]; q/=q[2]
    t=np.linspace(0,1,121)
    y=(q[:,None]*np.exp(2j*np.pi*t)).real
    p=np.ones(2); rows=[]; loops=[]
    for target in amps:
        fixed=j<2 or target<0
        if target<0:p[1]=rows[-1][2];target=brentq(lambda i:R(eq(i)[1])-1.07,26,34)
        if fixed and len(rows)==0:p[1]=np.sqrt(abs(target-ie)*6)
        def pars(p):
            return (target,p[1]) if fixed else (ie*p[1],target)
        def fun(t,z,p):
            I,A=pars(p);u,m=eq(I)
            e=m*z[0]*z[2]; v=k*z[3]*z[2]
            return T*p[0]*(J(u,m)@z+A*np.array([-e,e,v,-v]))
        def bc(a,b,p):
            return np.r_[a-b,a[2]-1,fun(0,a,p)[2]/(2*np.pi)]
        sol=solve_bvp(fun,bc,t,y,p,tol=2.e-8,max_nodes=12000)
        if not sol.success:
            raise ValueError((j,target,sol.message))
        y=sol.sol(t);p=sol.p
        period=T*p[0]; I,A=pars(p);assert A>0; x,m=eq(I)
        def orbit(t):return x[:,None]+A*sol.sol(t)
        path=orbit(np.linspace(0,1,2001));peak=I+A
        assert period>0 and np.min(path)>0 and max(path[3])<100 and np.max(path.sum(axis=0))<1500.00001
        assert max(path[2])-peak<1.e-6 and np.sum(np.diff(np.signbit(np.diff(path[2]))))==1
        def aug(t,y):
            return np.r_[f(y[:4],m),(J(y[:4],m)@y[4:].reshape(4,4)).ravel()]
        v=solve_ivp(aug,[0,period],np.r_[path[:,0],np.eye(4).ravel()],method='DOP853',rtol=2e-12,atol=2e-13,t_eval=np.linspace(0,period,201))
        err=np.max(abs(v.y[:4]-path[:,::10]));close=max(abs(v.y[:4,-1]-path[:,0]))
        mult=np.linalg.eigvals(v.y[4:,-1].reshape(4,4))
        idx=np.argmin(abs(mult-1));neutral=abs(mult[idx]-1);rho=max(abs(np.delete(mult,idx)))
        trough=minimize_scalar(lambda tau:x[2]+A*sol.sol(tau)[2],bounds=(0,1),method='bounded',options={'xatol':1e-11}).fun
        assert close<5.e-5 and err<7.e-5 and neutral<.1*abs(rho-1)
        rows.append([j+1,k,A,I,R(m),m,period,peak,trough,rho,neutral,close,err,max(sol.rms_residuals)])
        loops.append(path[[0,2],::10])
        if fixed and j>=2:p[1]=I/ie
        print(j,A,*['%.9g'%u for u in [R(m),trough,period,rho,neutral,close,err]],flush=True)
    np.savez_compressed(out/f'branch{j+1}.npz',SI=np.array(loops))
    return rows
if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for j in range(5):
        amps=[np.linspace(roots[0]['infectious']+.005,7.10,29),
              np.linspace(roots[1]['infectious']-.005,7.12,29),
              np.r_[.25,np.arange(.5,18.1,.5)],
              np.r_[.25,1,2,np.arange(4,101,4),-1,104,108,112,116,120,123,125,126,127,128,130,132,136,140,144,148,-1,152,156,160],
              np.r_[.25,1,2,np.arange(4,121,4)]][j]
        rows+=cycles(j,amps,out)
    with (out/'cycles.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow('branch kappa amplitude Ieq R0 m period peak trough rho neutral_error closure path_error residual'.split());w.writerows(rows)

