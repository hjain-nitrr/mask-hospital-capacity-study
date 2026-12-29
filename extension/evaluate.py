"""Independent checks and threshold analysis. Run from repository root."""
import csv,json,sys,math
from pathlib import Path
import numpy as np
from scipy.optimize import isotonic_regression,brentq
from scipy.integrate import solve_ivp
root=Path(__file__).resolve().parents[1]
emp=root/'italy/empirical'
sys.path[:0]=[str(emp),str(root/'certificate')]
import feasible_control as fc
from check_control_adjoint import adjoint_gradient
from duration_study import Model
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
def read(path):
    with path.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def write(name,data):
    with (out/(name+'.csv')).open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def load(path):return json.loads(path.read_text())
windows=load(emp/'validation_05/results.json')['windows']
pol=load(emp/'feasible_06/policies.json')
def sched(p):return np.r_[p['prevention'],p['bed_fraction']]
def gap(grad,x,g,eta,name):
    # Minimize the linearization over the exact same convex feasible set.
    u=-grad[:6];v=isotonic_regression(-grad[6:]).x/eta
    if name=='beds_only':u*=0
    if name=='prevention_only':v*=0
    def z(t):return np.r_[np.clip(t*u,0,.5),np.clip(t*v,0,1)]
    hi=1
    while fc.effort(z(hi),eta)<g and hi<1e15:hi*=2
    t=brentq(lambda t:fc.effort(z(t),eta)-g,0,hi) if fc.effort(z(hi),eta)>g else hi
    assert fc.effort(z(t),eta)<g+1e-8
    return max(0,grad@(x-z(t)))
def scenario(w,p,x,B=50000,linear=False):
    # Independent implementation in counts, with 7-day restarts.
    beta,alpha,c,e,i,q=p;N=60000000;mu=1/(80*365);e*=600;i*=600;h=windows[w]['initial_occupancy']
    y=np.array([N-e-i-h,e,i,h,0.,0.,0.])
    for j in range(6):
        beds=B+1e4*x[j+6]
        def f(t,y):
            s,e,i,h=y[:4];inc=beta*np.exp(-q*t)*(1-x[j])*s*i/N
            adm=alpha*i if linear else alpha*i*(beds-h)/B
            return (mu*(N-s)-inc+i/7+(c-.005-mu)*h,inc-(.25+mu)*e,.25*e-adm-(1/7+.0005+mu)*i,adm-c*h,i,h,inc)
        sol=solve_ivp(f,(7*j,7*j+7),y,method='DOP853',rtol=2e-10,atol=1e-9,max_step=1)
        assert sol.success and sol.y[:4].min()>-1e-6 and (linear or sol.y[3].max()<=beds+1e-6)
        y=sol.y[:,-1]
    return y[4]+y[5],y[6]
checks=[];cost=[];edges=[];prices=[.001,.01,.1,1,10]
for row in pol:
    w,g,eta,name=[row[k] for k in ('wave','budget','bed_weight','policy')]
    x=sched(row);p=windows[w]['fits']['smooth_limited']['parameters']
    assert min(x)>=-1e-9 and max(x[:6])<=.5+1e-9 and max(x[6:])<=1+1e-9
    assert np.diff(x[6:]).min()>=-1e-9 and fc.effort(x,eta)<=g+1e-9
    J,X=scenario(w,p,x)
    err=max(abs(J/row['burden']-1),abs(X/row['new_exposures']-1))
    assert err<1e-7
    if name=='none':J0,X0=J,X
    station=''
    if row['optimizer_successes']:
        gr=adjoint_gradient(p,windows[w]['initial_occupancy']/600,x)/J0
        station=gap(gr,x,g,eta,name)
        assert station<1e-5
    checks.append(dict(wave=w,g=g,eta=eta,policy=name,relative_error=err,first_order_gap=station))
    if eta==1 and name in ['prevention_only','beds_only','joint']:
        U,V=70*sum(x[:6]),70*sum(x[6:])
        cost.append(dict(wave=w,g=g,policy=name,prevention_units=U,bed_units=V,days_averted=J0-J,
            exposures_averted=X0-X,equal_price_cost=U+V,ACER_per_1000=1000*(U+V)/(J0-J)))
assert len(checks)==72 and len(cost)==12
write('checks',checks);write('cost',cost)
for w in windows:
    for price in prices:
        opts=[(0,0,'none')]+[(r['days_averted'],r['prevention_units']+price*r['bed_units'],r['policy']+'_'+str(r['g'])) for r in cost if r['wave']==w]
        front=[]
        for a in sorted(opts):
            while front and front[-1][1]>=a[1]:front.pop()
            while len(front)>1 and (a[1]-front[-1][1])*(front[-1][0]-front[-2][0])<=(front[-1][1]-front[-2][1])*(a[0]-front[-1][0]):front.pop()
            front.append(a)
        for x,y in zip(front,front[1:]):
            ratio=(y[1]-x[1])/(y[0]-x[0])
            assert all((c-x[1])>=ratio*(e-x[0])-1e-6 for e,c,_ in opts)
            edges.append(dict(wave=w,price=price,comparator=x[2],strategy=y[2],extra_cost=y[1]-x[1],extra_effect=y[0]-x[0],ICER_per_1000=1000*ratio))
write('frontiers',edges)
ratios=[]
for w in windows:
    for g in [.04,.09]:
        A,B,C=[r for r in cost if r['wave']==w and r['g']==g]
        for draw in ['primary',*range(48)]:
            if draw=='primary':a,b=A['days_averted'],B['days_averted']
            else:
                a,b=[float(r['reduction']) for r in read(root/'italy/results/policy_sensitivity.csv') if r['wave']==w and float(r['budget'])==g and int(r['draw'])==draw and r['policy']!='joint']
            assert a>0
            ratios.append(dict(wave=w,g=g,draw=draw,benefit_ratio=b/a,break_even=A['prevention_units']*b/(a*B['bed_units']) if b>0 else ''))
write('prices',ratios)
rows=[]
for r in read(root/'italy/rolling/fitted_parameters.csv'):
    if r['origin']!='42':continue
    p=list(map(float,[r[k] for k in ('beta0','alpha','hospital_exit','E0','I0','q')]))
    w=r['wave'];linear=r['model']=='smooth_linear';B=float(r['beds'] or 50000)
    for g in [.04,.09]:
        runs=[z for z in pol if z['wave']==w and z['budget']==g and z['bed_weight']==1 and z['policy'] in ['none','prevention_only','beds_only','joint']]
        vals=[scenario(w,p,sched(z),B,linear)[0] for z in runs]
        a,b,c=[100*(1-v/vals[0]) for v in vals[1:]]
        if linear:assert abs(b)<1e-8
        rows.append(dict(wave=w,model=r['model'],capacity=r['beds'],rho=r['reporting_fraction'],g=g,prevention=a,beds=b,joint=c))
assert len(rows)==48
write('transfer',rows)
cfg=load(root/'campaign/data/configuration.json')['parameters']
release=[]
for r in read(root/'certificate/results/duration_brackets.csv'):
    B=int(r['beds']);m=Model(cfg,B);cov=float(r['coverage']);x=m.seed(float(r['seed_factor']))
    d=m.m0*m.sigma/m.a;new=m.h_limit*m.k/(m.k-d)
    assert m.h_limit<new<B
    def solve(method):
        def event(h):
            w=m.c*h/(m.k*(B-h))
            def criterion(t,y):return max(y[3]/h,(y[2]+m.sigma/m.a*y[1])/w)-.99
            criterion.direction=-1
            return criterion
        sol=m.solve(x,m.transmission(cov),5000,method,events=[event(m.h_limit),event(new)],strict=True)
        return np.array([s[0] for s in sol.t_events])
    a,b=solve('LSODA'),solve('DOP853')
    assert np.max(abs(a-b))<1e-4 and a[0]>a[1]>=float(r['first_disease_free'])
    release.append(dict(beds=B,coverage=cov,seed=r['seed_factor'],switch_upper=r['first_disease_free'],original_time=a[0],sharper_time=a[1],gain=a[0]-a[1],solver_difference=max(abs(a-b)),h_bound=new,w_bound=m.c*new/(m.k*(B-new))))
assert len(release)==27
write('release',release)
print('Verified 72 schedules, 36 first-order checks, 48 transfer settings, 27 sufficient times.')

