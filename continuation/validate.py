"""Check coexistence by shooting with a different integrator at fixed R0."""
from compute import *
from isolate import check
def validate(out):
    check(out)
    d=np.genfromtxt(out/'cycles.csv',delimiter=',',names=True).view(np.recarray)
    a=d[d.branch==4];f,J,eq,R,_=model(.0039,cfg)
    chosen=a[np.isclose(a.R0,1.07,rtol=1.e-10)]
    assert len(chosen)==2
    assert a.rho[np.argmax(a.R0)]>1 and a.rho[np.argmax(a.R0)+1]<1
    assert all(d.rho[d.branch<=3]<1) and all(d.rho[d.branch==5]>1)
    assert all(np.diff(np.sort(d.R0[d.kappa==.00165]))>0)
    vals=[]
    for row in chosen:
        x,m=eq(row.Ieq);T=row.period
        assert abs(R(m)-1.07)<1e-10
        assert max(np.linalg.eigvals(J(x,m)).real)<0
        y0=np.load(out/'branch4.npz')['SI'][np.argmin(abs(a.period-T)),:,0]
        # Initialize E and H from the I maximum and an independent forward estimate of H.
        j=np.argmin(abs(a.period-T))
        from scipy.interpolate import CubicSpline
        t=np.linspace(0,T,201)
        curve=CubicSpline(t,np.load(out/'branch4.npz')['SI'][j,1])
        h=solve_ivp(lambda t,y:.0039*(100-y)*curve(t)-.012535*y,(0,T),[99.],rtol=1e-11,atol=1e-11).y[0,-1]
        z=np.array([y0[0],(.281+.0039*(100-h))*y0[1]/.8,y0[1],h,T])
        def var(t,y):return np.r_[f(y[:4],m),(J(y[:4],m)@y[4:].reshape(4,4)).ravel()]
        for it in range(8):
            v=solve_ivp(var,[0,z[4]],np.r_[z[:4],np.eye(4).ravel()],method='RK45',rtol=1e-12,atol=1e-13)
            assert v.success
            y=v.y[:4,-1];M=v.y[4:,-1].reshape(4,4)
            res=np.r_[y-z[:4],f(z[:4],m)[2]]
            if max(abs(res))<1e-9:break
            L=np.vstack([np.column_stack([M-np.eye(4),f(y,m)]),np.r_[J(z[:4],m)[2],0]])
            z-=np.linalg.solve(L,res)
        ev=np.linalg.eigvals(M);rho=max(abs(np.delete(ev,np.argmin(abs(ev-1)))))
        assert max(abs(res))<1.e-9 and abs(rho-row.rho)<1e-5 and abs(z[4]-T)<1e-4
        vals.append([*z,rho,max(abs(res)),max(np.linalg.eigvals(J(x,m)).real)])
    assert vals[0][5]>1>vals[1][5]
    with (out/'shooting.csv').open('w',newline='') as fp:
        w=csv.writer(fp);w.writerow('S E I H period rho residual equilibrium_abscissa'.split());w.writerows(vals)
    print(len(d),sum(d.rho<1),max(d.closure),max(d.path_error),max(d.neutral_error))
if __name__=='__main__':validate(Path(sys.argv[1]))

