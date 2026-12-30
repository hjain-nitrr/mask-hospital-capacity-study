"""Independent RK45 shooting from the nearest collocation solution at every Hopf point. Run on a folder containing compute.py results."""
from compute import *
def validate(out):
    d=np.genfromtxt(out/'cycles.csv',delimiter=',',names=True).view(np.recarray)
    vals=[]
    for b in range(1,6):
        a=d[d.branch==b]
        row=a[0];k=row.kappa
        f,J,eq,R,_=model(k,cfg)
        x,m=eq(row.Ieq);T=row.period
        y0=np.load(out/f'branch{b}.npz')['SI'][np.argmin(abs(a.period-T)),:,0]
        # Initialize E and H from the I maximum and an independent forward estimate of H.
        j=np.argmin(abs(a.period-T))
        from scipy.interpolate import CubicSpline
        t=np.linspace(0,T,201)
        curve=CubicSpline(t,np.load(out/f'branch{b}.npz')['SI'][j,1])
        h=solve_ivp(lambda t,y:k*(100-y)*curve(t)-.012535*y,(0,T),[99.],rtol=1e-11,atol=1e-11).y[0,-1]
        z=np.array([y0[0],(.281+k*(100-h))*y0[1]/.8,y0[1],h,T])
        def var(t,y):return np.r_[f(y[:4],m),(J(y[:4],m)@y[4:].reshape(4,4)).ravel()]
        for it in range(8):
            v=solve_ivp(var,[0,z[4]],np.r_[z[:4],np.eye(4).ravel()],method='RK45',rtol=2e-13,atol=2e-14)
            assert v.success
            y=v.y[:4,-1];M=v.y[4:,-1].reshape(4,4)
            res=np.r_[y-z[:4],f(z[:4],m)[2]]
            if max(abs(res))<2e-10:break
            L=np.vstack([np.column_stack([M-np.eye(4),f(y,m)]),np.r_[J(z[:4],m)[2],0]])
            z-=np.linalg.solve(L,res)
        ev=np.linalg.eigvals(M);rho=max(abs(np.delete(ev,np.argmin(abs(ev-1)))))
        assert max(abs(res))<1.e-9 and abs(rho-row.rho)<1e-5 and abs(z[4]-T)<1e-4
        assert abs(z[2]-row.peak)<1e-5 and (rho<1)==(b<=3)
        vals.append([b,k,row.R0,*z,rho,max(abs(res)),max(np.linalg.eigvals(J(x,m)).real)])
    with (out/'local_check.csv').open('w',newline='') as fp:
        w=csv.writer(fp);w.writerow('branch kappa R0 S E I H period rho residual equilibrium_abscissa'.split());w.writerows(vals)
    print(len(d),sum(d.rho<1),max(d.closure),max(d.path_error),max(d.neutral_error))
if __name__=='__main__':validate(Path(sys.argv[1]))

