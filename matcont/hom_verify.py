"""Independent finite-interval checks of MatCont Hom solutions and matching gaps."""
from pathlib import Path
import sys, json, csv
import numpy as np
from scipy.io import loadmat
from scipy.optimize import brentq
from scipy.linalg import eig, null_space
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_bvp
root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/'dynamics'))
from hopf_checks import model

def check(src,out):
    param=json.loads((root/'campaign/data/configuration.json').read_text())['parameters']
    out.mkdir(exist_ok=True,parents=True)
    results=[]
    for j in [3,5]:
        d=loadmat(src/f'hom{j}_3.mat',simplify_cells=True)
        k,r,t,z=d['k'],d['R'],d['t'],d['orbit']
        field,J,eq,R,_=model(k,param)
        def spaces(q):
            i=brentq(lambda i:R(eq(i)[1])-q,0,4 if j==3 else 9,xtol=1e-14)
            a,b=eq(i)
            ev,L,U=eig(J(a,b),left=True)
            assert sum(ev.real>0)==1 and np.max(abs(ev.imag))<1e-11
            m=ev.real.argmax()
            return a,b,U[:,m].real,L[:,m].real,sorted(ev.real)
        a,b,v,w,ev=spaces(r)
        assert max(abs(a-d['saddle']))<1e-7 and np.linalg.norm(field(a,b))<1e-10
        assert np.linalg.norm((np.eye(4)-np.outer(v,v))@(z[:,0]-a))<1e-7
        assert abs(w@(z[:,-1]-a))<1e-7 and d['res']<2e-7
        ref=null_space(v[None,:]).T
        peak=t[z[2].argmax()]
        spline=CubicSpline(t,z,axis=1)
        pad=500
        dl,dr=peak+pad,t[-1]-peak+pad
        def solve(q):
            # Match E, I and H at a maximum of I. Leave a signed jump in S.
            a,b,v,w,_=spaces(q)
            P=ref@(np.eye(4)-np.outer(v,v))
            def ode(t,y):
                return np.vstack((dl*field(y[:4],b),dr*field(y[4:],b)))
            def bc(l,h):
                return np.r_[P@(l[:4]-a),w@(h[4:]-a),h[1:4]-l[5:],field(h[:4],b)[2]]
            x=np.unique(np.r_[np.linspace(0,1,601),(t[t<peak]+pad)/dl,(t[t>peak]-peak)/dr])
            x=x[np.r_[True,np.diff(x)>1e-6]];x[-1]=1.0
            y=np.vstack((spline(np.maximum(0,x*dl-pad)),spline(np.minimum(t[-1],peak+dr*x))))
            sol=solve_bvp(ode,bc,x,y,tol=2e-7,bc_tol=1e-9,max_nodes=20000)
            assert sol.success,sol.message
            l,h=sol.y[:,0],sol.y[:,-1]
            assert np.min(sol.y)>0 and np.max(sol.y[[3,7]])<100 and h[2]>20
            assert (J(h[:4],b)@field(h[:4],b))[2]<0
            return [k,q,h[0]-l[4],h[2],np.linalg.norm(l[:4]-a),np.linalg.norm(h[4:]-a),
                    dl+dr,len(sol.x),max(sol.rms_residuals),max(abs(bc(l,h)))]
        lo,mid,hi=[solve(r+step) for step in [-1e-6,0,1e-6]]
        assert lo[2]*hi[2]<0 and abs(mid[2])<.01*min(abs(lo[2]),abs(hi[2]))
        assert max(mid[4:6])<.001
        for row in [lo,mid,hi]:
            results.append(row)
            print(*['%.11g'%u for u in row])
    with (out/'matching.csv').open('w',newline='') as h:
        w=csv.writer(h)
        w.writerow('kappa,R0,S_out_minus_in,I_section,d_start,d_end,duration,nodes,max_RMS,max_BC'.split(','))
        w.writerows(results)

if __name__=='__main__':
    check(Path(sys.argv[1]) if len(sys.argv)>1 else root/'matcont/hom_data',
          Path(sys.argv[2]) if len(sys.argv)>2 else root/'matcont/hom_results')



