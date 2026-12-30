"""Rational isolation for the numerator of Delta3. Coefficients in ascending order."""
import csv,sys
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial
from math import comb
from compute import cfg,model,roots
from scipy.optimize import brentq
def pol(k):
    lam,mu,s,r,rh,d,xi,B=[Q(str(cfg[key])) for key in ['Lambda','mu','sigma','r','rh','mui','xi','Href']]
    k=Q(str(k))
    a=s+mu;b=r+d+mu;c=rh+xi*d+mu
    i=Polynomial(np.array([Q(0),Q(1)],object))
    L=i*k+c;D=k*B*c
    P=(lam/mu-i*(1+d/mu+b/s))*L-i*k*B*(1+xi*d/mu+c/s)
    U=L*b+D;V=U*a/s*i;G=P*mu+V
    # PL det(z Id - J): (z+a)(P z+G)(L z^2+(U+L^2)z+b L^2+D c)
    # - [a U P(z+mu)+sigma r V L](z+L)-sigma rh V D
    C=[i*0 for _ in range(5)]
    for j,x in enumerate([G*a,G+P*a,P]):
        for l,y in enumerate([L*L*b+D*c,U+L*L,L]):
            C[j+l]=C[j+l]+x*y
    for j,x in enumerate([U*P*a*mu+V*L*s*r,U*P*a]):
        C[j]=C[j]-x*L;C[j+1]=C[j+1]-x
    C[0]=C[0]-V*s*rh*D
    N=C[3]*C[2]*C[1]-C[1]**2*C[4]-C[3]**2*C[0]
    assert all(isinstance(z,Q) for z in N.coef)
    return N,C
def isolate(N,u=Q(0),v=Q(60)):
    n=N.degree()
    t=[sum(N.coef[j]*comb(j,l)*u**(j-l)*(v-u)**l for j in range(l,n+1)) for l in range(n+1)]
    z=[sum(t[l]*comb(n-l,j-l) for l in range(j+1)) for j in range(n+1)]
    assert z[0]*z[-1]!=0
    sign=[x>0 for x in z if x]
    changes=sum(x!=y for x,y in zip(sign,sign[1:]))
    if changes==0:return []
    if changes==1:
        while v-u>Q(1,10**12):
            m=(u+v)/2
            assert N(m)!=0
            if N(m)*z[0]>0:u=m
            else:v=m
        return [(u,v)]
    return isolate(N,u,(u+v)/2)+isolate(N,(u+v)/2,v)
def check(out):
    data=[];folds=[];matches=[]
    for k in [.0007,.0014,.00150,.00157,.00165,.00180,.00390,.01000]:
        N,C=pol(k);f,J,eq,R,_=model(k,cfg)
        for i in (1,5,12,28,45):
            x,m=eq(i)
            coef=np.array([float(c(Q(i))) for c in C[::-1]])
            np.testing.assert_allclose(coef/coef[0],np.poly(J(x,m)),atol=1e-12)
        # derivative sign of m proportional to derivative of U/P
        cc=cfg['rh']+cfg['xi']*cfg['mui']+cfg['mu']
        b=cfg['r']+cfg['mui']+cfg['mu']
        def dm(i):
            L=cc+k*i
            return b*k*eq(i)[0][0]*L-(b*L+100*k*cc)*(1500*k-(1+25+b/.8)*(cc+2*k*i)-100*k*(1+.0025+cc/.8))
        sn=brentq(dm,0,50) if dm(0)<0 else 0.
        cand=isolate(N); accepted=0
        for u,v in cand:
            i=float((u+v)/2);x,m=eq(i);ev=np.linalg.eigvals(J(x,m));w=ev[ev.imag.argmax()]
            good=x[0]>0 and i>sn and w.imag>1.e-6 and abs(w.real)<1e-8 and sum(ev.real<-1e-7)==2
            if good:matches.append((k,i,R(m)));accepted+=1
            data.append([k,str(u),str(v),i,x[0],R(m),w.real,w.imag,int(good)])
        folds.append([k,sn,R(eq(sn)[1]),N.degree(),len(cand),accepted])
        print(folds[-1])
    np.testing.assert_allclose(matches,[[h['kappa'],h['infectious'],h['R0']] for h in roots],rtol=0,atol=1e-9)
    for n,labels,values in [('roots','kappa left right I S R0 real imag accepted',data),('counts','kappa Iturn Rturn degree roots_0_60 hopf',folds)]:
        with (out/(n+'.csv')).open('w',newline='') as fp:
            w=csv.writer(fp);w.writerow(labels.split());w.writerows(values)
if __name__=='__main__':check(Path(sys.argv[1]))

