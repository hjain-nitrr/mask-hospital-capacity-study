"""Reconstruct endemic branches using the original four-state model and Jacobian."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--config',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    cfg=json.loads(args.config.read_text())['parameters']
    lam,mu,sigma,r,rh,di,xi=[cfg[k] for k in ('Lambda','mu','sigma','r','rh','mui','xi')]
    beds=cfg['Href']
    a,b,c=sigma+mu,r+di+mu,rh+xi*di+mu

    def coefficient(I,kappa):
        gain=kappa*beds/(c+kappa*I)
        H=gain*I
        exit_rate=b+kappa*(beds-H)
        E=exit_rate*I/sigma
        S=(lam-mu*(E+I+H)-di*(I+xi*H))/mu
        return (a*exit_rate/(sigma*S) if S>0 else np.nan), np.array([S,E,I,H])

    def get_branch(I,kappa):
        beta,x=coefficient(I,kappa)
        S,E,I,H=x
        if not np.isfinite(beta):return None
        R=lam*sigma*beta/(mu*a*(b+kappa*beds))
        transfer=kappa*(beds-H)*I
        f=[lam-beta*S*I+rh*H+r*I-mu*S,beta*S*I-a*E,sigma*E-transfer-b*I,transfer-c*H]
        assert max(abs(np.array(f)))<2e-10
        J=np.array([[-beta*I-mu,0,r-beta*S,rh],[beta*I,-a,beta*S,0],
                    [0,sigma,-b-kappa*(beds-H),kappa*I],[0,0,kappa*(beds-H),-c-kappa*I]])
        eig=np.linalg.eigvals(J)
        return R,eig,x

    def run(kappa):
        imax=brentq(lambda I:coefficient(I,kappa)[1][0],0,lam/(di+mu))
        rows=[]
        for I in np.linspace(0.,.99*imax,3001):
            R,eig,state=get_branch(I,kappa)
            if R>1.15:continue
            rows.append([kappa,R,*state,max(eig.real),int(max(eig.real)<-1e-9)])
        return rows

    args.output.mkdir(parents=True,exist_ok=True)
    rows=run(.0007)+run(.0014)
    with open(args.output/'equilibrium_branches.csv','w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['kappa','R0','S','E','I','H','maximum_eigenvalue_real_part','stable'])
        writer.writerows(rows)
    print('Checked equilibrium residuals and computed spectra for',len(rows),'points.')


if __name__=='__main__':
    main()
