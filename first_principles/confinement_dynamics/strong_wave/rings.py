import json,sys
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from loop import Ring,Factor
def run(h,pad,z):
    s=Ring(10,4,.1,18,inner=pad,outer=pad,Z=z,h=h)
    o=s.tune(-.3625,9400)
    rho=s.v**2/s.r
    rows=[]
    for l in (2,3):
        H=s.hessian(l,-1)
        for d in (0,1):
            w=np.repeat(1+d*rho,2)
            D=sp.diags(w**-.5)
            X=D@H@D
            f=Factor(X)
            ev,V=sl.eigsh(sl.LinearOperator(X.shape,matvec=f,dtype=float),k=1,which='LA',tol=1e-10,v0=np.ones(len(w)))
            u=D@V[:,0]
            # direct sparse generalized eigenproblem as independent algebraic check
            alt=sl.eigsh(H,M=sp.diags(w),k=1,sigma=0,tol=1e-9,return_eigenvectors=False)[0]
            rows.append(dict(l=l,d=d,omega=float(ev[0]**-.5),direct=float(alt**.5),res=float(np.linalg.norm(H@u-w*u/ev[0]))))
    return dict(h=h,M=s.M,nu=o['nu'],res=o['res'],rows=rows)
if __name__=='__main__':
    print(json.dumps([run(.6,24,22),run(.5,28,26)],indent=2))
