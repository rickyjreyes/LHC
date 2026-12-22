"""Sensitivity to pooling and to omitted smooth terms. No new p-values."""
from analysis import *

out={}
N=w+l+u
for d in [4,6,8]:
    D=design(x,d)
    mixtures=[]
    for weight in np.linspace(0,1,11):
        # Exposure standardized to observed pooled integral. Fractional
        # weights imply a quasi-score only, not independent observations.
        base=(l.sum()+u.sum())*(weight*l/l.sum()+(1-weight)*u/u.sum())
        beta=run.fit(w,w+base,np.c_[D,H])[1][0,-2:]
        mixtures.append([weight,*beta,np.linalg.norm(beta),angle(beta)])
    omissions=[]
    for true_degree in [4,6,8,10,12]:
        truth=design(x,true_degree)
        q=expit(truth@run.fit(w,N,truth)[1][0])
        ll,b=run.fit(q*N,N,np.c_[D,H])
        ll0,_=run.fit(q*N,N,D)
        omissions.append([true_degree,2*(ll-ll0).item(),*b[0,-2:]])
    # Assess one-bin changes across disjoint original grid blocks.
    blocks=[]
    for i in range(len(x)):
        m=np.arange(len(x))!=i
        b=run.fit(w[m],N[m],np.c_[D,H][m])[1][0,-2:]
        blocks.append([np.exp(x[i]),*b,np.linalg.norm(b)])
    out[d]=dict(pooling=mixtures,smooth_only=omissions,leave_one_bin_out=blocks)
output('stress.json',out)
