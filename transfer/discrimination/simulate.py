"""Synthetic conditional experiments at the observed bin exposures."""
from analysis import *

def batchfit(y,n,d):
    b=np.zeros((len(y),len(d.T)))
    products=(d[:,:,None]*d[:,None,:]).reshape(len(d),-1)
    for _ in range(40):
        eta=b@d.T
        p=expit(eta)
        info=((n*p*(1-p))@products).reshape(len(y),len(d.T),-1)
        step=np.linalg.solve(info,((y-n*p)@d)[...,None])[...,0]
        if abs(step).max()<1e-9:
            return (y*eta-n*np.logaddexp(0,eta)).sum(1),b
        b+=step
    raise RuntimeError("convergence")

def evaluate(a,n,D,h):
    F=np.c_[D,h]
    ll,b=batchfit(a,n,F)
    ll0,_=batchfit(a,n,D)
    p=expit(b@F.T)
    gram=(F[:,:,None]*F[:,None,:]).reshape(len(x),-1)
    info=(n*p*(1-p))@gram
    cov=np.linalg.inv(info.reshape(len(a),len(F.T),-1))[:,-2:,-2:]
    return 2*(ll-ll0),b[:,-2:],cov

def scenario(tag):
    A=.20
    s,b,c=np.zeros((3,len(x)))
    if tag in ('signal','equal','rotated','signal_and_control'):
        s=H@harmonic(A,0)
    if tag in ('background','equal','rotated','signal_and_control'):
        b=H@harmonic(A,0 if tag!='rotated' else np.pi/2)
        c=b.copy()
    if tag in ('signal_and_control','control_only'):
        b,c=H@harmonic(.22,0),H@harmonic(.22,np.pi)
    if tag=='shared_with_split':
        s=H@harmonic(.2,0)
        b=s+H@harmonic(.12,np.pi/2)
        c=s-H@harmonic(.12,np.pi/2)
    if tag=='detector':
        s=b=c=H@harmonic(A,1.)
    if tag=='veto_edges':
        s=.8*np.exp(-np.min(abs(x[:,None]-np.log([8,11,12.5,14.5])),1)/.06)
    if tag=='binning':
        # Exact average for top-hat bins of an additive cosine response
        s=np.log1p(A*np.sinc(run.K*np.log(190)/480/np.pi)*H[:,0])
    if tag=='smooth8':
        s=.35*design(x,8)[:,-1]
    # smooth baseline log odds, equal side exposure in expectation at baseline
    q=expit(-1.25+.25*design(x,1)[:,1]+np.logaddexp(s,s if tag=='shared_with_split' else b)-np.logaddexp(b,c))
    return q,expit(b-c)

def simulate():
    results={}
    N=(w+l+u).astype(int)
    for tag in ['null','signal','background','equal','rotated','detector',
                'control_only','signal_and_control','veto_edges','binning','smooth8','shared_with_split']:
        q,z=scenario(tag)
        a=rng.binomial(N,q,(2000,len(x)))
        lower=rng.binomial(N-a,z)
        results[tag]={}
        for d in [4,6,8]:
            D=design(x,d)
            target=run.fit(q*N,N,np.c_[D,H])[1][0,-2:]
            batch=[]
            for j in range(0,len(a),100):
                sl=slice(j,j+100)
                t,b,cov=evaluate(a[sl],N,D,H)
                control=evaluate(lower[sl],N-a[sl],D,H)[0]
                batch.append((t,b,cov,control))
            t,b,cov,control=map(np.concatenate,zip(*batch))
            delta=b-target
            stat=(delta[:,None,:]@np.linalg.inv(cov)@delta[:,:,None]).ravel()
            thresh=chi2.isf(.05,2)
            results[tag][d]=dict(target=target,rejection=(t>thresh).mean(),
                control_rejection=(control>thresh).mean(),
                strong_control_weak_contrast=((control>=116.79215)&(t<=1.414779)).mean(),
                mean_beta=b.mean(0),amplitude_bias=np.linalg.norm(b,axis=1).mean()-np.linalg.norm(target),
                phase_bias=np.angle(np.exp(1j*(angle(b)-angle(target))).mean()) if np.linalg.norm(target)>.001 else None,
                coverage=(stat<=thresh).mean())
    output('simulations.json',results)

if __name__=='__main__':
    simulate()
