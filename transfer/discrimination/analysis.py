"""Retrospective diagnostics only. Run in transfer/discrimination."""
import sys
from pathlib import Path
import json
import numpy as np
from scipy.special import expit
from scipy.stats import chi2, norm
from scipy.optimize import minimize
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import run

x, w, l, u = run.data('../'+run.SOURCE)
Y = np.array([w,l,u])
H = run.basis(x)
names = ['window','lower','upper','pool','lower_vs_upper','window_vs_pool',
         'window_vs_lower','window_vs_upper']
rng = np.random.default_rng(20261222)
def design(x,d):
    return np.polynomial.chebyshev.chebvander(2*(x-x.min())/np.ptp(x)-1,d)

def angle(b):
    return np.arctan2(-b[...,1],b[...,0])

def wrap(a):
    return np.angle(np.exp(1j*a))

def harmonic(a,p):
    return a*np.array([np.cos(p),-np.sin(p)])

def poisson(y,D):
    b = np.linalg.lstsq(D,np.log(y+.5),rcond=None)[0]
    for _ in range(50):
        m = np.exp(D@b)
        step = np.linalg.solve(D.T@(m[:,None]*D),D.T@(y-m))
        if abs(step).max()<1e-10:
            return m,b,np.sum(y*(D@b)-m)
        b += step
    raise RuntimeError('Poisson convergence')

def tail(t,df):
    p = chi2.sf(max(0,t),df)
    return dict(T=t,df=df,p=p,Z=norm.isf(p) if 0<p<1 else None)

def fit(y,n,D,h,offset=0):
    F = np.c_[D,h]
    if n is None:
        m,b,ll = poisson(y,F)
        m0,_,ll0 = poisson(y,D)
        v,v0 = m,m0
    else:
        ll,b = run.fit(y,n,F)
        ll0,b0 = run.fit(y,n,D)
        b,ll,ll0 = b[0],ll.item(),ll0.item()
        m,m0 = n*expit(F@b),n*expit(D@b0[0])
        v,v0 = m*(1-m/n),m0*(1-m0/n)
    influence = np.linalg.solve(F.T@(v[:,None]*F),F.T)[-2:]
    a = b[-2:]
    cov = (influence*v)@influence.T
    z = np.sqrt(v0[:,None])*D
    g = np.sqrt(v0[:,None])*h
    Q = np.linalg.qr(z)[0]
    residual = g-Q@(Q.T@g)
    raw,eff = g.T@g,residual.T@residual
    phase = np.arange(360)*np.pi/180
    unit = np.stack([np.cos(phase),-np.sin(phase)])
    loss = 1-(unit*(eff@unit)).sum(0)/(unit*(raw@unit)).sum(0)
    sv = np.linalg.svd(np.c_[z,g],compute_uv=False)
    # Components of the null score by log-mass region
    scores = residual/np.sqrt(v0[:,None])*(y-m0)[:,None]
    parts = [scores[r].sum(0) for r in np.array_split(np.arange(len(y)),4)]
    return dict(**tail(2*(ll-ll0),2), beta=a,A=np.linalg.norm(a),psi=angle(a),
                cov=cov,sv=sv,condition=sv[0]/sv[-1],loss_range=[loss.min(),loss.max()],
                loss_axes=1-np.diag(eff)/np.diag(raw),info=eff,
                score_parts=parts,score=scores.sum(0),pearson=np.sum((y-m)**2/v),
                residual_df=len(y)-F.shape[1]),influence,m

def samples(y):
    a,b,c=y
    return [(a,None),(b,None),(c,None),(b+c,None),(b,b+c),
            (a,a+b+c),(a,a+b),(a,a+c)]

def windows(y,x,d):
    D,h=design(x,d),run.basis(x)
    out,draws={},[]
    # Independent Poisson multiplier covariance on the three disjoint counts.
    e=rng.standard_normal((3,6000,len(x)))*np.sqrt(y[:,None,:])
    for name,(a,n),(da,dn) in zip(names,samples(y),samples(e)):
        r,G,m=fit(a,n,D,h)
        delta=da if n is None else da-dn*(m/n)
        b=r['beta']+delta@G.T
        draws.append(b)
        diff=wrap(angle(b)-r['psi'])
        r.update(A95=np.quantile(np.linalg.norm(b,axis=1),[.025,.975]),
                 phase95_offsets=np.quantile(diff,[.025,.975]),
                 phase_weak=np.linalg.norm(diff)/np.sqrt(len(diff))>1,
                 cms_offset=wrap(r['psi']-.1889538223))
        out[name]=r
    draws=np.asarray(draws)
    centered=wrap(angle(draws)-np.array([out[n]['psi'] for n in names])[:,None])
    pairs={}
    for i,j in [(0,1),(0,2),(0,3),(1,2),(0,4),(6,7)]:
        delta=wrap(out[names[i]]['psi']-out[names[j]]['psi'])
        noise=wrap(centered[i]-centered[j])
        diff=draws[i]-draws[j]
        obs=out[names[i]]['beta']-out[names[j]]['beta']
        pairs[names[i]+' / '+names[j]]=dict(delta=delta,cos=np.cos(delta),
            phase95_offsets=np.quantile(noise,[.025,.975]),
            equal_vector=tail(obs@np.linalg.solve(np.cov(diff.T),obs),2))
    return dict(rows=out,phase_cov=np.cov(centered),pairs=pairs)

def joint(d,f,model,fix=None,weight=.5):
    # Two independently varying sideband log harmonics. The interpolated
    # background in the window uses their midpoint in log response.
    D=design(x,d)
    p=d+1
    bg=model in ('H1','H3')
    sig=model in ('H2','H3')
    shared=model=='H4'
    n=3*p+4*bg+2*(shared or (sig and fix is None))
    start=np.zeros(n)
    start[:3*p]=np.linalg.lstsq(D,np.log(Y+.5).T,rcond=None)[0].T.ravel()
    def fun(b):
        eta=b[:3*p].reshape(3,p)@D.T
        if bg:
            side=b[3*p:3*p+4].reshape(2,2)@H.T
            eta[1:]+=side
            weights=np.array([weight,1-weight])[:,None]
            back=weights.ravel()@side
        else:
            back=np.zeros(len(x))
        s=H@(b[-2:] if fix is None else fix) if sig else np.zeros(len(x))
        if shared:
            eta+=H@b[-2:]
        mix=np.logaddexp(np.log(f)+s,np.log1p(-f)+back)
        eta[0]+=mix
        mu=np.exp(eta)
        r=mu-Y
        frac=f*np.exp(s-mix)
        grad=[(r@D).ravel()]
        if bg:
            grad.append(((r[1:]+weights*r[0]*(1-frac))@H).ravel())
        if sig and fix is None:
            grad.append((r[0]*frac)@H)
        if shared:
            grad.append(r.sum(0)@H)
        return np.sum(mu-Y*eta),np.concatenate(grad)
    res=minimize(fun,start,jac=True,method='L-BFGS-B',
                 options=dict(ftol=1e-15,gtol=1e-7,maxiter=2000,maxcor=30))
    if np.max(abs(res.jac))>.02:
        raise RuntimeError(res.message)
    return dict(nll=res.fun,parameters=n,AIC=2*(n+res.fun),
                deviance=2*(res.fun+np.sum(Y*np.log(Y)-Y)),
                residual_df=Y.size-n,coefficients=res.x[3*p:])

def models(d,f):
    m={k:joint(d,f,k) for k in ['H0','H1','H2','H3','H4']}
    for a,b in [('H0','H1'),('H0','H2'),('H0','H4'),('H1','H3'),('H2','H3')]:
        m[a+' to '+b]=tail(2*(m[a]['nll']-m[b]['nll']),m[b]['parameters']-m[a]['parameters'])
    return m

def output(file,result):
    Path(file).write_text(json.dumps(result,indent=2,default=lambda v:v.tolist(),allow_nan=False)+'\n')

def diagnostics():
    full={str(d):windows(Y,x,d) for d in (4,6,8)}
    parts={}
    dx=np.log(190)/240
    for label,keep in {'continuum':np.exp(x)<8,'first_half':x<np.median(x),
                       'second_half':x>=np.median(x),
                       'trim':run.inside(np.exp(x-3.5*dx),np.exp(x+3.5*dx))}.items():
        parts[label]=windows(Y[:,keep],x[keep],4)
    # Uniform design effects isolate the role of the gaps from count weights.
    grid=np.log(.1)+dx*(np.arange(240)+.5)
    geometry={}
    for d in (4,6,8):
        for label,z in [('full',grid),('mask',x)]:
            r=fit(np.ones(len(z)),None,design(z,d),run.basis(z))[0]
            geometry[label+str(d)]=r['loss_range']
    jointfits={f'{d}/{f}':models(d,f) for d in [4,6,8] for f in [.2,.5,.8]}
    profile={}
    for d in [4,6,8]:
        best=jointfits[f'{d}/0.5']['H3']
        b=best['coefficients'][-2:]
        profile[d]=[[a,2*(joint(d,.5,'H3',a*b)['nll']-best['nll'])]
                    for a in np.linspace(-1,3,41)]
    # Bonferroni over every reported asymptotic comparison, including repeats
    tests=[]
    def collect(obj):
        if isinstance(obj,dict):
            if 'p' in obj:
                tests.append(obj)
            for item in obj.values():
                collect(item)
    out=dict(full=full,parts=parts,geometry=geometry,joint=jointfits,profile=profile)
    collect(out)
    for t in tests:
        p=min(1.,len(tests)*t['p'])
        t.update(bonferroni=p,Z_adjusted=norm.isf(p) if 0<p<1 else None)
    out['family_size']=len(tests)
    output('diagnostics.json',out)

if __name__=='__main__':
    diagnostics()

