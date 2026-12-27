"""Run with OPENBLAS_NUM_THREADS=1 python waves.py > waves.json"""
import json,itertools
import numpy as np
from scipy.fft import fftn,ifftn
from scipy.integrate import solve_ivp
def trial(args):
    N,L,r,d=args
    x=np.arange(N)*L*np.pi/N
    k=2*np.pi*np.fft.fftfreq(N,L*np.pi/N)
    k2=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
    lap=lambda u:ifftn(-k2*fftn(u))
    W=((1+4/(1+r)**2)/16-.5+.3625+.1*r)/(1+2*d*r)
    if W<=0:return dict(N=N,L=L,r=r,d=d,W=W)
    w=np.sqrt(W)
    def rhs(y):
        u,v=y
        a=lap(u); t=abs(u)**2; b=1/(1+t)
        g=lap((1+4*b)*a)+2*a+(.3625+.1*t-4*b*b*abs(a)**2)*u
        return np.stack((v,(-g-d*u.conj()*v*v)/(1+d*t)))
    def invariants(y):
        u,v=y
        a=lap(u); t=abs(u)**2
        return np.array([np.mean((1+d*t)*abs(v)**2+(1+4/(1+t))*abs(a)**2+2*(u.conj()*a).real+.3625*t+.05*t*t),-2*np.mean((1+d*t)*(u.conj()*v).imag)])
    phase=np.exp(.5j*x[:,None,None])*np.ones((1,N,N))
    c=np.cos(x/2)
    f=c[:,None,None]+c[None,:,None]+c[None,None,:]
    out=dict(N=N,L=L,r=r,d=d,W=W)
    for p in (0,.02):
        u=np.sqrt(r)*phase*(1+p*f)
        y0=np.array([u,-1j*w*u])
        y=y0.copy(); base=invariants(y); drift=np.zeros(2)
        dt=.01
        for i in range(100):
            a=rhs(y);b=rhs(y+dt*a/2);e=rhs(y+dt*b/2);h=rhs(y+dt*e)
            y+=dt*(a+2*b+2*e+h)/6
            drift=np.maximum(drift,abs(invariants(y)/base-1))
        if not p:
            out.update(plane_error=float(abs(y[0]-u*np.exp(-1j*w)).max()/np.sqrt(r)),plane_drift=drift.tolist())
        else:
            z=np.mean(y[0]*phase.conj())
            out.update(carrier=[z.real,z.imag],drift=drift.tolist())
            if N==12:
                alt=solve_ivp(lambda t,a:rhs(a.reshape(y.shape)).ravel(),(0,1),y0.ravel(),method='DOP853',rtol=1e-10,atol=1e-11)
                assert alt.success
                out['alternate']=float(abs(np.mean(alt.y[:,-1].reshape(y.shape)[0]*phase.conj())-z))
    return out
if __name__=='__main__':
    from multiprocessing import Pool
    with Pool(4) as pool:
        print(json.dumps(pool.map(trial,[(n,l,r,d) for n,l in [(12,4),(16,4),(24,8)] for r,d in itertools.product([1,4],[0,1])]),indent=2))
