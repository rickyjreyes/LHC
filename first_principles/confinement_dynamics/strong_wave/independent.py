"""Post-evaluation numerical audit. Dense trigonometric differentiation and canonical momentum via adaptive integration."""
import numpy as np,json
from scipy.integrate import solve_ivp
N=12
x=np.arange(N)*4*np.pi/N
m=np.arange(-N//2,N//2)/2
D=-(np.cos((x[:,None,None]-x[None,:,None])*m)*m**2).mean(axis=-1)
def lap(u):
    return sum(np.moveaxis(np.tensordot(D,u,axes=(1,j)),0,j) for j in range(3))
def trial(r,d):
    rho=r
    w=np.sqrt((.3625+.1*r-.5+(1+4/(1+r)**2)/16)/(1+2*d*r))
    carrier=np.exp(.5j*x[:,None,None])
    c=np.cos(x/2)
    u=np.sqrt(r)*carrier*(1+.02*(c[:,None,None]+c[None,:,None]+c[None,None,:]))
    momentum=-1j*w*u*(1+d*abs(u)**2)
    def flow(t,y):
        u,p=y.reshape((2,N,N,N))
        R=abs(u)**2
        v=p/(1+d*R)
        l=lap(u)
        dp=d*u*abs(v)**2-lap((1+4/(1+R))*l)-2*l+u*(4*abs(l)**2/(1+R)**2-.1*R-.3625)
        return np.stack([v,dp]).ravel()
    sol=solve_ivp(flow,(0,1),np.stack([u,momentum]).ravel(),rtol=1e-10,atol=1e-12)
    assert sol.success
    return np.mean(sol.y[:,-1].reshape((2,N,N,N))[0]*carrier.conj())
if __name__=='__main__':
    for row in json.load(open('waves.json')):
        if row['N']==12:
            diff=abs(trial(row['r'],row['d'])-complex(*row['carrier']))
            print(row['r'],row['d'],diff)
            assert diff<.001
