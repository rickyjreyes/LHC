"""Python 3 with numpy and sympy. Periodic longitudinal Galerkin probe."""
import numpy as np
import sympy as s

r,A,b,q,z,h=s.symbols('r A b q z h', positive=True)
V=(1+A/(1+r))*r*q**2-2*q*r+b*r**2/2+h*r
D=(1+A/(1+r)**2)*q**2-2*q+b*r+h
assert s.simplify(V.diff(r)-D)==0
assert s.simplify((z*D.subs(r,z*z)).diff(z)-D.subs(r,z*z)-2*z*z*D.diff(r).subs(r,z*z))==0
assert D.subs({A:4,b:s.Rational(1,10),q:1,h:s.Rational(9,20),r:3})==0
assert (2*r*D.diff(r)).subs({A:4,b:s.Rational(1,10),q:1,r:3})==-s.Rational(3,20)
print('law periods nodes cutoff dt kick peakEnergyDrift peakInvariantDrift finalMeanDensity secondSideband')
def run(wave,L,N,K,dt,kick):
    x=2*np.pi*L*np.arange(N)/N
    k=np.fft.fftfreq(N,1/N)/L
    mask=abs(k)<=K
    fft=np.fft.fft
    inv=np.fft.ifft
    u=fft(np.exp(1j*x)*(np.sqrt(3)+kick*np.cos(x)))*mask
    y=np.array([u,u*0])
    def rhs(y,measure=False):
        f,v=y
        w=inv(f)
        d=inv(-k*k*f)
        a=abs(w)**2
        c=1+4/(1+a)
        G=mask*(-k*k*fft(c*d)-2*k*k*f+fft((.45+.1*a-4*abs(d)**2/(1+a)**2)*w))
        if measure:
            E=np.mean(c*abs(d)**2-2*abs(inv(k*f))**2+.05*a*a+.45*a+abs(inv(v))**2)
            return np.array([E,-2*np.mean((w.conj()*inv(v)).imag) if wave else a.mean()])
        return np.array([v,-G]) if wave else np.array([-1j*G,v])
    init=rhs(y,True)
    drift=np.zeros(2)
    for i in range(round(1/dt)):
        a=rhs(y)
        b=rhs(y+dt*a/2)
        c=rhs(y+dt*b/2)
        d=rhs(y+dt*c)
        y+=dt*(a+2*b+2*c+d)/6
        drift=np.maximum(drift,abs(rhs(y,True)-init))
    out=[*drift,np.mean(abs(inv(y[0]))**2),abs(y[0,3*L])/N]
    assert max(drift)<1e-5 and out[-1]>1e-7
    print('wave' if wave else 'phase',L,N,K,dt,kick,*('%.10g'%v for v in out))
for law in (True,False):
    for args in [(1,32,3,.002,.3),(1,64,3,.001,.3),(1,64,4,.001,.3),
                 (1,64,4,.0005,.3),(2,128,4,.0005,.3),(1,96,5,.00025,.3),
                 (1,64,4,.0005,.15)]:
        run(law,*args)
assert s.simplify(D.diff(r,2)-6*A*q**2/(1+r)**4)==0
l,g,C,B=s.symbols('l g C B')
X=(l**2-1)/(l**2+g)
assert s.cancel((l**2-1)/X-l**2-g)==0
assert s.expand((2+s.sqrt(4+2*B+C**2))**2/2-2*(2+s.sqrt(4+2*B+C**2))-B-C**2/2)==0
w,f2,f3=s.symbols('w f2 f3',positive=True)
mean=-f2/(4*w**2)
harm=f2/(12*w**2)
assert s.simplify((f2*(mean+harm/2)+f3/8)/(2*w)-f3/(16*w)+5*f2**2/(48*w**3))==0
