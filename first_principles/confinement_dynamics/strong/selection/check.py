"""Independent algebra, current sidebands and invariant-subspace controls."""
import numpy as np
import sympy as S
from scipy.integrate import solve_ivp

r,q,A,b,h,w,t,s = S.symbols('r q A b h w t s', positive=True)
c = 1+A/(1+r)
V = r*(c*q**2-2*q+h)+b*r**2/2
d = S.diff(V,r)
dr = S.diff(d,r)
def zero(expr):
    assert S.cancel(expr)==0
zero(d-((1+A/(1+r)**2)*q**2-2*q+h+b*r))
zero(S.diff(d,r,2)-6*A*q**2/(1+r)**4)
zero(4*S.diff(d,r,2)*S.diff(d,r,4)-5*S.diff(d,r,3)**2)
zero(S.diff(d,q,3))
zero(S.diff(d**2,q,4)-24*(1+A/(1+r)**2)**2)
J = S.Matrix([[0,-1],[1,0]])
K = S.diag(2*r*dr,0)
zero((K-s*J).det()-s**2)
zero((K+t*s**2*S.eye(2)-2*t*w*s*J).det()-t*s**2*(t*s**2+2*r*dr+4*t*w**2))
Q,m = S.symbols('Q m', positive=True)
zero(S.diff(Q**2/(4*t*m),m,2)-Q**2/(2*t*m**3))
zero(dr.subs({A:4,b:S.Rational(1,10),q:1,r:3})*6+S.Rational(3,20))
print('9 symbolic checks passed')

# Independent finite differences of G, complex conjugate sideband basis.
# Integer box repeats the carrier but introduces fractional sidebands.
for L in (1,2,4):
    for N in (24*L,48*L):
        x = 2*np.pi*L*np.arange(N)/N
        freq = np.fft.fftfreq(N)*N/L
        def lap(z):
            return np.fft.ifft(-freq**2*np.fft.fft(z))
        def G(z):
            a = abs(z)**2
            P = lap(z)
            return lap((1+4/(1+a))*P)+2*P+(.1*a+1-4*abs(P)**2/(1+a)**2)*z
        # rho=1, k=1, h=1, d=1.1
        U = np.exp(1j*x)
        worst = 0.
        for p in (1/L, 2/L, 3/L):
            F = np.exp(1j*(1+p)*x)
            B = np.exp(1j*(1-p)*x)
            u,v = (1+p)**2,(1-p)**2
            def entry(z):
                return 3*z*z-2*z-1+1.1-2*z
            H = np.array([[entry(u),1.1-u-v],[1.1-u-v,entry(v)]])
            for a,beta in ((1,0),(0,1),(1j,2-1j)):
                f = a*F+beta.conjugate()*B
                def diff(e):
                    return (G(U+e*f)-G(U-e*f))/(2*e)-1.1*f
                D = (4*diff(.0005)-diff(.001))/3
                measured = np.array([np.vdot(F,D),np.vdot(D,B)])/N
                worst = max(worst,np.max(abs(measured-H@[a,beta])))
        print('periods',L,'nodes',N,'max projected error %.3g'%worst)
        assert worst < 2e-7

# Nonlinear charge-preserving radial motion. Constant-stiffness control
# would have zero mixed curvature. A constant density restores phase motion.
def force(R,h):
    return 1+4/(1+R**2)**2-2+.1*R**2+h
for eps in (1e-3,1e-4,1e-5):
    rate = np.sqrt(.15)
    a = np.sqrt(3.)
    def crossing(_,y):
        return y[1]
    crossing.direction = -1
    # Positive carrier, Q=2 sqrt(1.1), exact fixed-charge equation.
    om = np.sqrt(1.1)
    target = np.sqrt(4*1.1-1.8)
    for step in (.1,.05):
        def run(rhs,y,T,event=None):
            return solve_ivp(rhs,(0,T),y,method='DOP853',rtol=2e-13,atol=1e-15,
                             max_step=step,events=event)
        stable = run(lambda _,y:[y[1],1.1/y[0]**3-y[0]*force(y[0],1)],
                     [1+eps,0],16,crossing)
        measured = 2*np.pi/np.mean(np.diff(stable.t_events[0]))
        unstable = run(lambda _,y:[y[1],-y[0]*force(y[0],.45)],[a+eps,rate*eps],4)
        growth = np.log((unstable.y[0,-1]-a)/eps)/4
        phase = run(lambda _,y:-1j*force(abs(y),.45)*y,[complex(a+eps)],4)
        assert stable.success and unstable.success and phase.success
        drift = np.max(abs(abs(phase.y)-a-eps))
        print('kick %g step %g wave %.9f growth %.9f phase drift %.2g' %
              (eps,step,measured,growth,drift))
        assert abs(measured-target)<2e-5 and abs(growth-rate)<.005 and drift<1e-11

# Directed nonzero-current branch. Use the projected G derivative above
# to measure the time generator, then check K - sigma J s.
p = 1.
F = np.exp(2j*x)
B = np.ones_like(x)
H = np.array([[3*16-8-1+1.1-8,1.1-4],[1.1-4,.1]])
Jc = np.diag([1j,-1j])
rates, vec = np.linalg.eig(-Jc@H)
a,beta = vec[:,np.argmax(abs(rates))]
f = a*F+beta.conjugate()*B
rhs = -1j*(4*diff(.0005)-diff(.001))/3
observed = np.array([np.vdot(F,rhs),np.vdot(rhs,B)])/N
z = np.array([a,beta])
good,bad = [np.linalg.norm(H@z+sign*Jc@observed) for sign in (-1,1)]
print('directed phase pencil residual minus %.3g plus %.3g'%(good,bad))
assert good < 1e-7 and bad > 1
