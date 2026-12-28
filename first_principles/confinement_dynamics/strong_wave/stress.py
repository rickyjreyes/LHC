"""Diagnostic on the same archived n=10 state. No fit of a kinetic coefficient."""
from rings import Ring,np
from loop import second
import scipy.sparse as sp,json
def check(h,pad,Z):
    s=Ring(10,4,.1,18,inner=pad,outer=pad,Z=Z,h=h)
    o=s.tune(-.3625,9400)
    v=s.v
    E=o['E']+.3625*s.M
    a=1+4/(1+v*v/s.r)
    F=second(2*s.Nz,h)
    Z2=sp.kron(sp.eye(s.Nr),F[s.Nz:,s.Nz:]+F[s.Nz:,:s.Nz][:,::-1])
    Lv=s.L@v
    # int rho |partial_i u|^2 = -int rho Re(u* partial_ii u) - int (partial_i rho)^2 /2.
    # For U exp(in phi), integral rho Re(u* partial_ii u) = -3 amplitude - phase.
    rows=[]
    for name,l,phase in [('axis',Z2@v,0.),('plane',(Lv-Z2@v)/2,s.dot(v*v/s.r*v,100*v/s.r**2)/2)]:
        G=-s.dot(v,l)
        G1=(-s.dot(v**3/s.r,l)+2*phase)/3
        D=s.dot(a*Lv,l)
        rows.append(dict(axis=name,I0=2*G,increment=2*G1,stress_ratio=4*(D-G)/E))
    return dict(h=h,E=E,rows=rows)
print(json.dumps([check(.6,24,22),check(.5,28,26)],indent=2))
