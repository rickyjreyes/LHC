"""Profile over amplitude and smooth rates at fixed direction."""
from analysis import *
from scipy.optimize import minimize_scalar

def profiles():
    a=json.load(open('diagnostics.json'))
    out={}
    for d in [4,6,8]:
        m=a['joint'][f'{d}/0.5']['H3']
        best=m['nll']
        curve=[]
        for phase in np.linspace(-np.pi,np.pi,73):
            def objective(amp):
                return 2*(joint(d,.5,'H3',harmonic(amp,phase))['nll']-best)
            opt=minimize_scalar(objective,method='bounded',bounds=(0,2),options={'xatol':1e-5})
            curve.append([phase,opt.x,opt.fun])
        out[d]=curve
    output('profiles.json',out)

if __name__=='__main__':
    profiles()
