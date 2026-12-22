"""Profile the log-background interpolation under both hypotheses."""
from analysis import joint, np, output
from scipy.optimize import minimize_scalar


def profile(d,f,model):
    def loss(t):
        return joint(d,f,model,weight=t)['nll']
    grid=np.linspace(0,1,21)
    values=[loss(t) for t in grid]
    i=int(np.argmin(values))
    optimum=minimize_scalar(loss,bounds=(grid[max(i-1,0)],grid[min(i+1,20)]),
                            method='bounded')
    nll,t=min((values[i],grid[i]),(optimum.fun,optimum.x))
    return dict(weight=t,nll=nll,grid_nll=values)


if __name__=='__main__':
    results={}
    for d in (4,6,8):
        for f in (.2,.5,.8):
            a,b=[profile(d,f,m) for m in ('H1','H3')]
            t=2*(a['nll']-b['nll'])
            fixed=2*(np.array(a['grid_nll'])-b['grid_nll'])
            assert t>=-1e-5 and fixed.min()>=-1e-5
            results[f'{d}/{f}']=dict(H1=a,H3=b,T=t,fixed_T=fixed)
            print(d,f,*np.round([fixed[10],t,a['weight'],b['weight']],3))
    output('interpolation.json',results)
