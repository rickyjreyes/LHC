"""Run from transfer/ with python run.py. See PROTOCOL.md."""
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.stats import chi2, ncx2

K = 3.512912912912913
INTERVALS = ((.1, 8), (11, 12.5), (14.5, 19))
SOURCE = '../lhcb_wct_analysis_kit/outputs_sideband_subtracted/sideband_subtracted_bins.csv'


def inside(lo, hi):
    return np.logical_or.reduce([(lo >= a-1e-10) & (hi <= b+1e-10)
                                 for a, b in INTERVALS])


def basis(x):
    return np.column_stack((np.cos(K*x), np.sin(K*x)))


def gls(y, edges, nodes, weights, cov):
    """Per SM model. Nodes in GeV², weights include SM and quadrature
    and bin-width division. Supply externally validated total covariance."""
    lo, hi = np.asarray(edges).T
    if (len(y) < 8 or len(y) != len(lo) or not inside(lo, hi).all()
            or (hi <= lo).any() or (lo[1:] < hi[:-1]).any()
            or nodes.shape != weights.shape or len(nodes) != len(y)
            or not ((nodes >= lo[:, None]) & (nodes <= hi[:, None])).all()
            or cov.shape != (len(y), len(y)) or not np.allclose(cov,cov.T,atol=0)):
        raise ValueError('ineligible bins or covariance')
    x = np.log(nodes)
    design = np.stack([(weights*f).sum(1) for f in
                       (1, x, np.cos(K*x), np.sin(K*x))], axis=1)
    white = np.linalg.cholesky(cov)
    d = np.linalg.solve(white, design)
    if np.linalg.matrix_rank(d) != 4:
        raise ValueError('unidentified')
    r = np.linalg.solve(white, y-design[:, 0])
    q = np.linalg.qr(d)[0][:, 2:]
    t = np.sum((r @ q)**2)
    def power(amplitude, phase):
        shift = d[:, 2:] @ (amplitude*np.array([np.cos(phase), -np.sin(phase)]))
        return ncx2.sf(chi2.isf(.05, 2), 2, np.sum((shift @ q)**2))
    return t, chi2.sf(t, 2), power


def data(path=SOURCE):
    raw = Path(path).read_text().strip()+'\n'
    if hashlib.sha256(raw.encode()).hexdigest() != '2ed909dbf20864783ad7c1f7ff3c6b9fd28e8ca50583a5a8a073bb7a9d719e2d':
        raise ValueError('count archive changed')
    a = np.loadtxt(path, delimiter=',', skiprows=1)
    h = np.log(190)/480
    x = a[:, 0]
    keep = inside(np.exp(x-h), np.exp(x+h))
    return a[keep][:, [0,2,3,4]].T


def fit(y, n, d):
    """Batched binomial Newton fits. Omit constants common to both models."""
    y = np.atleast_2d(y)
    b = np.zeros((len(y), d.shape[1]))
    products = (d[:, :, None]*d[:, None, :]).reshape(len(n), -1)
    for _ in range(40):
        p = expit(b @ d.T)
        info = ((n*p*(1-p)) @ products).reshape(len(y), len(d.T), -1)
        step = np.linalg.solve(info, ((y-n*p) @ d)[..., None])[..., 0]
        b += step
        if np.max(abs(step)) < 1e-9:
            eta = b @ d.T
            return (y*eta-n*np.logaddexp(0, eta)).sum(1), b
    raise RuntimeError('fit failed')


def analyze(x, y, side, degree, rng, inject=False):
    n = (y+side).astype(int)
    d = np.polynomial.chebyshev.chebvander(2*(x-x.min())/np.ptp(x)-1, degree)
    full = np.column_stack((d, basis(x)))
    eta = d @ fit(y, n, d)[1][0]

    def score(z):
        ll, b = fit(z, n, full)
        return 2*(ll-fit(z, n, d)[0]), b[:, -2:]

    def simulate(offset, count):
        return tuple(map(np.concatenate, zip(*[
            score(rng.binomial(n, expit(eta+offset), (100, len(n))))
            for _ in range(count//100)])))

    t, coef = score(y)
    null, _ = simulate(0, 10000)
    hits = int((null >= t[0]).sum())
    out = dict(T=t.item(), beta=coef[0].tolist(), hits=hits,
               p=(hits+1)/10001, critical=np.sort(null)[-500])
    if inject:
        out['injections'] = []
        for amp in (.1, .3):
            for phase in np.arange(4)*np.pi/2:
                z, beta = simulate(amp*np.cos(K*x+phase), 1000)
                out['injections'].append(dict(A=amp, phase=phase,
                    power=float((z > out['critical']).mean()),
                    mean_beta=beta.mean(0).tolist()))
    return out


if __name__ == '__main__':
    x, s, l, h = data()
    rng = np.random.default_rng(20261221)
    results = {}
    for label, y, side, degree in [('pooled6', s, l+h, 6), ('pooled4', s, l+h, 4),
                                   ('pooled8', s, l+h, 8), ('low6', s, l, 6),
                                   ('high6', s, h, 6), ('control6', l, h, 6)]:
        results[label] = analyze(x, y, side, degree, rng, label == 'pooled6')
        print(label, results[label]['T'], results[label]['p'], flush=True)
    Path('results.json').write_text(json.dumps(results, indent=2)+'\n')
