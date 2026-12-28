"""How each decay rate answers a change of the vector coefficient C9 at one q2.

    python response.py          needs flavio; writes data/response.json. Reads no measurement.

A resonance that decays to muons through a virtual photon adds a complex, q2 dependent term d
to C9. The rate is quadratic in it: rate/SM = 1 + a Re d + b Im d + c |d|^2.
"""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOP = {"B+->Kmumu": 22.85, "B0->Kmumu": 22.85, "B0->K*mumu": 19.2, "B+->K*mumu": 19.2, "Bs->phimumu": 18.8,
       "Lambdab->Lambdamumu": 20.2}


def rates(job):
    import flavio
    decay, q2 = job
    out = []
    for d in (0, .5, -.5, .5j, -.5j):
        wc = flavio.WilsonCoefficients()
        if d:
            wc.set_initial({"C9_bsmumu": d}, 4.8)
        out.append([flavio.np_prediction(f"dBR/dq2({decay})", wc, q2=v) for v in q2])
    s, p, m, ip, im = np.array(out, float)
    c, c2 = (p + m - 2 * s) / .5 / s, (ip + im - 2 * s) / .5 / s     # (f(h)+f(-h)-2f)/(2h^2), h = 1/2
    return dict(q2=list(q2), sm=s.tolist(), a=((p - m) / s).tolist(), b=((ip - im) / s).tolist(), c=c.tolist(),
                c_from_imaginary=c2.tolist())


if __name__ == "__main__":
    grid = np.unique(np.r_[np.geomspace(.05, 8.5, 34), np.linspace(8.5, 14, 14), np.linspace(14, 22.85, 32)])
    jobs = [(d, [float(v) for v in grid if v <= t]) for d, t in TOP.items()]
    with ProcessPoolExecutor(4) as ex:
        out = dict(zip(TOP, ex.map(rates, jobs)))
    for d, r in out.items():
        print(d, "largest |c - c_imag|", np.abs(np.array(r["c"]) - r["c_from_imaginary"]).max().round(5))
    (HERE / "data/response.json").write_text(json.dumps(out) + "\n")
