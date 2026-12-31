"""The two frozen identification checks T1 and T2 (predictions.json). Published masses only, in data/identification.json. They can exclude and cannot support.
The ground band of a neutral ring needs (m(2++) - m(0++)) / (m(1+-) - m(0++)) = 3 within 20%.     python identify.py   writes results/identify.json"""
import json
from pathlib import Path

HERE = Path(__file__).parent


def ratio(m):
    (a, ea), (b, eb), (c, ec) = m["0++"], m["1+-"], m["2++"]
    r = (c - a) / (b - a)
    return r, ((ec / (b - a)) ** 2 + (r * eb / (b - a)) ** 2 + ((r - 1) * ea / (b - a)) ** 2) ** .5


def main():
    d, out = json.loads((HERE / "data/identification.json").read_text()), {}
    for k, s in d["states"].items():
        r, e = ratio(s)
        order = sorted((x for x in s), key=lambda x: s[x][0])
        out[k] = dict(test="T2" if k.startswith("glueball") else "T1", ratio=r, error=e, required=[2.4, 3.6], ratio_ok=2.4 <= r <= 3.6, order=order, order_ok=order == [x for x in ("0++", "1+-", "2++", "3+-") if x in s])
        out[k]["passed"] = out[k]["ratio_ok"] and out[k]["order_ok"]
    return out


if __name__ == "__main__":
    o = main()
    (HERE / "results/identify.json").write_text(json.dumps(o, indent=1) + "\n")
    for k, v in o.items():
        print(f"{v['test']} {k:16s} ratio {v['ratio']:.3f} +- {v['error']:.3f}  order {v['order']}  {'PASS' if v['passed'] else 'FAIL'}")
