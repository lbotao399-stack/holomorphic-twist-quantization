#!/usr/bin/env python3
"""Markdown tables from out/analysis_sigma.json (README) and a compact JSON digest."""
import json, re, sys
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
NAMES = {"c": "c", "b": "f^", "g": "phibar", "be": "psi^_+"}


def pair_name(p):
    X, dX, Y, dY = p
    f = lambda n, d: ("D_{+%s}" % d if d else "") + NAMES[n]
    return f"tr({f(X, dX)} {f(Y, dY)})"


def fac(s):
    try:
        e = sp.sympify(s, locals={"sigma": sp.Symbol("sigma")})
        return str(sp.factor(e))
    except Exception:
        return s


def compact(entries, maxn=6):
    if not entries:
        return "0"
    parts = [f"{fac(e['coefficient'])} [{' '.join(e['fields'])}]" for e in entries[:maxn]]
    more = f" (+{len(entries) - maxn} more)" if len(entries) > maxn else ""
    return "; ".join(parts) + more


def main(path=OUT / "analysis_sigma.json"):
    res = json.load(open(path))
    lines = ["| operator | couplings | delta A_O (sigma-dep. log of O^CT) | delta A_P | delta {A_S,O} | delta s_1 | locks L,D (all sigma) | class of delta s_1 | U_sigma terms |",
             "|---|---|---|---|---|---|---|---|---|"]
    for r in res:
        c = r["checks"]
        locks = all(v for k, v in c.items() if k.startswith("(L)") or k.startswith("(D)") or k.startswith("(dL)") or k.startswith("(dD)"))
        cls = c.get("(C) cohomology class of delta s_1 = 0 (all parts; holo_exact)")
        U = sum(len(v) for k, v in r.items() if k.startswith("transport U_sigma"))
        ds1 = sum(len(v) for k, v in r.items() if k.startswith("delta s_1 O ["))
        lines.append(f"| {pair_name(r['pair'])} | {r['restriction']} | {compact(r['delta A_O (sigma part)'], 4)} | "
                     f"{compact(r['delta A_P'], 3)} | {compact(r['delta {A_S, O}'], 3)} | {ds1} terms | {locks} | "
                     f"{cls} | {U} |")
    print("\n".join(lines))


if __name__ == "__main__":
    main(*(sys.argv[1:] or []))
