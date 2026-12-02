#!/usr/bin/env python3
"""Stage 36: rewrite two-leg engine outputs in spinor components.

V_mu(p) -> V_{+a}(p), V_{-a}(p) with sum_mu w_mu V_mu = sum_a A_a V_{+a} + B_a V_{-a} (V_{+-a} = sigma^mu_{+-a} V_mu);
momenta b_mu (p1), c_mu (p2) -> bp_a = sigma^mu_{+a} b_mu, bm_a = sigma^mu_{-a} b_mu (and cp, cm).
Engine dotted index a = 1, 2 (engine 'dot+' = 1).  Library: spinor_terms(entries) -> list of (monomial string, coefficient).
"""
from pathlib import Path
import re, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import ol_engine as E  # noqa: E402

SIG = E.MC.SIG
B4, C4 = E.BSYM, E.CSYM
bp, bm, cp, cm = sp.symbols("bp1 bp2"), sp.symbols("bm1 bm2"), sp.symbols("cp1 cp2"), sp.symbols("cm1 cm2")
LOC = {"I": sp.I, "sqrt": sp.sqrt, "log3_2": sp.Symbol("log3_2"), "log2": sp.Symbol("log2"), "g": sp.Symbol("g")}
for s in list(B4) + list(C4):
    LOC[str(s)] = s


def full_sub(V, plus, minus):
    eqs = [sp.Eq(plus[a], sum(SIG[mu][0, a] * V[mu] for mu in range(4))) for a in range(2)] + \
          [sp.Eq(minus[a], sum(SIG[mu][1, a] * V[mu] for mu in range(4))) for a in range(2)]
    return sp.solve(eqs, V, dict=True)[0]


SUB = {**full_sub(B4, bp, bm), **full_sub(C4, cp, cm)}
Ap = sp.symbols("Vp1 Vp2 Vm1 Vm2")
# V_mu in terms of V_{+a}, V_{-a}: invert V_{+a} = sum_mu SIG[mu][0,a] V_mu, V_{-a} = sum_mu SIG[mu][1,a] V_mu
Vmu = sp.symbols("V0:4")
_sol = sp.solve([sp.Eq(Ap[a], sum(SIG[mu][0, a] * Vmu[mu] for mu in range(4))) for a in range(2)] +
                [sp.Eq(Ap[2 + a], sum(SIG[mu][1, a] * Vmu[mu] for mu in range(4))) for a in range(2)], Vmu, dict=True)[0]
PAT = re.compile(r"(.+)\((-?\w+)\)")


def spinor_terms(entries):
    """entries: [{'fields': [...], 'coefficient': str}] -> {monomial string: sympy coefficient} in spinor components"""
    out = {}
    for e in entries:
        coef = sp.expand(sp.sympify(e["coefficient"], locals=LOC).subs(SUB, simultaneous=True))
        factors = [sp.Integer(1)]
        labels = []
        for f in e["fields"]:
            if f == "eta":
                continue
            m = PAT.fullmatch(f)
            name, mode = m.group(1), m.group(2)
            if name in ("V0", "V1", "V2", "V3"):
                labels.append(("V", mode, _sol[Vmu[int(name[1])]]))
            else:
                labels.append((name, mode, None))
        # expand V_mu into spinor components
        terms = [(coef, [])]
        for name, mode, expr in labels:
            new = []
            for c, lab in terms:
                if expr is None:
                    new.append((c, lab + [f"{name}({mode})"]))
                else:
                    for k, comp in enumerate(["V_+1", "V_+2", "V_-1", "V_-2"]):
                        cc = sp.expand(expr.coeff(Ap[k]))
                        if cc != 0:
                            new.append((sp.expand(c * cc), lab + [f"{comp}({mode})"]))
            terms = new
        for c, lab in terms:
            key = " ".join(lab)
            out[key] = sp.expand(out.get(key, 0) + c)
    return {k: sp.factor(v) for k, v in out.items() if sp.expand(v) != 0}


if __name__ == "__main__":
    import json
    d = json.load(open(sys.argv[1]))
    for k, v in spinor_terms(d).items():
        print(k, ":", v)
