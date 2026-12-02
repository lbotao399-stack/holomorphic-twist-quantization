#!/usr/bin/env python3
"""Stage 34 / complex_rep: tensor form of the chain-level W-dependence (wdep.py) and of the Yukawa operator logs.

On the pair (phibar_J, psihat^I) the y-dependent part of the raw G0 cut graphs and the y ybar part of the unmarked
log are fitted to the single tensor
    T^{I}{}_{J}{}^{M}{}_{K} := sum_L Wbar^{IKL} W_{JML}
with W_{IJK} = -y (tr(E_I E_J E_K) + tr(E_I E_K E_J)) (engine action -> live L-pot, -F^I d_I W) and
Wbar^{IJK} = +ybar (tr(E_rI E_rJ E_rK) + tr(E_rI E_rK E_rJ)) (tree_dict.py), on the monomials
    log(3/2) * F^M(p1) phibar_K(p2)   (cut, G0)        and        psi_+^M(p1) phibar_K(p2)   (unmarked log)
of the single attachment phibar_J(k1) psihat^I(-k3) (outputs from the phibar side at p1).
Engine letters: phibar_eng(c) = -phibar_{rev c}, Psi_eng(c) = psihat^c, F_eng(c) = F^c, psi_eng(c) = psi^c.
Writes out/wfit.json
"""
import itertools, json, re
import sympy as sp

import cr_engine as CE
import art as AR

E = CE.E
y, yb = E.YSYM, E.YBSYM
PAT = re.compile(r"(.+)\((-?\w+)\)")
LOC = {"I": sp.I, "sqrt": sp.sqrt, "log3_2": sp.Symbol("log3_2")}
for s_ in E.BASE:
    LOC[str(s_)] = s_


def W(T, a, b, c):
    Ea, Eb, Ec = ({tuple(a): 1}, {tuple(b): 1}, {tuple(c): 1})
    return -y * (T.tr(T.mul(T.mul(Ea, Eb), Ec)) + T.tr(T.mul(T.mul(Ea, Ec), Eb)))


def Wb(T, a, b, c):
    r = CE.rev
    return W(T, r(a), r(b), r(c)) * (-yb / y)


def run(NG=2, NT=3):
    CE.configure(NG, NT)
    T = AR.Tensors(NG, NT)
    MI = T.MI
    d = json.load(open(CE.OUT / f"kern_NG{NG}NT{NT}_g_be.json"))
    rows, ratios = [], {"cut log(3/2) F phibar (G0)": set(), "unmarked log psi_+ phibar": set()}
    for key, conf in d["configs"].items():
        cX, cY = [tuple(int(ch) for ch in part) for part in key.split("|")]
        J, I = CE.rev(cX), cY                   # phibar_eng(cX) = -phibar_J, Psi(cY) = psihat^I
        for oc, rec in conf["outputs"].items():
            if oc.startswith("B1"):
                continue
            c1, c2 = [tuple(int(ch) for ch in part) for part in oc.split("|")]
            M_, K = c1, CE.rev(c2)              # F^M / psi^M at p1, phibar_eng(c2) = -phibar_K at p2
            if CE.is_gauge_colour(M_) or CE.is_gauge_colour(K):
                continue                        # gauge outputs (c c): no F phibar / psi phibar monomial
            tens = sp.expand(sum(Wb(T, I, K, L) * W(T, J, M_, L) for L in MI))
            pred_factor = tens * (-1) * (-1)    # input phibar sign, output phibar sign
            for tag, field, ent in (("cut log(3/2) F phibar (G0)", "F", rec.get("T raw log(3/2) G0", [])),
                                    ("unmarked log psi_+ phibar", "psi_+", rec.get("unmarked log(L/eps) A_O G0", []))):
                val = 0
                for e in ent:
                    names = [PAT.fullmatch(f).group(1) for f in e["fields"] if f != "eta"]
                    if names == [field, "bar_phi"]:
                        c = sp.expand(sp.sympify(e["coefficient"], locals=LOC))
                        val += sp.expand(c.coeff(y) * y) if c.has(y) else 0
                val = sp.expand(val)
                if val == 0 and pred_factor == 0:
                    continue
                r = sp.simplify(val / pred_factor) if pred_factor != 0 else "predicted 0, engine " + str(val)
                ratios[tag].add(str(r))
                rows.append({"config": key, "outputs": oc, "piece": tag, "engine": str(val), "tensor": str(pred_factor),
                             "ratio": str(r)})
    res = {"distinct ratios engine/tensor": {k: sorted(v) for k, v in ratios.items()}, "rows": rows}
    CE.dump(CE.OUT / "wfit.json", res)
    print(json.dumps(res["distinct ratios engine/tensor"], indent=1))


if __name__ == "__main__":
    run()
