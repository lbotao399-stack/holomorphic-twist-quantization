#!/usr/bin/env python3
"""README.md = head + results (generated from out/*.json) + bulk + method + conventions + discrepancies + status + files."""
import json
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
NAMES = {"c": "c", "b": "fhat", "g": "phibar", "be": "psihat_+"}
ORDER = ["c_c", "c_g", "c_be", "c_b", "g_g", "g_be", "be_be", "b_g", "b_be", "b_b",
         "c1_c2", "c1_c", "c1_g", "c1_be", "c1_b", "g1_be", "g_be1"]


def pname(p):
    X, dX, Y, dY = p
    f = lambda n, d: (f"D_{{+{'+' if d == '1' else '-'}}}" if d else "") + NAMES[n]
    return f"tr({f(X, dX)} {f(Y, dY)})"


def fac(s):
    try:
        return str(sp.factor(sp.sympify(s.replace("sigma", "s")))).replace("s", "sigma").replace("sigmaqrt", "sqrt")
    except Exception:
        return s


def results():
    an = json.load(open(OUT / "analysis_sigma.json"))
    tf = {}
    for p in OUT.glob("transport_fit_*.json"):
        tf.update(json.load(open(p)))
    lines = ["## Results", "",
             "### Checks per pair (all exact, sigma symbolic; W = Wbar = 0 and y, ybar formal)", "",
             "| pair | couplings | (L),(D) three-CT locks, all sigma | (dL),(dD) sigma parts | (Z) closure | (C) class of delta s_1 = 0 | (C') class sigma-free | (U) transport local |",
             "|---|---|---|---|---|---|---|---|"]
    for r in an:
        c = r["checks"]
        g = lambda k: "yes" if c.get(k) else ("NO" if k in c else "-")
        lines.append(f"| {pname(r['pair'])} | {r['restriction']} | {g('(L) M A_O - {A_S,O} = A_P  (all sigma)')}, "
                     f"{g('(D) -M B_O + {B_S,O} - div(cut) + B_P = 0  (all sigma)')} | "
                     f"{g('(dL) sigma part: M dA_O - {dA_S,O} = dA_P')}, {g('(dD) sigma part of (D)')} | "
                     f"{g('(Z) M s_1^sigma O = 0 (all parts)')} | {g('(C) cohomology class of delta s_1 = 0 (all parts; holo_exact)')} | "
                     f"{g(chr(40) + 'C' + chr(39) + ') class of s_1^sigma: no sigma, no logs')} | "
                     f"{g('(U) delta s_1 = M U_sigma with U_sigma local (exact identity)')} |")
    lines += ["", "tr(fhat fhat): (Z), (C), (U) test the closure M s_1 O = 0 without the term s_1(s_0 O). fhat fhat is the one "
              "pair where the sigma-part of s_1(s_0 O) on two fields is nonzero; with it the closure "
              "M delta s_1 O + delta s_1(s_0 O) = 0 holds exactly in every part (closure_nonclosed.py, out/closure_b_b.json). "
              "Its transport needs U_sigma on the three-letter s_0 O: open."]
    lines += ["", "### sigma-dependent pieces per pair (engine normalization, gl(2) traced, units g^2/16pi^2)", "",
              "| pair | delta A_O (log of O^CT) | delta A_P ((s_0 O)^CT) | delta {A_S, O} | delta s_1 (terms) |",
              "|---|---|---|---|---|"]
    for r in an:
        if r["restriction"] != "y, ybar formal":
            continue
        k = "_".join(f"{a}{b}" for a, b in ((r["pair"][0], r["pair"][1]), (r["pair"][2], r["pair"][3])))
        fit = tf.get(":".join(r["pair"]), {}).get("logs", {}).get("y", {}).get("fit")
        dA = "; ".join(f"{fac(v)} [{n}]" for n, v in fit.items()) if fit else (
            "0" if not r["delta A_O (sigma part)"] else f"{len(r['delta A_O (sigma part)'])} terms")
        ds1 = sum(len(v) for kk, v in r.items() if kk.startswith("delta s_1 O ["))
        lines.append(f"| {pname(r['pair'])} | {dA} | {len(r['delta A_P'])} terms | {len(r['delta {A_S, O}'])} terms | {ds1} |")
    lines += ["", "### Transport U_sigma (symmetrized local primitive of delta s_1, fitted to named operators)", ""]
    for key, v in tf.items():
        for part, d in v.get("U", {}).items():
            if isinstance(d, dict):
                lines.append(f"* {key} [{part}]: " + "; ".join(f"{fac(x)} {n}" for n, x in d["fit"].items())
                             + ("" if not d["residual"] else f" (+{len(d['residual'])} unfitted terms, see JSON)"))
            else:
                lines.append(f"* {key} [{part}]: {d}")
    return "\n".join(lines)


def ch61_table():
    p = OUT / "ch61_open.json"
    if not p.exists():
        return "(open-index runs pending)"
    d = json.load(open(p))
    ix = lambda t: str(int(t) + 1)
    rows = ["| operator -> output (gl(2) doublet, article indices) | sigma-part of log coefficient | other sigma-parts of the graphs | delta (s_0 O)^CT |",
            "|---|---|---|---|"]
    for tag, v in d["op"].items():
        ij, kl = tag.replace("open", "").split("_out")
        s0 = [k for k in d["s0"] if k.startswith(f"open{ij}_out{kl}")]
        s0c = ("0" if not d["s0"][s0[0]]["nonzero sigma-parts"] else str(d["s0"][s0[0]]["nonzero sigma-parts"])) if s0 else "-"
        rows.append(f"| O_{ix(ij[0])}^{ix(ij[1])} -> phibar_{ix(kl[0])} psihat^{ix(kl[1])} | {fac(v['delta A_O / O_K^L (units g^2/16pi^2)'])} "
                    f"(multiple of the component: {v['delta A_O is a multiple of O_K^L']}; M delta A_O = {'0' if not v['M delta A_O'] else 'nonzero'}) | "
                    f"{v['other nonzero sigma-parts'] or 'none'} | {s0c} |")
    for tag, v in d["gauge_outputs"].items():
        ij, ce = tag.replace("open", "").split("_gauge")
        s0 = [k for k in d["s0"] if k.startswith(f"open{ij}_gauge{ce}")]
        s0c = ("0" if not d["s0"][s0[0]]["nonzero sigma-parts"] else str(d["s0"][s0[0]]["nonzero sigma-parts"])) if s0 else "-"
        rows.append(f"| O_{ix(ij[0])}^{ix(ij[1])} -> ghost/gaugino outputs at E_{ix(ce[0])}{ix(ce[1])}, E_{ix(ce[2])}{ix(ce[3])} | 0 | "
                    f"{v['nonzero sigma-parts'] or 'none'} | {s0c} |")
    rows.append("")
    rows.append("Tensor fit: " + "; ".join(f"{k}: {fac(str(x)) if isinstance(x, str) else x}" for k, x in d.get("tensor fit", {}).items()))
    return "\n".join(rows)


def main():
    parts = [(HERE / "README_head.md").read_text(), results()]
    if (HERE / "README_ch61.md").exists():
        parts.append((HERE / "README_ch61.md").read_text().replace("RESULTS_TABLE_CH61", ch61_table()))
    for f in ("README_bulk.md", "README_logs.md", "README_method.md", "README_conventions.md",
              "README_discrepancy.md", "README_claims.md", "README_status.md", "README_files.md"):
        p = HERE / f
        if p.exists():
            parts.append(p.read_text())
    (HERE / "README.md").write_text("\n\n".join(parts) + "\n")
    print("README.md written", len("\n".join(parts)))


if __name__ == "__main__":
    main()
