#!/usr/bin/env python3
"""Stage 35: LaTeX tables and TikZ graph atlases for ch06, generated from out/analysis_<pair>_matter_B.json and
out/pg_<pair>_matter_B.json.  Every number printed is read from those files (no hand-typed values).

For each pair (X, Y):
  * graphs of the standard gauge (G0) and of the split gauge (GS), named by the BV origin of the cut
    (O: cut next to the operator, QME: cut between the two vertices), the field on the cut line, and, when several
    graphs share these, the internal line that distinguishes them;
  * weight of each graph on each term of the kernel entry (class weight; rational + log(3/2) part);
  * a TikZ triangle per graph with the article's line styles; violet xi legs where the graph uses a xi-linear
    letter component (Fbar^dd of psihat_+, lambda^dd- of fhat) or a xi-vertex of (L-bv-xi).
Writes tex/table_<X>_<Y>.tex, tex/atlas_<X>_<Y>.tex and prints a summary.
"""
from pathlib import Path
import json, sys
from fractions import Fraction
import sympy as sp

import aggregate as A

HERE = Path(__file__).resolve().parent
OUTD = HERE / "tex"
OUTD.mkdir(exist_ok=True)

TEXSP = {"V": "V", "lbar": r"\bar{\lambda}", "lambda_+": r"\lambda_+", "lambda_-": r"\lambda_-", "D": "D",
         "c": r"\ghc", "cprime": r"\ghc'", "Bprime": "B'", "phi": r"\phi", "psi_+": r"\psi_+", "psi_-": r"\psi_-",
         "F": "F", "bar_phi": r"\bar{\phi}", "psibar": r"\bar{\psi}", "bar_F": r"\bar{F}",
         "phibar": r"\bar{\phi}", "psihat": r"\hat{\psi}_+", "fhat": r"\fhat", "lbarL": r"\bar{\lambda}"}
LETTER_TEX = {"c": r"\ghc", "b": r"\fhat", "g": r"\bar{\phi}", "be": r"\hat{\psi}_+", "l1": r"\bar{\lambda}",
              "l2": r"\bar{\lambda}"}
OUT_TEX = {"c": r"\ghc", "b": r"\fhat", "g": r"\bar{\phi}", "be": r"\hat{\psi}_+"}


def tex_species(s):
    anti = s.endswith("^dd")
    b = s[:-3] if anti else s
    t = TEXSP[b]
    return t + r"^\ddagger" if anti else t


def line_style(gauge, a, b, cut):
    """TikZ style of a line with end species a, b"""
    if cut:
        return "fcut"
    aa, ba = a.endswith("^dd"), b.endswith("^dd")
    sa, sb = a.replace("^dd", ""), b.replace("^dd", "")
    letters = {"phibar": "bar_phi", "psihat": "psi_+", "fhat": "V", "c": "c"}
    sa, sb = letters.get(sa, sa), letters.get(sb, sb)
    pair = {sa, sb}
    if aa or ba:  # field - antifield propagator: Dolbeault line or pole-free contact
        contacts = [{"lbar", "V"}, {"D", "lambda_+"}, {"F", "psi_+"}, {"psi_-", "phi"}, {"Bprime", "cprime"}]
        return "fcon" if pair in contacts else ("fhol" if gauge == "GS" else "fcon")
    if pair == {"V"}:
        return "fglu"
    if pair == {"V", "D"}:
        return "fmixVD"
    if pair <= {"c", "cprime"}:
        return "fgho"
    if pair <= {"phi", "bar_phi"}:
        return "fbos"
    if pair <= {"D", "F", "bar_F", "Bprime"}:
        return "fcon"
    return "ffer"


XI_VERTICES = [{"V", "V", "lambda_+^dd"}, {"V", "V", "lambda_-^dd"}, {"V", "lbar", "D^dd"}, {"V", "bar_phi", "psibar^dd"},
               {"V", "psibar", "bar_F^dd"}, {"lambda_+", "bar_phi", "bar_F^dd"}, {"lambda_-", "bar_phi", "bar_F^dd"}]


def raw_graph_info(pgpath):
    """per aggregated key: set of operator components on lines 1, 3; xi at I1 / I2; output species"""
    r = json.loads(Path(pgpath).read_text())
    X, Y = r["pair"][0], r["pair"][2]
    info = {}
    for gr in r["graphs"]:
        k = A.graph_key(gr, X, Y)
        d = info.setdefault(k, {"opcomp": set(), "xi1": False, "xi2": False, "out1": set(), "out2": set()})
        l1, l2, l3 = gr["legs"]["line1"], gr["legs"]["line2"], gr["legs"]["line3"]
        sp_ = lambda s: A.species(s.split("@")[0])
        d["opcomp"] |= {sp_(l1[0]), sp_(l3[1])}
        for part in ("rational", "log(3/2)"):
            for t in gr[part]:
                o = [f for f in t["fields"] if f != "eta"]
                o1 = A.species(o[0].split("(")[0]); o2 = A.species(o[1].split("(")[0])
                d["out1"].add(o1); d["out2"].add(o2)
                if {sp_(l1[1]), sp_(l2[0]), o1} in XI_VERTICES or sorted([sp_(l1[1]), sp_(l2[0]), o1]) in [sorted(v) for v in XI_VERTICES]:
                    d["xi1"] = True
                if sorted([sp_(l2[1]), sp_(l3[0]), o2]) in [sorted(v) for v in XI_VERTICES]:
                    d["xi2"] = True
    return r, info


def frac_tex(x):
    x = sp.nsimplify(x)
    if x == 0:
        return "0"
    p, q = sp.fraction(x)
    s = "-" if x < 0 else ""
    p = abs(p)
    return f"{s}{p}" if q == 1 else f"{s}\\tfrac{{{p}}}{{{q}}}"


def weight_tex(w):
    rat, lg = sp.nsimplify(w["rat"]), sp.nsimplify(w["log"])
    parts = []
    if rat != 0:
        parts.append(frac_tex(rat))
    if lg != 0:
        c = frac_tex(lg)
        if c == "1":
            c = ""
        elif c == "-1":
            c = "-"
        term = f"{c}\\log\\tfrac{{3}}{{2}}" if c not in ("", "-") else f"{c}\\log\\tfrac{{3}}{{2}}"
        if parts and not term.startswith("-"):
            term = "+" + term
        parts.append(term)
    return "$" + ("".join(parts) if parts else "0") + "$"


def term_label(k, X, Y):
    """class key 'A(p1) B(p2) [eta]' -> article output structure"""
    a, b = k.split(" ")[0], k.split(" ")[1]
    la, lb = a.split("(")[0], b.split("(")[0]
    return f"$\\partial{OUT_TEX[la]}\\,|\\,\\partial{OUT_TEX[lb]}$"


def graph_name(row, all_rows):
    """Gamma^{gauge}_{origin, cut}: origin O (cut next to the operator) or QME (cut between the vertices);
    cut = the letter component on an operator cut, the ordered pair (I1 end, I2 end) on a QME cut;
    a qualifier lists the line I1I2 (operator cuts) when several graphs share the same cut"""
    gauge, m, o1, i1a, i1b, i2a, i2b, o3 = row["key"]
    g = "std" if gauge == "G0" else "split"
    def sig(k):
        gg, mm, a1, b1, b2, c1, c2, a3 = k
        if mm == 2:
            return (gg, mm, b2, c1)
        return (gg, mm, (a1 if mm == 1 else a3).replace("^dd", ""), mm if SAME_LETTERS else 0)
    if m == 2:
        origin, cut = r"\mathrm{QME}", tex_species(i1b) + r"\," + tex_species(i2a)
    else:
        origin = (r"\mathcal{O}'" if m == 1 else r"\mathcal{O}''") if SAME_LETTERS else r"\mathcal{O}"
        cut = tex_species((o1 if m == 1 else o3).replace("^dd", ""))
    same = [x for x in all_rows if sig(tuple(x["key"])) == sig(row["key"])]
    qual = ""
    if len(same) > 1:
        if m in (1, 3):
            qual = ";" + tex_species(i1b) + r"\," + tex_species(i2a)
        else:
            qual = ";" + tex_species(i1a) + r"\," + tex_species(i2b)
    return f"$\\Gamma^{{\\mathrm{{{g}}}}}_{{{origin},{cut}{qual}}}$"


def _cutf(k):
    gauge, m, o1, i1a, i1b, i2a, i2b, o3 = k
    if m == 1:
        return o1.replace("^dd", "")
    if m == 3:
        return o3.replace("^dd", "")
    return (i1b if not i1b.endswith("^dd") else i2a).replace("^dd", "")


def lines_tex(k):
    gauge, m, o1, i1a, i1b, i2a, i2b, o3 = k
    return [f"${tex_species(o1)}\\,{tex_species(i1a)}$", f"${tex_species(i1b)}\\,{tex_species(i2a)}$",
            f"${tex_species(i2b)}\\,{tex_species(o3)}$"]


def out_style(species_set):
    s = sorted(species_set)[0].replace("^dd", "")
    return {"c": "fgho", "lbar": "ffer", "bar_phi": "fbos", "psi_+": "ffer", "bar_F": "ffer", "lambda_-": "fglu",
            "V": "fglu", "F": "fcon", "phi": "fbos"}.get(s, "fgho")


def tikz_graph(row, info, x0, y0, name):
    gauge, m, o1, i1a, i1b, i2a, i2b, o3 = row["key"]
    st = [line_style(gauge, o1, i1a, m == 1), line_style(gauge, i1b, i2a, m == 2), line_style(gauge, i2b, o3, m == 3)]
    out = []
    out.append(f"\\begin{{scope}}[shift={{({x0:.2f},{y0:.2f})}}]")
    out.append(f"\\node[fins] (O) at (0.30,0.62) {{}};")
    out.append(f"\\node[fvtx] (I1) at (1.30,1.12) {{}};")
    out.append(f"\\node[fvtx] (I2) at (1.30,0.12) {{}};")
    def draw(style, a, b):
        if style == "fmixVD":
            return [f"\\draw[fglu] ({a}) -- ($({a})!0.5!({b})$);", f"\\draw[faux] ($({a})!0.5!({b})$) -- ({b});",
                    f"\\fill ($({a})!0.5!({b})$) circle (0.9pt);"]
        return [f"\\draw[{style}] ({a}) -- ({b});"]
    out += draw(st[0], "O", "I1") + draw(st[1], "I1", "I2") + draw(st[2], "I2", "O")
    o1s = sorted(info["out1"]); o2s = sorted(info["out2"])
    lab = lambda s: ",".join(tex_species(x) for x in s)
    out.append(f"\\draw[{out_style(o1s)}] (I1) -- (1.85,1.30) node[right=-1pt, olbl] {{${lab(o1s)}$}};")
    out.append(f"\\draw[{out_style(o2s)}] (I2) -- (1.85,-0.06) node[right=-1pt, olbl] {{${lab(o2s)}$}};")
    xi_op = any(c in ("bar_F^dd", "lambda_-^dd") for c in info["opcomp"])
    if xi_op:
        out.append("\\fxi{O}{180}{0.30cm}")
    if info["xi1"]:
        out.append("\\fxi{I1}{150}{0.26cm}")
    if info["xi2"]:
        out.append("\\fxi{I2}{210}{0.26cm}")
    out.append(f"\\node[glbl] at (0.95,-0.55) {{{name}}};")
    out.append("\\end{scope}")
    return " ".join(out)


SAME_LETTERS = False


def run(X, Y, gauges=("G0", "GS"), suffix=""):
    global SAME_LETTERS
    SAME_LETTERS = (X == Y)
    tag = f"{X}_{Y}_matter_B"
    an = json.loads((HERE / "out" / f"analysis_{tag}.json").read_text())
    r, info = raw_graph_info(HERE / "out" / f"pg_{tag}.json")
    rows = [x for x in an["graphs"]]
    for x in rows:
        x["key"] = tuple(x["key"])
    rows.sort(key=lambda x: (x["key"][0], x["key"][1], str(x["key"])))
    terms = sorted({k for x in rows for k in x["weight"]} | {" ".join(k.split(" ")[1:-1]) for k in []})
    # table
    def coupling_tex(x):
        degs = set()
        for v in x["raw"].values():
            e = sp.sympify(v, locals={"I": sp.I, "g": A.g, "y": A.y, "ybar": A.yb, "log3_2": A.L32,
                                      "bp1": A.bp[0], "bp2": A.bp[1], "cp1": A.cp[0], "cp2": A.cp[1],
                                      "bm1": A.bm[0], "bm2": A.bm[1], "cm1": A.cm[0], "cm2": A.cm[1]})
            for t in sp.Add.make_args(sp.expand(e)):
                degs.add((sp.degree(t, A.g), sp.degree(t, A.y), sp.degree(t, A.yb)))
        names = {(2, 0, 0): "g^2", (1, 0, 1): r"g\Wb", (1, 1, 0): "gW", (0, 1, 1): r"W\Wb"}
        return "$" + ",".join(names[d] for d in sorted(degs)) + "$"
    def outputs_tex(x):
        inf = info[x["key"]]
        return "$" + ",".join(tex_species(a) for a in sorted(inf["out1"])) + r"\,|\," + ",".join(tex_species(b) for b in sorted(inf["out2"])) + "$"
    T = []
    T.append("\\begin{tabular}{@{}l l c c c c@{}}")
    T.append("\\toprule")
    T.append(r"graph & lines $\mathcal{O}I_1\,|\,I_1I_2\,|\,I_2\mathcal{O}$ & order & outputs $I_1\,|\,I_2$ & term & weight \\")
    sums = {}
    for gauge in gauges:
        T.append("\\midrule")
        T.append(f"\\multicolumn{{6}}{{@{{}}l}}{{{'$\\Qstd$ ($t = t\' = 0$)' if gauge == 'G0' else '$\\Qsplit$ ($t = t\' = 1$, $t\'\' = 0$)'}}} \\\\")
        for x in rows:
            if x["key"][0] != gauge:
                continue
            nm = graph_name(x, rows)
            ln = lines_tex(x["key"])
            lines = "$" + r"\,|\,".join(l.strip("$") for l in ln) + "$"
            if x["weight"]:
                (k, w), = x["weight"].items()
                term, wt = term_label(k, X, Y), weight_tex(w)
                s_ = sums.setdefault((gauge, k), [0, 0])
                s_[0] += sp.nsimplify(w["rat"]); s_[1] += sp.nsimplify(w["log"])
            else:
                term, wt = "--", "$0$"
            T.append(f"{nm} & {lines} & {coupling_tex(x)} & {outputs_tex(x)} & {term} & {wt} \\\\")
        for k in terms:
            v = sums.get((gauge, k), [0, 0])
            T.append(f"\\multicolumn{{4}}{{@{{}}r}}{{sum}} & {term_label(k, X, Y)} & {weight_tex({'rat': v[0], 'log': v[1]})} \\\\")
    T.append("\\bottomrule")
    T.append("\\end{tabular}")
    (OUTD / f"table_{X}_{Y}{suffix}.tex").write_text("\n".join(T) + "\n")
    if suffix:
        return None
    # atlas
    F = []
    per_row = 6
    i = 0
    for gauge in ("G0", "GS"):
        gr = [x for x in rows if x["key"][0] == gauge]
        for j, x in enumerate(gr):
            col, rw = j % per_row, j // per_row
            F.append(tikz_graph(x, info[x["key"]], col * 2.70, -(i + rw) * 2.05, graph_name(x, rows)))
        i += (len(gr) + per_row - 1) // per_row
    (OUTD / f"atlas_{X}_{Y}.tex").write_text("\n".join(F) + "\n")
    return {"pair": (X, Y), "terms": terms, "sums": {f"{g} {k}": (str(v[0]), str(v[1])) for (g, k), v in sums.items()},
            "n_std": sum(1 for x in rows if x["key"][0] == "G0"), "n_split": sum(1 for x in rows if x["key"][0] == "GS")}


if __name__ == "__main__":
    pairs = [p.split(",") for p in sys.argv[1:]]
    for X, Y in pairs:
        print(run(X, Y))
        if X == Y == "b":
            run(X, Y, ("G0",), "_std")
            run(X, Y, ("GS",), "_split")
