#!/usr/bin/env python3
"""Stage 24: the n-loop fan of the manuscript action with every propagator split into its pieces H, X, A0, Ah
(feynman_paths.py), one formal weight per piece and per edge, at numerical momenta with holomorphic free legs.

W_c = (projected numerator, heat kernel on e_c) is multilinear in the line rules, so it is a polynomial in the
weights; each monomial is one assignment of pieces to the unmarked edges (H where no weight appears).
Two passes (the ring has 13 free slots):
   pass "X":  line = H + x_e X + a_e A0              (covers t in [0,1], where A_h has weight 0)
   pass "A":  line = H + a_e A0 + s_e Ah              (covers t in [1,2] and t' in [0,1], where X has weight 0)
Path values:  t in [0,1]: x = 1-t, a = 1;  t in [1,2]: a = 2-t, s = t-1;  t' in [0,1]: a = 0, s = 1-t'.
The operator may contain the quadratic part of the letter f: option fquad=j puts (ig/2)[V+1, V+2] for letter j,
one V+ on the spoke k_j and the other V+ an external leg p3 (all other legs projected to letters).
Usage: python3 stage24/fan_paths.py n word [fquad=j]     (word = letters joined by ',')
Writes stage24/out/fanpaths_n<n>_<word>[_fquad<j>].json
"""
from pathlib import Path
import itertools, json, sys, time
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
import feynman_paths as FP
import covd_check as CV
QP, MC, Exact, ring = FP.QP, FP.MC, FP.Exact, FP.ring
NP = MC.NP
SLOTS = list(range(12)) + [15]
OUT = ROOT / "stage24" / "out"


def holo(b1, b2):
    return CV.holo(sp.Rational(b1), sp.Rational(b2))


P1, P2 = holo("2/3", "-5/7"), holo("3/4", "1/5")
K0 = [sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(-1, 5), sp.Rational(2, 7)]
K1 = [sp.Rational(2, 3), sp.Rational(-1, 4), sp.Rational(3, 5), sp.Rational(1, 7)]
P3 = [sp.Rational(1, 3), sp.Rational(-2, 7), sp.Rational(3, 5), sp.Rational(1, 4)]


def setup_weights(n):
    """ring symbols for the weights of pass X and pass A, per edge label"""
    edges = [f"k{j}" for j in range(n + 1)] + [f"r{j}" for j in range(1, n + 1)]
    sym = {}
    it = iter(SLOTS)
    for e in edges:
        sym[("x", e)] = ring.BASE[next(it)]
        sym[("a", e)] = ring.BASE[next(it)]
    it = iter(SLOTS)
    for e in edges:
        sym[("aA", e)] = ring.BASE[next(it)]
        sym[("s", e)] = ring.BASE[next(it)]
    return edges, sym


def main():
    n = int(sys.argv[1])
    word = tuple(sys.argv[2].split(","))
    fq = None
    for a in sys.argv[3:]:
        if a.startswith("fquad="):
            fq = int(a.split("=")[1])
    t0 = time.time()
    Pp, _ = FP.pieces()
    FP.install_keys(Pp)
    edges, sym = setup_weights(n)
    assert len(edges) * 2 <= len(SLOTS)
    for kind, p in Pp.items():
        for e in edges:
            QP.DATA[kind][f"passX_{e}"] = (p["H"] + sym[("x", e)] * p["X"] + sym[("a", e)] * p["A0"]).applyfunc(sp.expand)
            QP.DATA[kind][f"passA_{e}"] = (p["H"] + sym[("aA", e)] * p["A0"] + sym[("s", e)] * p["Ah"]).applyfunc(sp.expand)
    # momenta: spokes k_j, chain r_j = -p1 + k_0 + ... + k_{j-1}, p2 = r_n + k_n
    if n == 1:
        ks = [K0]
    else:
        ks = [K0, K1][:n]
    last = [sp.expand(P1[m] + P2[m] - sum(k[m] for k in ks)) for m in range(4)]
    ks = ks + [last]
    mom = {f"k{j}": ks[j] for j in range(n + 1)}
    acc = [-x for x in P1]
    for j in range(1, n + 1):
        acc = [sp.expand(a + b) for a, b in zip(acc, ks[j - 1])]
        mom[f"r{j}"] = acc
    mom["p1"], mom["p2"] = P1, P2
    if fq is not None:
        mom["p3"] = P3
        # the spectator V+ carries p3; balance it on the first spoke of letter fq: operator total momentum need not vanish
    bface = [3 + j for j in range(n)]
    col = {"p1": (0, 1), "p2": (1, 2)}
    for j in range(n + 1):
        col[f"k{j}"] = (0 if j == 0 else bface[j - 1], 2 if j == n else bface[j])
    for j in range(1, n + 1):
        col[f"r{j}"] = (1, bface[j - 1])
    if fq is not None:
        # planar only for the last letter: f_quad = V+(spoke k_n) V+(p3), the external V+ to the right of E'
        assert fq == n, "f_quad check implemented for the last letter"
        left, right = col[f"k{n}"]
        col[f"k{n}"] = (left, 9)
        col["p3"] = (9, 2)
        col["p2"] = (1, 9)
    md = CV.LoopModes({}, mom, col)
    S = md.S
    md.edges = edges
    E = {e: md.edge(e) for e in edges}
    DG = {(ps, e): S.derivation(md.lifted(QP.DATA, f"pass{ps}_{e}", [e, "-" + e])[0], 1) for ps in ("X", "A") for e in edges}
    proj = QP.projector(md)
    keep = set(QP.LETTER_REP.values())
    # vertices (as FanModes.triples), external legs projected to letters
    V = []
    for j in range(n + 1):
        triple = [f"-k{j}", "p1" if j == 0 else f"-r{j}", f"r{j + 1}" if j < n else "p2"]
        Vt = md.vertex(triple)
        if j in (0, n):
            Vt = S.clean(proj(Vt))
            ext = {md.idx["p1"], md.idx["p2"]}
            Vt = {mono: c for mono, c in Vt.items() if all(gg % NP in keep for gg in mono if gg // NP in ext)}
        V.append(Vt)
    # operator
    O = {(): Exact.const(1)}
    sV = lambda a, mode: {(md.idx[mode] * NP + mu,): Exact.const(CV.SPLUS[a][mu]) for mu in range(4) if CV.SPLUS[a][mu] != 0}
    for j, L in enumerate(word):
        if fq == j:
            Lp = S.add(S.mul(sV(0, f"k{j}"), sV(1, "p3")), S.scale(-1, S.mul(sV(1, f"k{j}"), sV(0, "p3"))))
            Lp = S.scale(Exact.const(sp.I / 2) * MC.GAUGE, Lp)
        else:
            Lp = md.letter(L, f"k{j}", "")
        O = S.mul(O, Lp)
    odd = S.parity(O) == 1
    if odd:
        O = S.mul({(md.eta,): Exact.const(1)}, O)

    def amplitude_expanded(marked, ps):
        F = O
        for j in range(n + 1):
            F = S.mul(F, V[j])
            for lab in [f"k{j}"] + ([f"r{j}"] if j >= 1 else []):
                if lab == marked:
                    F = S.scale(-1, E[lab].laplacian(1)(F))
                else:
                    F = MC.physical_propagator(md, E[lab], DG[(ps, lab)], F)
                if not F:
                    return {}
        return S.clean(F)

    from edge_product import evaluator
    contracted = evaluator(md, V, E, lambda ps, e: DG[ps, e])

    def amplitude(marked, ps):
        result = contracted(O,marked,ps)
        if "--expanded-check" in sys.argv:
            assert not S.sub(result,amplitude_expanded(marked,ps))
        return result

    tsym, tp = sp.Symbol("t"), sp.Symbol("tp")
    res = {"n": n, "word": " ".join(word), "fquad letter": fq, "odd_source_eta": odd, "marked": {}}
    for marked in edges:
        N = FP_numerator(md, n, marked)
        rec = {}
        for ps in ("X", "A"):
            F = amplitude(marked, ps)
            out = {}
            for mono, cf in F.items():
                names = {md.modes[gg // NP]: MC.NAMES[gg % NP] for gg in mono if gg != md.eta}
                if fq is not None:
                    key = (names.get("p1"), names.get("p2"), names.get("p3"))
                else:
                    key = (QA_letter(names["p1"]), QA_letter(names["p2"]))
                val = cf.sym()
                if fq is None:
                    val = val * FP.QA.OUT_NORM[key[0]] * FP.QA.OUT_NORM[key[1]]
                out[key] = sp.expand(out.get(key, 0) + val)
            out = {k: v for k, v in out.items() if v != 0}
            # weights -> readable names
            ren = {}
            for (kind, e), s_ in sym.items():
                if (ps == "X" and kind in ("x", "a")) or (ps == "A" and kind in ("aA", "s")):
                    ren[s_] = sp.Symbol({"x": "X", "a": "A0", "aA": "A0", "s": "Ah"}[kind] + "_" + e)
            rows = {}
            for k, v in out.items():
                vv = sp.expand(v.subs(ren, simultaneous=True) / N)
                rows[" ".join(map(str, k))] = vv
            # path values
            if ps == "X":
                sub_t = {sp.Symbol("X_" + e): 1 - tsym for e in edges}
                sub_t.update({sp.Symbol("A0_" + e): 1 for e in edges})
                path = {k: sp.expand(v.subs(sub_t)) for k, v in rows.items()}
                rec["pass X (t in [0,1])"] = {"assignments": {k: str(v) for k, v in rows.items()},
                                              "W/N along t in [0,1]": {k: str(v) for k, v in path.items()}}
            else:
                sub2 = {sp.Symbol("A0_" + e): 2 - tsym for e in edges}
                sub2.update({sp.Symbol("Ah_" + e): tsym - 1 for e in edges})
                subp = {sp.Symbol("A0_" + e): 0 for e in edges}
                subp.update({sp.Symbol("Ah_" + e): 1 - tp for e in edges})
                rec["pass A (t in [1,2], t' in [0,1])"] = {
                    "assignments": {k: str(v) for k, v in rows.items()},
                    "W/N along t in [1,2]": {k: str(sp.expand(v.subs(sub2))) for k, v in rows.items()},
                    "W/N along t'": {k: str(sp.expand(v.subs(subp))) for k, v in rows.items()}}
        res["marked"][marked] = rec
        print(word, marked, {ps: list(rec[k]["assignments"].items())[:3] for ps, k in (("X", "pass X (t in [0,1])"), ("A", "pass A (t in [1,2], t' in [0,1])"))}, f"[{time.time() - t0:.0f}s]", flush=True)
    res["seconds"] = round(time.time() - t0)
    tag = "_".join(word) + (f"_fquad{fq}" if fq is not None else "")
    json.dump(res, open(OUT / f"fanpaths_n{n}_{tag}.json", "w"), indent=1)


def QA_letter(name):
    return FP.QA.FIELD_LETTER[name]


def FP_numerator(md, n, marked):
    """N_c of the holomorphic fan in the + components (q2_fan.numerator), with the momenta of md"""
    m = md.momS
    plus = lambda v: [sp.expand(sum(MC.SIG[mu][0, a] * v[mu] for mu in range(4))) for a in range(2)]
    eps = lambda u, v: sp.expand(plus(u)[0] * plus(v)[1] - plus(u)[1] * plus(v)[0])
    k = lambda j: m[f"k{j}"]
    r = lambda j: [-x for x in m["p1"]] if j == 0 else m[f"r{j}"]
    kind, mm = marked[0], int(marked[1:])
    skip = {mm} if kind == "k" else {mm - 1, mm}
    val = sp.Integer(1)
    for j in range(n + 1):
        if j not in skip:
            val *= eps(k(j), r(j))
    if kind == "r":
        val *= eps(k(mm - 1), k(mm))
    return sp.expand(val)


if __name__ == "__main__":
    main()
