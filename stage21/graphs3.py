"""Stage 21: one-loop graphs of Q_1 in the N=4 matter content, original theory against holomorphic theory.

Engine stage21/phys.py (three adjoint chiral multiplets, W = y tr Phi_1[Phi_2,Phi_3], Wbar = ybar tr Phibar_1[...]),
symbolic momenta, external legs on the letters c, b, g_f (= phib_f), be_f (= psi_1f, half the letter psi_f),
f = 1, 2, 3.  For each ordered pair (X, Y) of letters and each derivative pattern on Y, the sum of the triangles
with one marked line, external legs restricted to letters, is computed
  hol    : holomorphic theory (vertices projected to cohomology, gauge dbar^*), Wbar on
  W on   : original theory, split gauge, W and Wbar on
  W off  : original theory, split gauge, Wbar on only
  W on, charged deleted : as "W on", every vertex term with phi_f, psi2_f, phi_f^+ or psi2_f^+ deleted
and the four are compared.  Usage: python3 graphs3.py [pattern ...]   (patterns: none, d1, d2, d1d1)
"""
from common3 import *
import json, time, itertools
sys.path.insert(2, os.path.join(HERE21, "..", "stage12"))
import entries                                            # noqa: E402  (stage12; uses the cached three-flavour phys)
from entries import Setup, Table, to_poly, cross_propagator, cross_bracket, self_propagator, SPECT, Poly  # noqa: E402

LETTERS3 = {"c": ("vector", 7, 9, 1), "b": ("vector", 6, NFP + 5, 0)}
for f in range(1, NFLAV + 1):
    LETTERS3[f"g{f}"] = (f"chiral{f}", 4, 12 + 8 * (f - 1) + 4, 0)
    LETTERS3[f"be{f}"] = (f"chiral{f}", 7, 12 + 8 * (f - 1) + 1, 1)
SLOT3 = {slot: L for L, (_, _, slot, _) in LETTERS3.items()}
MIDX = dict(BLOCKS)
Y, YB = Fr(1), Fr(1)


class Setup3(Setup):
    def __init__(self):
        self.cp, ok = solve_couplings()
        assert ok
        self.holomorphic = True
        self.md = md = SymModes(True)
        self.S = S = md.S
        self.ds = split3()
        self.gc = (Y, YB)
        self.I1 = to_poly(md.vertex(["-k1", "k2", "p1"], self.cp, Y, YB))
        self.I2 = to_poly(md.vertex(["-k2", "k3", "p2"], self.cp, Y, YB))
        self.Se = {e: entries.edge_space(md, e) for e in (1, 2, 3)}
        self.DG = {}
        for key in ("G0", "GH", "Gsplit"):
            for e in (1, 2, 3):
                T, _ = md.lifted(self.ds, key, ["k%d" % e, "-k%d" % e])
                self.DG[(key, e)] = S.derivation(T, 1)
        one = Poly.const(1)
        U = {g: {g: one} for g in range(S.n)}
        T, zero = md.lifted(self.ds, "Pi", [s + "k%d" % e for e in (1, 2, 3) for s in ("", "-")])
        U.update(T)
        for g in zero:
            U[g] = {}
        self.R = S.automorphism(U)
        Ux = {g: {g: one} for g in range(S.n)}
        for m in ("p1", "p2"):
            base = md.idx[m] * NP
            rect = md.rectangular(self.ds, "pip", m)
            for name, idxs in BLOCKS:
                for j in range(len(idxs)):
                    col = rect[name].get(j, {})
                    Ux[base + idxs[j]] = {base + slot: col[h] for L, (mdl, h, slot, _) in LETTERS3.items()
                                          if mdl == name and h in col}
        self.Rext = S.automorphism(Ux)
        self.table = Table(True)
        self._v, self._iota, self._dh, self._pi, self._x = {}, {}, {}, {}, {}

    def letter(self, L, m):
        mdl, h, slot, par = LETTERS3[L]
        if m not in self._iota:
            self._iota[m] = self.md.rectangular(self.ds, "iotap", m)
        col = self._iota[m][mdl].get(h, {})
        base, idxs = self.md.idx[m] * NP, MIDX[mdl]
        return {(base + idxs[i],): cf for i, cf in col.items()}

    def word(self, mono, slots=True):
        out = []
        for g in mono:
            m, A = self.md.mode_of(g), g % NP
            nm = SLOT3.get(A, ALLNAMES[A]) if m != "p0" else "R"
            out.append(nm + {"p1": "(x1)", "p2": "(x2)", "p0": "(x0)"}[m])
        return " ".join(out)


def split_total(su, O, I1, I2):
    S, Se = su.S, su.Se
    DG = {e: su.DG[("Gsplit", e)] for e in (1, 2, 3)}
    T1P = cross_propagator(S, Se[1], DG[1], O, I1)
    T1K = cross_bracket(S, Se[1], O, I1)
    W = {}
    if T1P:
        UPP = cross_propagator(S, Se[3], DG[3], T1P, I2)
        UPK = cross_bracket(S, Se[3], T1P, I2)
        W[2] = Se[2].laplacian(1)(UPP) if UPP else {}
        W[3] = self_propagator(S, Se[2], DG[2], UPK) if UPK else {}
    if T1K:
        UKP = cross_propagator(S, Se[3], DG[3], T1K, I2)
        W[1] = self_propagator(S, Se[2], DG[2], UKP) if UKP else {}
    tot = {}
    for c_, pol in W.items():
        for mono, N in pol.items():
            N = N if isinstance(N, Poly) else Poly.const(N)
            a_, b_ = su.table.integrate(N, c_)
            r0, l0 = tot.get(mono, (Poly(), Poly()))
            tot[mono] = (r0 + a_, l0 + b_)
    return {m_: v for m_, v in tot.items() if v[0] or v[1]}


def same(a, b):
    return set(a) == set(b) and all(not (a[m_][0] - b[m_][0]) and not (a[m_][1] - b[m_][1]) for m_ in a)


if __name__ == "__main__":
    t0, log = time.time(), {}
    PATS = {"none": (), "d1": (0,), "d2": (1,), "d1d1": (0, 0)}
    pats = sys.argv[1:] or ["none", "d1"]
    su = Setup3()
    md = su.md
    strip = lambda D: {m_: c for m_, c in D.items() if not any(g % NP in CHARGE for g in m_)}
    V = {}
    for tag, (ga, gb) in {"W on": (Y, YB), "W off": (0, YB)}.items():
        I1 = su.Rext(to_poly(md.vertex(["-k1", "k2", "p1"], su.cp, ga, gb)))
        I2 = su.Rext(to_poly(md.vertex(["-k2", "k3", "p2"], su.cp, ga, gb)))
        V[tag] = ({m_: c for m_, c in I1.items() if c}, {m_: c for m_, c in I2.items() if c})
    V["W on, charged deleted"] = (strip(V["W on"][0]), strip(V["W on"][1]))
    log["vertex sizes after restricting the external leg to letters"] = {k_: [len(a), len(b)] for k_, (a, b) in V.items()}
    print(log, f"[{time.time() - t0:.0f}s]", flush=True)
    LET = list(LETTERS3)
    for pat in pats:
        dY = PATS[pat]
        res = {}
        for X, Yl in itertools.product(LET, LET):
            O = su.operator(X, Yl, (), dY)
            hol, _, _ = su.local(X, Yl, "hol", True, (), dY)
            row = {"output": {su.word(m_): repr(v[0]) for m_, v in hol.items()}}
            for tag, (I1, I2) in V.items():
                row[tag + " = hol"] = same(split_total(su, O, I1, I2), hol)
            res[f"{X},{Yl}"] = row
            if not all(row[t + " = hol"] for t in V) or hol:
                print(pat, X, Yl, {t: row[t + " = hol"] for t in V}, list(row["output"])[:3], f"[{time.time() - t0:.0f}s]", flush=True)
        summary = {t: all(r[t + " = hol"] for r in res.values()) for t in V}
        nonzero = sorted(k_ for k_, r in res.items() if r["output"])
        log[f"pattern {pat}"] = {"all equal to hol": summary, "pairs with non-zero Q_1": nonzero, "pairs": res}
        print("pattern", pat, summary, len(nonzero), "non-zero pairs", f"[{time.time() - t0:.0f}s]", flush=True)
        json.dump(log, open(os.path.join(OUTDIR, os.environ.get("OUTNAME", "graphs3.json")), "w"), indent=1, default=str)
