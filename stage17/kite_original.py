"""Stage 17: the other two-loop graph (operator at a vertex of degree two; two letters -> one letter) in the
ORIGINAL theory, at numerical momenta, with every field on every line (split gauge) and with the cohomology
components only.  Topology and momenta as in stage16/kite_wick.py; theory and vertices as in fan_original.py.
"""
import sys, os, json, time, itertools
from fan_original import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))


class KiteOriginal(FanOriginal):
    def __init__(self, a0, a1, m, cp, ds, g_antichiral=Fr(1)):
        sub = lambda x, y: add4(x, neg4(y))
        g0, g1 = sub(a0, m), add4(a1, m)
        self.n, self.a = 1, [a0, a1]
        self.p0 = p0 = neg4(add4(a0, a1))
        col = {p0: (3, 1), a0: (1, 11), a1: (11, 3), m: (12, 11), g0: (1, 12), g1: (12, 3)}
        col.update({neg4(q): (j_, i_) for q, (i_, j_) in list(col.items())})
        assert len(col) == 12
        self.md = md = NumModes(col, NP, PARP, NFP)
        self.S, self.ds = md.S, ds
        S = self.S
        self.mom = {"e0": a0, "e1": a1, "f": m, "h0": g0, "h1": g1}
        self.cls = {}
        for lab, q in list(self.mom.items()) + [("x0", p0)]:
            self.cls[md.idx[q]] = self.cls[md.idx[neg4(q)]] = lab
        U = {g: {g: gq(1)} for g in range(S.n)}
        x = neg4(p0)
        base = md.idx[x] * NP
        for name, idxs in BLOCKS:
            rect = at(ds[name]["pip"], x)
            for j in range(len(idxs)):
                colj = rect.get(j, {})
                U[base + idxs[j]] = {base + slot: colj[h] for L, (model, h, slot) in LETTERS_.items() if model == name and h in colj}
        Rext = S.automorphism(U)
        self.Iv = []
        for i, triple in enumerate([[neg4(a0), m, g0], [neg4(a1), neg4(m), g1], [neg4(g0), neg4(g1), x]]):
            md.active = triple + [neg4(q) for q in triple]
            dat = build(md)
            S3g = gauge_fix(S, total_cubic(S, dat, cp, 0, g_antichiral), dat["Psi"])
            want = sorted(md.idx[q] for q in triple)
            V = {mono: cf for mono, cf in S3g.items() if sorted(g // NP for g in mono) == want}
            self.Iv.append(Rext(V) if i == 2 else V)
        md.active = list(md.modes)
        self.edges = list(self.mom)
        self.steps = [["e0"], ["e1", "f"], ["h0", "h1"]]
        self._ops = {}

    def amplitude(self, O, marked, key):
        S = self.S
        F, done = O, set()
        for Iv, labs in zip(self.Iv, self.steps):
            F = S.mul(F, Iv)
            for lab in labs:
                D0, dP = self.ops(key, lab)
                F = D0(F) if lab == marked else dP(F)
                done.add(lab)
            F = {mo: cf for mo, cf in F.items() if not any(self.cls[g // NP] in done for g in mo)}
            if not F:
                return {}
        return {mo: cf for mo, cf in F.items() if cf and all(self.cls[g // NP] == "x0" for g in mo)}


if __name__ == "__main__":
    t0 = time.time()
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    kite = KiteOriginal(MOM[0], MOM[1], MOM[2], cp, ds)
    print(f"setup done, vertex sizes {[len(v) for v in kite.Iv]} [{time.time() - t0:.0f}s]", flush=True)
    rows, zero_split, zero_hol = {}, True, True
    for word in itertools.product(LETTERS_, repeat=2):
        O = kite.operator(word)
        ns = {lab: len(kite.amplitude(O, lab, "Gsplit")) for lab in kite.edges}
        nh = {lab: len(kite.amplitude(O, lab, "GH")) for lab in kite.edges}
        zero_split, zero_hol = zero_split and not any(ns.values()), zero_hol and not any(nh.values())
        rows[" ".join(word)] = {"split gauge: non-zero terms per position": ns, "cohomology only: non-zero terms per position": nh}
        print(" ".join(word), ns, nh, f"[{time.time() - t0:.0f}s]", flush=True)
    log = {"kite in the original theory, split gauge (every field on every line): the numerator vanishes for all 16 words and 5 positions": zero_split,
           "the same with the cohomology components only": zero_hol, "words": rows}
    for k, v in log.items():
        if not isinstance(v, dict):
            print(k, ":", v, flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "kite_original.json"), "w"), indent=1, default=str)
