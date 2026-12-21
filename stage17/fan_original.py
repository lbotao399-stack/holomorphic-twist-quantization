"""Stage 17: the n-loop fan graph of the ORIGINAL theory, by exact Wick contraction at numerical momenta.

Theory and vertices: stage 12 (N=1 SYM + adjoint chiral multiplet + antichiral cubic superpotential, twisted;
12 + 8 fields and their antifields = 40 coordinates per momentum mode; the full gauge-fixed cubic interaction,
468 terms per colour-ordered vertex).  Graph and conventions: stage16/fan_wick.py
        O = R(p0) X_0(a_0) ... X_n(a_n),  X_j = sigma(letter) the closed representatives,
        vertices v_0..v_n, spokes e_j, chain edges r_j, external legs p1 at v_0, p2 at v_n (restricted by rho),
one edge carries the heat kernel (the BV Laplacian on that edge), the others the propagator  -(1/2)[d_G, D0]_+ .

Two gauge-fixing operators G on the propagators:
   "Gsplit" : G_split = iota dbar^* p + q^2 h'   -- every field of the original theory runs on every line;
   "GH"     : iota dbar^* p                      -- only the cohomology components: the holomorphic theory.
Checked for each input word and each position c of the heat kernel, at general (off-cone) momenta:
   W_c[G_split] = W_c[GH]    exactly,
i.e. inside the fan the lines of the acyclic fields (the contact terms q^2 h') contribute nothing, and the
graph of the original theory has the numerator of the holomorphic fan.
Usage: python3 fan_original.py <n> [word ...]
"""
import sys, os, json, time, itertools
HERE17 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE17, "..", "stage12"))
from phys import *
from setup3 import wv
import sympy as sp
OUTDIR = os.path.dirname(os.path.abspath(__file__))
_AT = {}


def at(Mx, mom):
    """a symbolic matrix of stage 1 at a rational momentum: column-wise {col: {row: Gaussian rational}}"""
    key = (id(Mx), mom)
    if key not in _AT:
        Mn = Mx.subs(wv(mom), simultaneous=True)
        cols = {}
        for j in range(Mn.shape[1]):
            col = {}
            for i in range(Mn.shape[0]):
                e = sp.expand(Mn[i, j])
                if e != 0:
                    re, im = e.as_real_imag()
                    col[i] = GQ(Fr(int(re.p), int(re.q)), Fr(int(im.p), int(im.q)))
            cols[j] = col
        _AT[key] = cols
    return _AT[key]

LETTERS_ = {"c": ("vector", 7, 9), "b": ("vector", 6, NFP + 5), "g": ("chiral", 4, 16), "be": ("chiral", 7, 13)}
MODEL_IDX = dict(BLOCKS)
SPECT = 11
neg4 = lambda m: tuple(-x for x in m)
add4 = lambda a, b: tuple(x + y for x, y in zip(a, b))
MOM = [(Fr(3, 7), Fr(-2, 5), Fr(1, 3), Fr(5, 11)), (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7)),
       (Fr(-3, 4), Fr(2, 9), Fr(1, 6), Fr(-4, 7)), (Fr(5, 8), Fr(-1, 7), Fr(-2, 9), Fr(3, 10))]


class NumModes(Modes):
    def __init__(self, colour, n, par, nf):
        super().__init__(colour, n, par, nf)
        self.active = list(self.modes)

    def field(self, A):
        return CF([(gq(1), (self.gen(A, m),), self.colour[m], m) for m in self.active], self.fpar[A])


class FanOriginal:
    def __init__(self, n, a, p1, cp, ds, g_antichiral=Fr(1)):
        self.n, self.a, self.p1 = n, a, p1
        c, acc = [], neg4(p1)
        for j in range(n):
            acc = add4(acc, a[j]); c.append(acc)
        self.c = c
        self.p2 = p2 = add4(c[-1], a[n])
        self.p0 = p0 = neg4(add4(p1, p2))
        loop = lambda j: 1 if j == 0 else (3 if j == n + 1 else 10 + j)
        col = {p0: (3, 1), p1: (1, 2), p2: (2, 3)}
        for j in range(n + 1):
            col[a[j]] = (loop(j), loop(j + 1))
        for j in range(1, n + 1):
            col[c[j - 1]] = (2, loop(j))
        assert len(col) == 2 * n + 4
        col.update({neg4(m): (j_, i_) for m, (i_, j_) in list(col.items())})
        self.md = md = NumModes(col, NP, PARP, NFP)
        self.S, self.ds = md.S, ds
        S = self.S
        self.cls = {}
        for j in range(n + 1):
            self.cls[md.idx[a[j]]] = self.cls[md.idx[neg4(a[j])]] = f"e{j}"
        for j in range(1, n + 1):
            self.cls[md.idx[c[j - 1]]] = self.cls[md.idx[neg4(c[j - 1])]] = f"r{j}"
        for e, m in ((0, p0), (1, p1), (2, p2)):
            self.cls[md.idx[m]] = self.cls[md.idx[neg4(m)]] = f"x{e}"
        # rho on the two external legs
        U = {g: {g: gq(1)} for g in range(S.n)}
        for m in (p1, p2):
            base = md.idx[m] * NP
            for name, idxs in BLOCKS:
                rect = at(ds[name]["pip"], m)
                for j in range(len(idxs)):
                    colj = rect.get(j, {})
                    U[base + idxs[j]] = {base + slot: colj[h] for L, (model, h, slot) in LETTERS_.items() if model == name and h in colj}
        self.Rext = S.automorphism(U)
        # vertices
        self.Iv = []
        for j in range(n + 1):
            triple = [neg4(a[j]), (p1 if j == 0 else neg4(c[j - 1])), (c[j] if j < n else p2)]
            md.active = triple + [neg4(m) for m in triple]
            dat = build(md)
            S3g = gauge_fix(S, total_cubic(S, dat, cp, 0, g_antichiral), dat["Psi"])
            want = sorted(md.idx[m] for m in triple)
            V = {mono: cf for mono, cf in S3g.items() if sorted(g // NP for g in mono) == want}
            self.Iv.append(self.Rext(V) if j in (0, n) else V)
        md.active = list(md.modes)
        self.edges = [("e", j) for j in range(n + 1)] + [("r", j) for j in range(1, n + 1)]
        self.mom = {("e", j): a[j] for j in range(n + 1)}
        self.mom.update({("r", j): c[j - 1] for j in range(1, n + 1)})
        self._ops = {}

    def lifted(self, key, modes):
        T = {}
        for m in modes:
            base = self.md.idx[m] * NP
            for name, idxs in BLOCKS:
                for j, colj in at(self.ds[name][key], m).items():
                    if colj:
                        T[base + idxs[j]] = {base + idxs[i]: cf for i, cf in colj.items()}
        return T

    def ops(self, key, lab):
        if (key, lab) not in self._ops:
            S, md, m = self.S, self.md, self.mom[lab]
            modes = {md.idx[m], md.idx[neg4(m)]}
            Se = Space(S.par, [(f, a_) for f, a_ in S.pairs if f // NP in modes])
            D0 = Se.laplacian(1)
            DG = S.derivation(self.lifted(key, [m, neg4(m)]), 1)
            self._ops[(key, lab)] = (D0, lambda p: S.scale(Fr(-1, 2), S.add(DG(D0(p)), D0(DG(p)))))
        return self._ops[(key, lab)]

    def letter(self, L, m):
        model, h, slot = LETTERS_[L]
        colh = at(self.ds[model]["iotap"], m).get(h, {})
        base, idxs = self.md.idx[m] * NP, MODEL_IDX[model]
        return {(base + idxs[i],): cf for i, cf in colh.items()}

    def operator(self, word):
        S = self.S
        O = {(self.md.gen(SPECT, self.p0),): gq(1)}
        for j, L in enumerate(word):
            O = S.mul(O, self.letter(L, self.a[j]))
        return O

    def amplitude(self, O, marked, key):
        from wick_join import fan_sum
        return fan_sum(self, O, marked, lambda lab: self.ops(key, lab), NP)

    def amplitude_expanded(self, O, marked, key):
        S, n = self.S, self.n
        F, done = O, set()
        for j in range(n + 1):
            F = S.mul(F, self.Iv[j])
            for lab in [("e", j)] + ([("r", j)] if j >= 1 else []):
                D0, dP = self.ops(key, lab)
                F = D0(F) if lab == marked else dP(F)
                done.add(f"{lab[0]}{lab[1]}")
            F = {m: cf for m, cf in F.items() if not any(self.cls[g // NP] in done for g in m)}
            if not F:
                return {}
        return {m: cf for m, cf in F.items() if cf and all(self.cls[g // NP][0] == "x" for g in m)}

    def word_of(self, mono):
        slotname = {slot: L for L, (_, _, slot) in LETTERS_.items()}
        return " ".join(("R" if self.cls[g // NP] == "x0" else slotname.get(g % NP, ALLNAMES[g % NP])) + "(" + self.cls[g // NP] + ")" for g in mono)


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    words = [tuple(w.split(",")) for w in sys.argv[2:]] or list(itertools.product(LETTERS_, repeat=n + 1))
    t0 = time.time()
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    fan = FanOriginal(n, MOM[:n + 1], MOM[n + 1], cp, ds)
    print(f"setup done, vertex sizes {[len(v) for v in fan.Iv]} [{time.time() - t0:.0f}s]", flush=True)
    rows, all_same, nonzero = {}, True, 0
    for word in words:
        O = fan.operator(word)
        same, outs = True, {}
        for marked in fan.edges:
            Ws = fan.amplitude(O, marked, "Gsplit")
            Wh = fan.amplitude(O, marked, "GH")
            eq = set(Ws) == set(Wh) and all(Ws[m] == Wh[m] for m in Ws)
            same = same and eq
            outs[f"{marked[0]}{marked[1]}"] = sorted(fan.word_of(m) for m in Wh)
        all_same = all_same and same
        nz = any(outs.values())
        nonzero += 1 if nz else 0
        rows[" ".join(word)] = {"W_c[G_split] = W_c[GH] for all positions": same, "outputs": outs["e0"]}
        print(" ".join(word), "| split = holomorphic for all", 2 * n + 1, "positions:", same, "| outputs:", outs["e0"], f"[{time.time() - t0:.0f}s]", flush=True)
    log = {f"n = {n}: number of input words": len(words), f"n = {n}: words with a non-zero numerator": nonzero,
           f"n = {n}: original theory in the split gauge, W_c[G_split] = W_c[GH] for every word and every position of the heat kernel": all_same,
           "words": rows}
    for k, v in log.items():
        if not isinstance(v, dict):
            print(k, ":", v, flush=True)
    json.dump(log, open(os.path.join(OUTDIR, f"fan_original_n{n}.json"), "w"), indent=1, default=str)
