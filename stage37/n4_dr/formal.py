"""Formal Clifford algebra of dimensional reduction to first order in (D-4).

Index spaces: loop momentum in QDS = 4S (+) hat (dim D-4); gauge index in Q4S (+) W = 4S (+) W (+) hat (+) eps,
dim(eps) = 4 - D.  Realisation: Dirac 32 = S^+ (+) S^-, Gamma^M = [[0, sig^M], [sigb^M, 0]], Gamma_11 = diag(1, -1);
a hat or eps gamma is Gamma_11 (x) e^x with e^x an extra Clifford generator.  The four-dimensional limit (LIM) keeps,
for every spinor chain, the normalised trace of its extra word (Wick pairings with crossing signs); the index loops
closed by these pairings and by the contractions give n_h^{#hat loops} n_eps^{#eps loops}, n_h = D-4 = -n_eps.

Two independent evaluations of the D-derivative are provided:
  method I : the realisation above (Gamma_11 signs, normalised traces, loop counting);
  method II: the D-dimensional Clifford identities (sandwich Gamma^mu X Gamma_mu with X of length <= 1 inside one
             chain; cross-chain (Gamma^mu Gamma^M) x (Gamma_M Gamma_mu) = D 1 x 1 + explicit antisymmetric part).
"""
import itertools
import numpy as np
from cliff10 import SIG, SIGB

np.seterr(all="ignore")

GAM = np.zeros((10, 32, 32), dtype=complex)
for M in range(10):
    GAM[M][:16, 16:] = SIG[M]
    GAM[M][16:, :16] = SIGB[M]
G11 = np.diag([1.0] * 16 + [-1.0] * 16).astype(complex)
BMAT = np.zeros((32, 32), dtype=complex)
BMAT[:16, 16:] = np.eye(16)
BMAT[16:, :16] = np.eye(16)


def up(v):
    """Embed an S^+ spinor (16) into the Dirac 32."""
    out = np.zeros(32, dtype=complex)
    out[:16] = v
    return out


def bar(v32):
    return v32 @ BMAT


def check_realisation():
    ok = True
    for M in range(10):
        for N in range(10):
            ok &= np.allclose(GAM[M] @ GAM[N] + GAM[N] @ GAM[M], 2 * (M == N) * np.eye(32))
        ok &= np.allclose(G11 @ GAM[M] + GAM[M] @ G11, 0)
    rng = np.random.default_rng(3)
    u, v = rng.normal(size=16), rng.normal(size=16)
    for M in range(10):
        ok &= np.isclose(bar(up(u)) @ GAM[M] @ up(v), u @ SIGB[M] @ v)
    return bool(ok)


# ----------------------------------------------------------------------------- method I
def _pairings(n):
    """All perfect matchings of range(n) with their crossing sign."""
    if n == 0:
        yield [], 1
        return
    if n % 2:
        return
    def rec(items):
        if not items:
            yield []
            return
        a = items[0]
        for i in range(1, len(items)):
            for rest in rec(items[1:i] + items[i + 1:]):
                yield [(a, items[i])] + rest
    for m in rec(list(range(n))):
        cross = 0
        for (a, b), (c, d) in itertools.combinations(m, 2):
            if (a < c < b < d) or (c < a < d < b):
                cross += 1
        yield m, (-1) ** cross


def evaluate(chains, left, right, explicit_ranges=None, first_order=True):
    """Evaluate sum over formal indices of a product of spinor chains.

    chains: list of token lists; a token is ('P', matrix32) fixed physical matrix, ('L', name) loop gamma,
            ('G', name) gauge-index gamma.  left[i]: row 32-vector (already barred) or None (open);
            right[i]: column 32-vector or None (open).  Open ends: the chain returns a 32-vector (row or column) /
            matrix.  Returns dict {'D4': value at n_h = 0, 'dD': coefficient of n_h} with values = product of chain
            values as an outer product in chain order (np.multiply.outer).
    Loop names range over 4S (explicit, 0..3) or hat; gauge names over explicit 0..9, hat, eps.
    """
    names_L = sorted({t[1] for ch in chains for t in ch if t[0] == "L"})
    names_G = sorted({t[1] for ch in chains for t in ch if t[0] == "G"})
    names_Gp = sorted({t[1] for ch in chains for t in ch if t[0] == "Gp"})
    names = [("L", n) for n in names_L] + [("G", n) for n in names_G] + [("Gp", n) for n in names_Gp]
    types = {"L": ["E", "H"], "G": ["E", "H", "P"], "Gp": ["P"]}
    erange = {"L": range(4), "G": range(10)}
    res = {"D4": 0, "dD": 0}
    for assign in itertools.product(*[types[k] for k, _ in names]):
        tp = dict(zip(names, assign))
        # explicit index loops
        exp_names = [nm for nm in names if tp[nm] == "E"]
        # extra words per chain: list of (position, label, type)
        val_total = 0
        # weight polynomial from the extra algebra: computed per explicit assignment (it does not depend on it)
        words = []
        for ch in chains:
            w = []
            for pos, tok in enumerate(ch):
                if tok[0] in ("L", "G", "Gp") and tp[(tok[0], tok[1])] != "E":
                    w.append((pos, (tok[0], tok[1]), tp[(tok[0], tok[1])]))
            words.append(w)
        if any(len(w) % 2 for w in words):
            continue
        # sum over pairings in every chain; count loops
        poly = {}  # power of n_h -> coefficient (n_eps = -n_h)
        per_chain = [list(_pairings(len(w))) for w in words]
        for combo in itertools.product(*per_chain):
            ok = True
            sgn = 1
            # graph on extra tokens: nodes (chain, k); edges: pairing edges and contraction edges (same name)
            nodes = [(c, k) for c, w in enumerate(words) for k in range(len(w))]
            parent = {nd: nd for nd in nodes}
            def find(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x
            def union(a, b):
                parent[find(a)] = find(b)
            for c, (m, s) in enumerate(combo):
                sgn *= s
                for a, b in m:
                    if words[c][a][2] != words[c][b][2]:
                        ok = False
                    union((c, a), (c, b))
            if not ok:
                continue
            byname = {}
            for nd in nodes:
                byname.setdefault(words[nd[0]][nd[1]][1], []).append(nd)
            for nm, nds in byname.items():
                assert len(nds) == 2
                union(nds[0], nds[1])
            comps = {}
            for nd in nodes:
                comps.setdefault(find(nd), []).append(words[nd[0]][nd[1]][2])
            nh = 0
            sign_eps = 1
            for tlist in comps.values():
                if len(set(tlist)) > 1:
                    ok = False
                    break
                nh += 1
                if tlist[0] == "P":
                    sign_eps *= -1
            if not ok:
                continue
            poly[nh] = poly.get(nh, 0) + sgn * sign_eps
        if not poly:
            continue
        # explicit part, with Gamma_11 at extra positions
        tot_exp = 0
        for vals in itertools.product(*[erange[k] for k, _ in exp_names]):
            ev = dict(zip(exp_names, vals))
            outs = []
            for ci, ch in enumerate(chains):
                mats = []
                for tok in ch:
                    if tok[0] == "P":
                        mats.append(tok[1])
                    else:
                        key = (tok[0], tok[1])
                        mats.append(GAM[ev[key]] if tp[key] == "E" else G11)
                prod = np.eye(32, dtype=complex)
                for mm in mats:
                    prod = prod @ mm
                if left[ci] is not None:
                    prod = left[ci] @ prod
                if right[ci] is not None:
                    prod = prod @ right[ci]
                outs.append(prod)
            val = outs[0]
            for o in outs[1:]:
                val = np.multiply.outer(val, o)
            tot_exp = tot_exp + val
        for k, c in poly.items():
            if k == 0:
                res["D4"] = res["D4"] + c * tot_exp
            elif k == 1 and first_order:
                res["dD"] = res["dD"] + c * tot_exp
    return res
