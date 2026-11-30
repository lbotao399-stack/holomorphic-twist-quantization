#!/usr/bin/env python3
"""Stage 31 / q2general, follow-up 1: the closure Q^2 = 0 of Q = Q_0 + hbar Q_1 + hbar^2 Q_2 order by order,
with general tensors, in the twisted letters (c, b, gamma, beta) of the twist-adapted scheme:

  hbar^0:  Q_0 Q_0 = 0
  hbar^1:  Q_0 Q_1 + Q_1 Q_0 = 0
  hbar^2:  Q_0 Q_2 + Q_2 Q_0 + Q_1 Q_1 = 0

Q_0: graded derivation, Q_0 X = 1/2 sum_{E,U} (S_X)_{EU} E U (+ mass and linear parts of Wbar on beta if switched on),
     d_{+a} commuting with Q_0 (Leibniz on the two output letters).
Q_n (n = 1, 2): 1/2 sum over ordered (n+1)-tuples of distinct letters, Koszul sign of moving them to the front,
     B_n = S M ... M S (chain.py, article convention chain.CONVENTION, M = M_EXACT), outputs E at zeta, E' at zeta' placed in front,
     kernel (d_a (x) d^a)^n, each input derivative split alpha_k / beta_k, moments over R_n (flat; R_1 = {a0 >= b0}).
Common factors (32 pi^2)^{-n} are dropped (the identity is homogeneous: Q_n carries (32 pi^2)^{-n}).
Operators: dict key = tuple of letters (type, (p, q)) -> complex array, one axis per letter (ordered product).
The input word carries a random coefficient tensor h (the identity is linear, so random h tests it).
Writes closure.json
"""
import gc, itertools, json, sys, time
from functools import lru_cache
from math import comb
import numpy as np
import sympy as sp
import theories as TH
import chain as CH
import region as RG

TW = CH.TW
PAR = CH.PAR
ORDER = {"c": 0, "b": 1, "g": 2, "be": 3}
K1 = [((1, 0), (0, 1), 1.0), ((0, 1), (1, 0), -1.0)]
K2 = [((2, 0), (0, 2), 1.0), ((1, 1), (1, 1), -2.0), ((0, 2), (2, 0), 1.0)]
a0, b0 = sp.symbols("a0 b0")
CTRL = {"q2_factor": 1.0, "no_koszul": False, "swap_zeta": False}     # negative controls only


@lru_cache(maxsize=None)
def mom1(p, q):
    f = a0 ** p[0] * (1 - a0) ** p[1] * b0 ** q[0] * (1 - b0) ** q[1]
    return float(sp.integrate(sp.integrate(sp.expand(f), (b0, 0, a0)), (a0, 0, 1)))


@lru_cache(maxsize=None)
def mom2(p, q):
    return float(RG.moment(p, q))


def koszul(pars, order):
    s, arr = 1, list(order)
    for i in range(len(arr)):
        for j in range(len(arr) - 1 - i):
            if arr[j] > arr[j + 1]:
                if pars[arr[j]] and pars[arr[j + 1]]:
                    s = -s
                arr[j], arr[j + 1] = arr[j + 1], arr[j]
    return s


def add(acc, key, arr):
    if key in acc:
        acc[key] = acc[key] + arr
    else:
        acc[key] = arr


def add_sorted(acc, L, A):
    """add a monomial in sorted letter order (Koszul sign); graded symmetrization is applied later by symmetrize()"""
    order = sorted(range(len(L)), key=lambda i: (ORDER[L[i][0]], L[i][1]))
    sign = koszul([PAR[X] for X, _ in L], order)
    add(acc, tuple(L[i] for i in order), sign * np.transpose(A, order))


# ------------------------------------------------------------------------------------------------ Q_0
def q0(poly, S, mass=None, lin=None, sink=None):
    out = {}
    put = (lambda k, a: add_sorted(sink, k, a)) if sink is not None else (lambda k, a: add(out, k, a))
    for L, A in poly.items():
        pre = 0
        for k, (X, (p, q)) in enumerate(L):
            sign = -1 if pre % 2 else 1
            pre += PAR[X]
            for (E, U), T in S[X].items():
                # contract axis k of A with T[x, e, u]; put e, u at k, k+1
                G = np.tensordot(A, T, axes=([k], [0]))           # (..A without k.., e, u)
                G = np.moveaxis(G, [G.ndim - 2, G.ndim - 1], [k, k + 1])
                for j in range(p + 1):
                    for l in range(q + 1):
                        w = 0.5 * sign * comb(p, j) * comb(q, l)
                        key = L[:k] + ((E, (j, l)), (U, (p - j, q - l))) + L[k + 1:]
                        put(key, w * G)
            if X == "be" and mass is not None:
                G = np.moveaxis(np.tensordot(A, -mass, axes=([k], [0])), -1, k)     # beta^I -> -mbar^{IJ} gamma_J
                put(L[:k] + (("g", (p, q)),) + L[k + 1:], sign * G)
            if X == "be" and lin is not None and (p, q) == (0, 0):
                G = np.tensordot(A, -lin, axes=([k], [0]))                         # beta^I -> -lbar^I
                put(L[:k] + L[k + 1:], sign * G)
    return out


# ------------------------------------------------------------------------------------------------ Q_n
def kin(n, pqs):
    """kinematic expansion for chain inputs with derivative counts pqs: dict (dE, dE') -> weight"""
    mom = mom1 if n == 1 else mom2
    K = K1 if n == 1 else K2
    res = {}
    per = []
    for (p, q) in pqs:
        opts = []
        for j in range(p + 1):
            for l in range(q + 1):
                opts.append(((j, l), (p - j, q - l), comb(p, j) * comb(q, l), j + l, p - j + q - l))
        per.append(opts)
    for choice in itertools.product(*per):
        dE = (sum(c[0][0] for c in choice), sum(c[0][1] for c in choice))
        dEp = (sum(c[1][0] for c in choice), sum(c[1][1] for c in choice))
        w = np.prod([c[2] for c in choice]) * mom(tuple(c[3] for c in choice), tuple(c[4] for c in choice))
        for kE, kEp, kc in K:
            key = ((dE[0] + kE[0], dE[1] + kE[1]), (dEp[0] + kEp[0], dEp[1] + kEp[1]))
            res[key] = res.get(key, 0.0) + w * kc
    return res


def qn(poly, n, S, M, cache, sink=None):
    out = {}
    put = (lambda k, a: add_sorted(sink, k, a)) if sink is not None else (lambda k, a: add(out, k, a))
    for L, A in poly.items():
        m = len(L)
        if m < n + 1:
            continue
        pars = [PAR[X] for X, _ in L]
        for tup in itertools.permutations(range(m), n + 1):
            rest = [k for k in range(m) if k not in tup]
            word = tuple(L[k][0] for k in tup)
            if word not in cache:
                # memory guard: the chain cache is dropped beyond ~300 MB (a run with su(3) 8+3+3b reached 4.1 GB without it)
                if sum(a.nbytes for B in cache.values() for a in B.values()) > 1e8:
                    cache.clear()
                cache[word] = CH.chain(word, S, M)
            B = cache[word]
            if not B:
                continue
            eps = koszul(pars, list(tup) + rest)
            if n == 2 and CTRL["no_koszul"]:
                eps = 1
            Ap = np.transpose(A, list(tup) + rest)
            kw = kin(n, [L[k][1] for k in tup])
            if n == 2 and CTRL["swap_zeta"]:
                kw = {(b, a): w for (a, b), w in kw.items()}
            fac = CTRL["q2_factor"] if n == 2 else 1.0
            restL = tuple(L[k] for k in rest)
            for (E, Ep), T in B.items():
                G = np.tensordot(T, Ap, axes=(list(range(n + 1)), list(range(n + 1))))   # (e, e', rest...)
                for (dE, dEp), w in kw.items():
                    if w == 0:
                        continue
                    put(((E, dE), (Ep, dEp)) + restL, (0.5 * eps * w * fac) * G)
    return out


# ------------------------------------------------------------------------------------------------ canonical form
def canon(poly):
    can = {}
    for L, A in poly.items():
        order = sorted(range(len(L)), key=lambda i: (ORDER[L[i][0]], L[i][1]))
        sign = koszul([PAR[X] for X, _ in L], order)
        add(can, tuple(L[i] for i in order), sign * np.transpose(A, order))
    out = {}
    for key, A in can.items():
        groups = {}
        for i, l in enumerate(key):
            groups.setdefault(l, []).append(i)
        for l, idx in groups.items():
            if len(idx) < 2:
                continue
            acc = 0
            perms = list(itertools.permutations(range(len(idx))))
            for perm in perms:
                axes = list(range(A.ndim))
                for a, b in zip(idx, perm):
                    axes[a] = idx[b]
                sg = koszul([PAR[l[0]]] * len(idx), list(perm)) if PAR[l[0]] else 1
                acc = acc + sg * np.transpose(A, axes)
            A = acc / len(perms)
        out[key] = A
    return out


def symmetrize_max(acc):
    """graded symmetrization over identical letters of a sorted accumulator; returns max |entry|"""
    best = 0.0
    for key, A in acc.items():
        groups = {}
        for i, l in enumerate(key):
            groups.setdefault(l, []).append(i)
        for l, idx in groups.items():
            if len(idx) < 2:
                continue
            accu = 0
            perms = list(itertools.permutations(range(len(idx))))
            for perm in perms:
                axes = list(range(A.ndim))
                for a, b in zip(idx, perm):
                    axes[a] = idx[b]
                sg = koszul([PAR[l[0]]] * len(idx), list(perm)) if PAR[l[0]] else 1
                accu = accu + sg * np.transpose(A, axes)
            A = accu / len(perms)
        best = max(best, float(np.abs(A).max()))
    return best


def stream(*thunks):
    """residual of a sum of operator compositions, each evaluated straight into one sorted accumulator, and the
    largest single-term size (each term also accumulated separately, sorted, for the scale)"""
    tot, scale = {}, 0.0
    for th in thunks:
        part = {}
        th(part)
        scale = max(scale, symmetrize_max(part))
        for k, v in part.items():
            add(tot, k, v)
        del part
    return symmetrize_max(tot), scale


def size(poly):
    c = canon(poly)
    return max([float(np.abs(v).max()) for v in c.values()] + [0.0])


def residual(*polys):
    tot = {}
    for P in polys:
        for k, v in P.items():
            add(tot, k, v)
    c = canon(tot)
    return max([float(np.abs(v).max()) for v in c.values()] + [0.0])


# ------------------------------------------------------------------------------------------------ driver
def invariant_mass(t, rng):
    """symmetric mbar^{IJ} with (t_A)^{(I}_K mbar^{J)K} = 0 (invariant in Rbar x Rbar), random combination"""
    nA, d, _ = t.shape
    pairs = list(itertools.combinations_with_replacement(range(d), 2))
    cols = []
    for (i, j) in pairs:
        m = np.zeros((d, d), complex); m[i, j] = m[j, i] = 1
        V = np.einsum("aik,kj->aij", t, m) + np.einsum("ajk,ik->aij", t, m)
        cols.append(V.reshape(-1))
    u, s, vh = np.linalg.svd(np.array(cols).T, full_matrices=False)
    null = vh[int((s > 1e-9 * max(1, s.max())).sum()):].conj()
    if len(null) == 0:
        return None
    m = np.zeros((d, d), complex)
    for v in null:
        c = rng.normal() + 1j * rng.normal()
        for coef, (i, j) in zip(v, pairs):
            m[i, j] += c * coef
            if i != j:
                m[j, i] += c * coef
    return m


def invariant_linear(t, rng):
    nA, d, _ = t.shape
    A = t.transpose(0, 1, 2).reshape(nA * d, d)          # (t_A)^I_K lbar^K = 0
    u, s, vh = np.linalg.svd(A, full_matrices=True)
    null = vh[int((s > 1e-9).sum()):].conj()
    if len(null) == 0:
        return None
    return sum((rng.normal() + 1j * rng.normal()) * v for v in null)


def random_word(rng, th, types, maxd):
    dims = CH.dims(th)
    L = tuple((X, tuple(int(x) for x in rng.integers(0, maxd + 1, 2))) for X in types)
    h = rng.normal(size=[dims[X] for X in types]) + 1j * rng.normal(size=[dims[X] for X in types])
    return {L: h}


def check_theory(nm, words, maxd_list, seed, with_mass=False, g=0.8):
    rng = np.random.default_rng(seed)
    th = TH.make_theory(nm, seed=seed)
    S = CH.build_S(th, g)
    M = CH.M_EXACT
    mass = invariant_mass(th["t"], rng) if with_mass else None
    lin = invariant_linear(th["t"], rng) if with_mass else None
    cache = {}
    res = {"hbar0": 0.0, "hbar1": 0.0, "hbar2": 0.0, "hbar2_scale": 0.0, "hbar1_scale": 0.0, "words": 0,
           "mass": mass is not None, "linear": lin is not None}
    for types in words:
        for maxd in maxd_list:
            O = random_word(rng, th, types, maxd)
            Q0O = q0(O, S, mass, lin)
            # Q_0^2 = 0 (classical check) builds 5-letter arrays; skipped when a letter space exceeds 8 (memory rule)
            r0 = stream(lambda acc: q0(Q0O, S, mass, lin, sink=acc))[0] if max(CH.dims(th).values()) <= 8 else float("nan")
            Q1O = qn(O, 1, S, M, cache)
            r1, sc1 = stream(lambda acc: q0(Q1O, S, mass, lin, sink=acc), lambda acc: qn(Q0O, 1, S, M, cache, sink=acc))
            Q2O = qn(O, 2, S, M, cache)
            r2, sc2 = stream(lambda acc: q0(Q2O, S, mass, lin, sink=acc), lambda acc: qn(Q0O, 2, S, M, cache, sink=acc),
                             lambda acc: qn(Q1O, 1, S, M, cache, sink=acc))
            res["hbar0"] = max(res["hbar0"], r0) if r0 == r0 else "skipped (memory)"
            # relative residual; when every term vanishes (scale < 1e-10) the absolute residual is reported
            res["hbar1"] = max(res["hbar1"], r1 / sc1 if sc1 > 1e-10 else r1)
            res["hbar2"] = max(res["hbar2"], r2 / sc2 if sc2 > 1e-10 else r2)
            res["hbar2_scale"] = max(res["hbar2_scale"], sc2)
            res["hbar1_scale"] = max(res["hbar1_scale"], sc1)
            res["words"] += 1
            del O, Q0O, Q1O, Q2O
            gc.collect()
    return res


def main(which):
    out = {}
    try:
        out = json.load(open("closure" + CH.SUFFIX + ".json"))
    except Exception:
        pass
    t0 = time.time()
    if which == "triples":
        # (a) every ordered triple of letter types, derivative order 0 and random derivative patterns (<= 1, <= 2 per letter)
        words = list(itertools.product(TW, repeat=3))
        for nm in ("su2_2+2+3", "su3_3+3b", "su2+u1_2(+1)+2(-1)+1(0)"):
            r = check_theory(nm, words, (0, 1, 2), seed=7)
            out.setdefault("(a) all 64 ordered triples, derivatives <= 0/1/2 per letter", {})[nm] = r
            print(nm, r, f"{time.time() - t0:.0f}s", flush=True)
    if which == "triples_big":
        words = list(itertools.product(TW, repeat=3))
        rng = np.random.default_rng(3)
        sel = [words[i] for i in rng.choice(len(words), 16, replace=False)]
        for nm in ("su3_8+3+3b",):
            r = check_theory(nm, sel, (0, 1), seed=8)
            out.setdefault("(a') 16 random triples, su(3) 8+3+3b, derivatives <= 0/1", {})[nm] = r
            print(nm, r, f"{time.time() - t0:.0f}s", flush=True)
    if which == "quads":
        # (b) a sample of four-letter words (disjoint pairs for Q_1 Q_1, spectators for Q_0 Q_2, Q_2 Q_0)
        rng = np.random.default_rng(11)
        allw = list(itertools.product(TW, repeat=4))
        sel = [allw[i] for i in rng.choice(len(allw), 60, replace=False)] + [("b", "b", "be", "be"), ("b", "g", "be", "b")]
        for nm in ("su2_2+2+3", "su3_3+3b", "su2+u1_2(+1)+2(-1)+1(0)"):
            r = check_theory(nm, sel, (0, 1), seed=12)
            out.setdefault("(b) 62 four-letter words, derivatives <= 0/1 per letter", {})[nm] = r
            print(nm, r, f"{time.time() - t0:.0f}s", flush=True)
    if which == "mass":
        # massive theories: mass and linear terms of Wbar in Q_0 (Q_1, Q_2 unchanged)
        words = list(itertools.product(TW, repeat=3))
        for nm in ("su3_3+3b", "su2+u1_2(+1)+2(-1)+1(0)", "u1_q(1,-1,0)"):
            r = check_theory(nm, words, (0, 1), seed=9, with_mass=True)
            out.setdefault("(c) with mass and linear terms of Wbar in Q_0, all 64 triples, derivatives <= 0/1", {})[nm] = r
            print(nm, r, f"{time.time() - t0:.0f}s", flush=True)
    if which == "controls":
        # negative controls (deliberately wrong variants of Q_2) on the su(2) 2+2+3 theory, all 64 triples, derivatives <= 1
        words = list(itertools.product(TW, repeat=3))
        ctl = {}
        for name, mod in (("Q_2 without the 1/2 (factor 2)", {"q2_factor": 2.0}),
                          ("Q_2 with all Koszul signs +1", {"no_koszul": True}),
                          ("Q_2 with E at zeta' and E' at zeta", {"swap_zeta": True})):
            CTRL.update({"q2_factor": 1.0, "no_koszul": False, "swap_zeta": False})
            CTRL.update(mod)
            ctl[name] = check_theory("su2_2+2+3", words, (0, 1), seed=21)
            print(name, ctl[name], flush=True)
        CTRL.update({"q2_factor": 1.0, "no_koszul": False, "swap_zeta": False})
        out["(negative controls) wrong variants of Q_2, su(2) 2+2+3, 64 triples"] = ctl
    if which == "anomalous":
        # control: anomalous matter (single su(3) triplet; u(1) charges (1,1,-1))
        words = list(itertools.product(TW, repeat=2)) + list(itertools.product(TW, repeat=3))
        for nm in ("su3_3", "u1_q(1,1,-1)"):
            r = check_theory_anom(nm, words, (0, 1), seed=5)
            out.setdefault("(control) anomalous matter", {})[nm] = r
            print(nm, r, f"{time.time() - t0:.0f}s", flush=True)
    out["convention"] = CH.CONVENTION
    json.dump(out, open("closure" + CH.SUFFIX + ".json", "w"), indent=1, default=str)


def check_theory_anom(nm, words, maxd_list, seed, g=0.8):
    rng = np.random.default_rng(seed)
    if nm == "su3_3":
        T = TH.su_basis(3)
        C = TH.structure_constants(T)
        th = dict(C=C, t=TH.rep_from_matrices(T), W=np.zeros((3, 3, 3), complex))
    else:
        th = dict(C=np.zeros((1, 1, 1)), t=TH.u1_charges([1, 1, -1], 1, 0), W=np.zeros((3, 3, 3), complex))
        basis = TH.invariant_cubics(th["t"])
        if basis:
            th["W"] = sum((rng.normal() + 1j * rng.normal()) * B for B in basis)
    th["anomaly"] = float(np.abs(TH.cubic_anomaly(th["t"])).max())
    S = CH.build_S(th, g)
    M = CH.M_EXACT
    cache = {}
    res = {"anomaly": th["anomaly"], "hbar1": 0.0, "hbar2": 0.0}
    for types in words:
        for maxd in maxd_list:
            O = random_word(rng, th, types, maxd)
            Q0O = q0(O, S)
            Q1O = qn(O, 1, S, M, cache)
            a1, b1 = q0(Q1O, S), qn(Q0O, 1, S, M, cache)
            sc1 = max(size(a1), size(b1))
            res["hbar1"] = max(res["hbar1"], residual(a1, b1) / sc1 if sc1 > 1e-10 else residual(a1, b1))
            if len(types) == 3:
                Q2O = qn(O, 2, S, M, cache)
                A2, B2, C2 = q0(Q2O, S), qn(Q0O, 2, S, M, cache), qn(Q1O, 1, S, M, cache)
                sc2 = max(size(A2), size(B2), size(C2))
                res["hbar2"] = max(res["hbar2"], residual(A2, B2, C2) / sc2 if sc2 > 1e-10 else residual(A2, B2, C2))
    return res


if __name__ == "__main__":
    for w in sys.argv[1:]:
        main(w)
