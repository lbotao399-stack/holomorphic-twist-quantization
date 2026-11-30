#!/usr/bin/env python3
"""Stage 31 / q2general, Step 4: Q_2 on an arbitrary operator (numeric engine for concrete theories) and the worked
examples.

Operator: a sum of monomials  h[a_1..a_m] X_1^{a_1}(p_1,q_1) ... X_m^{a_m}(p_m,q_m)  in physical letters
X in {c, f, phib, psi} (c^A, fhat_A, phibar_I, psihat^I), each carrying d_{+1}^p d_{+2}^q (dotted 1 = +, 2 = -;
symmetrized strings, so only the counts matter; d -> nabla by the covariantization rule).

Rule (README section 4):
  Q_2 (X_1 ... X_m) = 1/2 sum_{(r_0, r_1, r_2) distinct, ordered} eps_K(r) s_2[X_{r_0} X_{r_1} X_{r_2}] (X_rest in order)
  eps_K(r): Koszul sign of moving X_{r_0} X_{r_1} X_{r_2} (in this order) to the front;
  s_2[X_0 X_1 X_2] = (32 pi^2)^{-2} sum_{E,E'} B_2(X_0,X_1,X_2)_{EE'} int_{R_2} d^2alpha d^2beta
                     (d_a d_b E)(zeta) (d^a d^b E')(zeta'),
  an input derivative d_{+a} on slot k acts as alpha_k d_{+a} on E plus beta_k d_{+a} on E'.
Everything is returned in units of (32 pi^2)^{-2}.
"""
import itertools, json
from functools import lru_cache
from math import comb
import numpy as np
import sympy as sp
import theories as TH
import chain as CH
import region as RG

PAR = CH.PAR_PH
ORDER = {"c": 0, "f": 1, "phib": 2, "psi": 3}
# (d_a d_b) x (d^a d^b) with eps^{+-} = 1, d^+ = d_-, d^- = -d_+ :  d+^2 x d-^2 - 2 d+d- x d+d- + d-^2 x d+^2
KERNEL = [((2, 0), (0, 2), 1.0), ((1, 1), (1, 1), -2.0), ((0, 2), (2, 0), 1.0)]


@lru_cache(maxsize=None)
def moment(p, q):
    return float(RG.moment(p, q))


def koszul(pars, order):
    """sign of reordering a product of letters with parities pars into the order given (a permutation list)"""
    s = 1
    seq = list(order)
    # bubble-sort count of odd-odd transpositions
    arr = seq[:]
    for i in range(len(arr)):
        for j in range(len(arr) - 1 - i):
            if arr[j] > arr[j + 1]:
                if pars[arr[j]] and pars[arr[j + 1]]:
                    s = -s
                arr[j], arr[j + 1] = arr[j + 1], arr[j]
    return s


def splits(pq):
    """distribute (p, q) derivatives of one input slot: yields (toE (p,q), toE' (p,q), weight, n_alpha, n_beta)"""
    p, q = pq
    for j in range(p + 1):
        for l in range(q + 1):
            yield (j, l), (p - j, q - l), comb(p, j) * comb(q, l), j + l, p - j + q - l


def q2_monomial(h, letters, B2cache, S):
    """h: array over the letter indices; letters: list of (X, (p, q)).  Returns dict
    key = ((E, pqE), (E', pqE'), tuple(rest letters)) -> array (d, e, rest indices...)"""
    m = len(letters)
    pars = [PAR[X] for X, _ in letters]
    out = {}
    for trip in itertools.permutations(range(m), 3):
        rest = [k for k in range(m) if k not in trip]
        eps = koszul(pars, list(trip) + rest)
        word = tuple(letters[k][0] for k in trip)
        if word not in B2cache:
            B2cache[word] = CH.chain_physical(word, S, CH.M_EXACT)
        B = B2cache[word]
        if not B:
            continue
        # move h axes: trip first, then rest
        hp = np.transpose(h, list(trip) + rest)
        # kinematics
        kin = {}
        for sp0 in splits(letters[trip[0]][1]):
            for sp1 in splits(letters[trip[1]][1]):
                for sp2 in splits(letters[trip[2]][1]):
                    sps = (sp0, sp1, sp2)
                    pE = (sum(s[0][0] for s in sps), sum(s[0][1] for s in sps))
                    pEp = (sum(s[1][0] for s in sps), sum(s[1][1] for s in sps))
                    w = np.prod([s[2] for s in sps]) * moment(tuple(s[3] for s in sps), tuple(s[4] for s in sps))
                    for kE, kEp, kc in KERNEL:
                        key = ((pE[0] + kE[0], pE[1] + kE[1]), (pEp[0] + kEp[0], pEp[1] + kEp[1]))
                        kin[key] = kin.get(key, 0.0) + w * kc
        restl = tuple(letters[k] for k in rest)
        for (E, Ep), T in B.items():
            G = np.einsum("abcde,abc...->de...", T, hp)
            for (dE, dEp), w in kin.items():
                if w == 0:
                    continue
                key = ((E, dE), (Ep, dEp), restl)
                out[key] = out.get(key, 0) + 0.5 * eps * w * G
    return out


def canonical_two_letter(out):
    """for outputs without spectators: order the two letters canonically (type, counts); same type and counts ->
    graded symmetrization.  Returns dict ((X,pq),(Y,pq')) -> array (x, y)"""
    can = {}
    for ((X, a), (Y, b), rest), T in out.items():
        assert rest == ()
        if (ORDER[X], a) > (ORDER[Y], b):
            key, A = ((Y, b), (X, a)), (-1) ** (PAR[X] * PAR[Y]) * np.swapaxes(T, 0, 1)
        else:
            key, A = ((X, a), (Y, b)), T
        can[key] = can.get(key, 0) + A
    for key in list(can):
        (X, a), (Y, b) = key
        if X == Y and a == b:
            can[key] = 0.5 * (can[key] + (-1) ** PAR[X] * np.swapaxes(can[key], 0, 1))
    return can


def component(can, X, a, Y, b):
    """coefficient tensor [x, y] of (d^a X^x)(d^b Y^y) in the canonical dict (zero array if absent)"""
    if ((X, a), (Y, b)) in can:
        return np.asarray(can[((X, a), (Y, b))])
    if ((Y, b), (X, a)) in can:
        return (-1) ** (PAR[X] * PAR[Y]) * np.swapaxes(np.asarray(can[((Y, b), (X, a))]), 0, 1)
    return None


def invariant_coefficient(can, X, Y, k, shape=None):
    """coefficient tensor T of D^(k)[X, Y] = (d_{a1..ak} X)(d^{a1..ak} Y), read from (d+^k X)(d-^k Y); the other
    components must be (-1)^{k-j} binom(k, j) T on (d+^j d-^{k-j} X)(d+^{k-j} d-^j Y): returns (T, max deviation)."""
    comps = {j: component(can, X, (j, k - j), Y, (k - j, j)) for j in range(k + 1)}
    shp = next((c.shape for c in comps.values() if c is not None), shape)
    if shp is None:
        return np.zeros((0, 0)), 0.0
    comps = {j: (np.zeros(shp, complex) if c is None else c) for j, c in comps.items()}
    T = comps[k]
    dev = max(float(np.abs(comps[j] - (-1) ** (k - j) * comb(k, j) * T).max()) for j in range(k + 1))
    return T, dev


def canonical_monomials(out):
    """general canonical form: each output monomial (E, E', rest...) is sorted by (type, derivative counts) with the
    Koszul sign; tensor axes permuted accordingly; groups of identical (type, counts) graded-symmetrized.
    Returns dict tuple((X, pq), ...) -> array"""
    can = {}
    for ((E, dE), (Ep, dEp), rest), T in out.items():
        lets = [(E, dE), (Ep, dEp)] + list(rest)
        order = sorted(range(len(lets)), key=lambda i: (ORDER[lets[i][0]], lets[i][1]))
        sign = koszul([PAR[X] for X, _ in lets], order)
        key = tuple(lets[i] for i in order)
        A = sign * np.transpose(T, order)
        can[key] = can.get(key, 0) + A
    for key, A in list(can.items()):
        # graded symmetrization over identical letters
        groups = {}
        for i, l in enumerate(key):
            groups.setdefault(l, []).append(i)
        for l, idx in groups.items():
            if len(idx) < 2:
                continue
            acc = 0
            for perm in itertools.permutations(idx):
                axes = list(range(A.ndim))
                for a, b in zip(idx, perm):
                    axes[a] = b
                sgn = koszul([PAR[l[0]]] * len(idx), [idx.index(p) for p in perm]) if PAR[l[0]] else 1
                acc = acc + sgn * np.transpose(A, axes)
            A = acc / len(list(itertools.permutations(idx)))
        can[key] = A
    return can


def apply_Q2(terms, th, g=1.0):
    """terms: list of (h, letters).  Returns the summed output dict."""
    S = CH.build_S(th, g)
    cache, tot = {}, {}
    for h, letters in terms:
        for k, v in q2_monomial(h, letters, cache, S).items():
            tot[k] = tot.get(k, 0) + v
    return tot


def reversal_check(th, g=0.9, maxd=2, seed=0):
    """s_2[X0 X1 X2] for the reversed chain must equal eps_rev s_2 with zeta <-> zeta': compare the full 1/2-sum
    with the sum over one orientation per chain (r_0 < r_2, no 1/2), on random 3-letter monomials with derivatives."""
    rng = np.random.default_rng(seed)
    S = CH.build_S(th, g)
    dims = {"c": th["C"].shape[0], "f": th["C"].shape[0], "phib": th["t"].shape[1], "psi": th["t"].shape[1]}
    worst = 0.0
    for word in itertools.product(CH.PH, repeat=3):
        pqs = [tuple(rng.integers(0, maxd + 1, 2)) for _ in range(3)]
        letters = [(X, (int(a), int(b))) for X, (a, b) in zip(word, pqs)]
        h = rng.normal(size=[dims[X] for X in word]) + 1j * rng.normal(size=[dims[X] for X in word])
        full = q2_monomial(h, letters, {}, S)
        # one orientation: keep triples with trip[0] < trip[2], weight 1 instead of 1/2
        half = {}
        m = 3
        pars = [PAR[X] for X, _ in letters]
        cache = {}
        for trip in itertools.permutations(range(m), 3):
            if trip[0] > trip[2]:
                continue
            sub = q2_monomial_single(h, letters, trip, cache, S)
            for k, v in sub.items():
                half[k] = half.get(k, 0) + 2 * v
        A, B = canonical_two_letter(full), canonical_two_letter(half)
        for k in set(A) | set(B):
            worst = max(worst, float(np.abs(np.asarray(A.get(k, 0)) - np.asarray(B.get(k, 0))).max()))
    return worst


def q2_monomial_single(h, letters, trip, cache, S):
    """the contribution of one ordered triple (with the 1/2)"""
    sub_letters = letters
    out = {}
    full = None
    m = len(letters)
    pars = [PAR[X] for X, _ in letters]
    rest = [k for k in range(m) if k not in trip]
    eps = koszul(pars, list(trip) + rest)
    word = tuple(letters[k][0] for k in trip)
    if word not in cache:
        cache[word] = CH.chain_physical(word, S, CH.M_EXACT)
    B = cache[word]
    hp = np.transpose(h, list(trip) + rest)
    kin = {}
    for sp0 in splits(letters[trip[0]][1]):
        for sp1 in splits(letters[trip[1]][1]):
            for sp2 in splits(letters[trip[2]][1]):
                sps = (sp0, sp1, sp2)
                pE = (sum(s[0][0] for s in sps), sum(s[0][1] for s in sps))
                pEp = (sum(s[1][0] for s in sps), sum(s[1][1] for s in sps))
                w = np.prod([s[2] for s in sps]) * moment(tuple(s[3] for s in sps), tuple(s[4] for s in sps))
                for kE, kEp, kc in KERNEL:
                    key = ((pE[0] + kE[0], pE[1] + kE[1]), (pEp[0] + kEp[0], pEp[1] + kEp[1]))
                    kin[key] = kin.get(key, 0.0) + w * kc
    restl = tuple(letters[k] for k in rest)
    for (E, Ep), T in B.items():
        G = np.einsum("abcde,abc...->de...", T, hp)
        for (dE, dEp), w in kin.items():
            key = ((E, dE), (Ep, dEp), restl)
            out[key] = out.get(key, 0) + 0.5 * eps * w * G
    return out


# --------------------------------------------------------------------------------------------- examples
def dsymbol(T):
    """d^{ABC} = tr(T_A {T_B, T_C}) for the defining matrices (symmetric invariant of su(N))"""
    return np.einsum("aij,bjk,cki->abc", T, T, T) + np.einsum("aij,cjk,bki->abc", T, T, T)


def eps_pair():
    """(d_{+a} X)(d_+^a Y) = (d+ X)(d- Y) - (d- X)(d+ Y): list of (sign, pqX, pqY)"""
    return [(1, (1, 0), (0, 1)), (-1, (0, 1), (1, 0))]


def casimirs(th):
    """kappa = delta: T(R_s), C_2(R_s) per irreducible block (blocks found from the Casimir eigenvalues), C_2(g)"""
    t, C = th["t"], th["C"]
    cas = np.einsum("aij,ajk->ik", t, t)
    tad = TH.rep_adjoint(C)
    C2g = float(np.trace(np.einsum("aij,ajk->ik", tad, tad)).real) / C.shape[0]
    TR = float(np.trace(np.einsum("aij,bji->ab", t, t)).real) / C.shape[0]
    sumTC = float(np.trace(np.einsum("aij,bjk,kl->ab", t, t, cas)).real) / C.shape[0]   # sum_s T(R_s) C_2(R_s)
    return dict(C2g=C2g, TR=TR, sumTC2=sumTC, Casimir_R_diag=np.diag(cas).real.round(10).tolist())


def main(parts=("reversal", "examples")):
    import os, sys
    rep = json.load(open("q2_operator_examples" + CH.SUFFIX + ".json")) if os.path.exists("q2_operator_examples" + CH.SUFFIX + ".json") else {}
    # --- reversal symmetry of the rule (sign structure), with derivatives up to 2 per letter
    for nm in (("su2_2+2+3", "su3_8+3+3b", "su2+u1_2(+1)+2(-1)+1(0)") if "reversal" in parts else ()):
        th = TH.make_theory(nm, seed=3)
        w = reversal_check(th)
        rep.setdefault("reversal symmetry: one orientation x 2 = full 1/2-sum (max dev, 64 words, random h, derivatives <= 2)", {})[nm] = w
        print("reversal", nm, w, flush=True)
    s2 = np.sqrt(2)
    if "examples" not in parts:
        json.dump(rep, open("q2_operator_examples" + CH.SUFFIX + ".json", "w"), indent=1, default=str)
        return
    # --- Example 1: pure-gauge word h^{ABC} fhat_A fhat_B fhat_C, derivative order 0, h = d (su(3))
    #     prediction: gauge outputs cancel; Q_2 = -8 sqrt2 g^3 (h t t t)^L_M D^(2)[phibar_L, psihat^M]
    ex1 = {}
    T3 = TH.su_basis(3)
    d = dsymbol(T3).real
    for nm in ("su3_adj", "su3_8+3+3b", "su3_3+3b", "su3_3x3+3bx3"):
        th = TH.make_theory(nm, seed=3)
        can = canonical_two_letter(apply_Q2([(d, [("f", (0, 0))] * 3)], th, g=1.0))
        Tcf, dev1 = invariant_coefficient(can, "c", "f", 2)
        Tpp, dev2 = invariant_coefficient(can, "phib", "psi", 2)
        httt = np.einsum("abc,aij,bjk,ckl->il", d, th["t"], th["t"], th["t"])
        pred = -8 * s2 * httt
        others = sorted({f"{a[0]} {b[0]}" for (a, b), v in can.items() if np.abs(v).max() > 1e-12} - {"phib psi", "c f"})
        ex1[nm] = dict(max_gauge_output=float(np.abs(Tcf).max()) if np.size(Tcf) else 0.0,
                       max_matter_output=float(np.abs(Tpp).max()) if np.size(Tpp) else 0.0,
                       matter_minus_prediction=float(np.abs(Tpp - pred).max()) if np.size(Tpp) else float(np.abs(pred).max()),
                       cubic_casimir_d_ttt_diag=np.diag(httt).real.round(10).tolist(),
                       other_outputs=others, su2_covariance_dev=max(dev1, dev2))
        print("ex1", nm, ex1[nm], flush=True)
    rep["Example 1: Q_2[d^{ABC} fhat_A fhat_B fhat_C], order 0 (units (32pi^2)^-2, g = 1)"] = ex1
    # --- Example 2: fhat_A phibar_I (t_A)^I_J psihat^J at order 0, and fhat_A (nabla_a phibar_I)(t_A)^I_J (nabla^a psihat^J)
    #     prediction: order 0 -> 0 (semisimple); with derivatives K_DE = sqrt2/27 g^3 [sum_s T_s C2_s - T(R) C2(g)] delta_DE
    ex2 = {}
    for nm in ("su2_fund", "su2_adj", "su2_2+2+3", "su3_3+3b", "su3_8+3+3b", "su3_3x3+3bx3", "u1_q(1,-1,0)", "su2+u1_2(+1)+2(-1)+1(0)"):
        th = TH.make_theory(nm, seed=3)
        h = th["t"].copy()                            # h[A, I, J] = (t_A)^I_J
        out0 = canonical_two_letter(apply_Q2([(h, [("f", (0, 0)), ("phib", (0, 0)), ("psi", (0, 0))])], th))
        terms = [(sg * h, [("f", (0, 0)), ("phib", a), ("psi", b)]) for sg, a, b in eps_pair()]
        out1 = canonical_two_letter(apply_Q2(terms, th))
        T0, dv0 = invariant_coefficient(out0, "c", "c", 2)
        T1, dv1 = invariant_coefficient(out1, "c", "c", 3)
        K1 = T1 / 2                                   # same-type outputs: component = 2 K
        cz = casimirs(th)
        pred = s2 / 27 * (cz["sumTC2"] - cz["TR"] * cz["C2g"])
        simple = nm.startswith("su") and "+u1" not in nm or nm.startswith("u1")
        ex2[nm] = dict(order0_max=float(np.abs(T0).max()) if np.size(T0) else 0.0,
                       order0_other_outputs=sorted({f"{a[0]} {b[0]}" for (a, b), v in out0.items() if np.abs(v).max() > 1e-12}),
                       K_over_delta=complex(np.trace(K1) / K1.shape[0]).real,
                       K_minus_multiple_of_delta=float(np.abs(K1 - np.trace(K1) / K1.shape[0] * np.eye(K1.shape[0])).max()),
                       prediction=pred if simple else "two simple factors: K block-diagonal",
                       deviation=abs(complex(np.trace(K1) / K1.shape[0]).real - pred) if simple else None,
                       casimirs=cz,
                       other_outputs=sorted({f"{a[0]} {b[0]}" for (a, b), v in out1.items() if np.abs(v).max() > 1e-12} - {"c c"}),
                       su2_covariance_dev=max(dv0, dv1))
        print("ex2", nm, {k: v for k, v in ex2[nm].items() if k != "casimirs"}, flush=True)
    rep["Example 2: Q_2[fhat_A phibar_I (t_A)^I_J psihat^J] (order 0) and Q_2[fhat_A (nabla_a phibar_I)(t_A)^I_J (nabla^a psihat^J)]"] = ex2
    # --- Example 3: pure-gauge words with derivatives (kappa = delta)
    #   3a: C_{ABC} fhat_A (nabla_a fhat_B)(nabla^a fhat_C)        -> 0 by int_{R_2}(mu_01 - mu_02 + mu_12) = 0
    #   3b: C_{ABC} fhat_A (nabla_a fhat_B) lambdabar^a_C, lambdabar_a = (1/2) d_a c   -> K delta_DE D^(3)[c, c]
    ex3 = {}
    for nm in ("su2_fund", "su2_adj", "su3_adj", "su3_8+3+3b", "su3_3+3b"):
        th = TH.make_theory(nm, seed=3)
        C = th["C"]
        ta = [(sg * C, [("f", (0, 0)), ("f", a), ("f", b)]) for sg, a, b in eps_pair()]
        cana = canonical_two_letter(apply_Q2(ta, th))
        tb = [(0.5 * sg * C, [("f", (0, 0)), ("f", a), ("c", b)]) for sg, a, b in eps_pair()]
        canb = canonical_two_letter(apply_Q2(tb, th))
        Tb, dvb = invariant_coefficient(canb, "c", "c", 3)
        Kb = Tb / 2
        cz = casimirs(th)
        ex3[nm] = dict(a_max_output=max([float(np.abs(v).max()) for v in cana.values()] + [0.0]),
                       b_K_over_delta=complex(np.trace(Kb) / Kb.shape[0]).real,
                       b_K_minus_multiple_of_delta=float(np.abs(Kb - np.trace(Kb) / Kb.shape[0] * np.eye(Kb.shape[0])).max()),
                       b_K_over_C2g_squared=complex(np.trace(Kb) / Kb.shape[0]).real / cz["C2g"] ** 2,
                       b_other_outputs=sorted({f"{a[0]} {b[0]}" for (a, b), v in canb.items() if np.abs(v).max() > 1e-12} - {"c c"}),
                       su2_covariance_dev=dvb, C2g=cz["C2g"])
        print("ex3", nm, ex3[nm], flush=True)
    rep["Example 3: (a) Q_2[C_{ABC} fhat_A (nabla_a fhat_B)(nabla^a fhat_C)], (b) Q_2[C_{ABC} fhat_A (nabla_a fhat_B) lambdabar^a_C]"] = ex3

    # --- Example 4: four-letter pure-gauge word (kappa^{AB} fhat_A fhat_B)^2, order 0 (one spectator)
    #     prediction (preC111; the c-fhat term flips in C111): g^3 [ -(40/3) C2(g) C^E_{XD} D^(2)[c^D, fhat_E] fhat_X
    #                       - 32 sqrt2 ((C2(R) - C2(g)/6) t_X)^L_M D^(2)[phibar_L, psihat^M] fhat_X ]
    ex4 = {}
    for nm in ("su2_fund", "su2_2+2+3", "su3_adj", "su3_8+3+3b", "su2+u1_2(+1)+2(-1)+1(0)"):
        th = TH.make_theory(nm, seed=3)
        C, t = th["C"], th["t"]
        dg = C.shape[0]
        h = np.einsum("ab,cd->abcd", np.eye(dg), np.eye(dg))
        can = canonical_monomials(apply_Q2([(h, [("f", (0, 0))] * 4)], th))
        key_cf = (("c", (2, 0)), ("f", (0, 0)), ("f", (0, 2)))
        key_pp = (("f", (0, 0)), ("phib", (2, 0)), ("psi", (0, 2)))
        Kcf = can.get(key_cf, np.zeros((dg, dg, dg)))          # axes (D, X, E) after sorting
        Kpp = can.get(key_pp, None)
        cz = casimirs(th)
        tad = TH.rep_adjoint(C)
        cas_g = np.einsum("aij,ajk->ik", tad, tad)                 # C2(g) on each simple block (diag)
        # prediction for (c^D at (2,0), fhat_X at (0,0), fhat_E at (0,2)):  -(40/3) (C2(g) ad_X)^E_D
        ad = np.einsum("exd->xed", C)                                # ad[X][E, D] = C^E_{XD}
        pred_cf = -(40.0 / 3.0) * np.einsum("ee,xed->dxe", np.diag(np.diag(cas_g)) * 0 + cas_g, ad) if False else \
            -(40.0 / 3.0) * np.einsum("ef,xfd->dxe", cas_g, ad)
        # C111 convention: the (c, fhat) output has one c letter, so its prediction flips sign
        pred_cf = (-1.0 if CH.CONVENTION == "C111" else 1.0) * pred_cf
        # symmetrize the prediction over the two fhat letters as canonical_monomials does (different counts: no sym)
        casR = np.einsum("aij,ajk->ik", t, t)
        pred_pp = -32 * np.sqrt(2) * np.einsum("lk,xkm->xlm", casR, t) + 32 * np.sqrt(2) / 6 * np.einsum("xlk,km->xlm", t, np.eye(t.shape[1])) * 0
        # (C2(R) - C2(g)/6) t_X: C2(g) is a scalar per simple factor; use the factor of X
        c2g_of_X = np.real(np.diag(cas_g))
        pred_pp = -32 * np.sqrt(2) * (np.einsum("lk,xkm->xlm", casR, t) - (c2g_of_X[:, None, None] / 6) * t)
        others = sorted(" ".join(f"{X}{pq}" for X, pq in k) for k, v in can.items()
                        if np.abs(v).max() > 1e-12 and k not in (key_cf, key_pp)
                        and not ({x for x, _ in k} in ({"c", "f"}, {"f", "phib", "psi"}) and sorted(pq for _, pq in k) == [(0, 0), (0, 2), (2, 0)]))
        ex4[nm] = dict(cf_dev=float(np.abs(Kcf - pred_cf).max()), cf_max=float(np.abs(Kcf).max()),
                       pp_dev=(float(np.abs(Kpp - pred_pp).max()) if Kpp is not None else float(np.abs(pred_pp).max())),
                       pp_max=(float(np.abs(Kpp).max()) if Kpp is not None else 0.0), C2g=cz["C2g"],
                       other_monomials_not_of_the_two_types=others)
        print("ex4", nm, ex4[nm], flush=True)
    rep["Example 4: Q_2[(kappa^{AB} fhat_A fhat_B)^2], order 0, one spectator"] = ex4
    json.dump(rep, open("q2_operator_examples" + CH.SUFFIX + ".json", "w"), indent=1, default=str)


if __name__ == "__main__":
    import sys
    main(tuple(sys.argv[1:]) or ("reversal", "examples"))
