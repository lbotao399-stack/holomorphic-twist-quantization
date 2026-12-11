#!/usr/bin/env python3
"""Stage 38 / deriv_g3: fits of the order-g^2 (lambdabar, V) and order-g^3 (lambdabar, V, V) outputs of
s_1((d^I frak f_A)(d^J frak f_B)) on the bases of basis38.py.

Usage:  python3 ana38.py <pat> <b>      pat in {0, A, B}, b in {0, 1} (free dotted index of the derivative)
  pat 0: m = n = 0 (validation against stage36: g^2 from stage36 out/ff_offshell.json, g^3 from out/g3_-_-.json)
  pat A: d_{+b} on f_A   (out/g2_<b>_-.json, out/g3_<b>_-.json)
  pat B: d_{+b} on f_B   (out/g2_-_<b>.json, out/g3_-_<b>.json)

Steps (all numbers engine units 1/(16 pi^2), g = 1; colour on su(3), 600 sampled index tuples, seed 36):
 1. J_L check: norm of every lambda_a, V_-, p_- term (must be 0).
 2. g^2: one-site part vs (a); two-site part on {(b) lift (free coefficient), E-terms e1..e4 x {c4,c5}}.
 3. g^3: one-site part minus (a) (exact prediction, residual included).
 4. g^3 two-site: R = two-site - (b) at g^3 - (E-terms with the g^2 coefficients) at g^3; ON-SHELL projection
    lambdabar_a -> u p_{+a} on the lambdabar leg removes exactly the terms X(V,V) * E_lin (arbitrary X); the E_nl and
    connection parts of the g^2 E-terms are kept (they are fixed by the g^2 data).  Then R_on is fitted on
       (d') Wch analogues without curl  +  (e) lbar_b f f  (independent columns, priority d' then e),
    and, for comparison, on (d_all) (literal reading, contains the chain-coloured part of (e)).
 5. The (e) part is compared with the covariant-exact directions -2 T f[lbar_b, f] (T in COL2).
-> out/fit_<pat><b>.json"""
import json, sys, time, warnings
import numpy as np
import sympy as sp
import lib38 as T
import basis38 as BS

warnings.filterwarnings("ignore")
L, O = T.L, T.O
FREE2 = ["A", "B", "C", "D"]
FREE3 = ["A", "B", "C", "D", "E"]
u0 = sp.Symbol("u0")
NS = 600


def is_one_site(ck):
    Fs, ds = ck
    for p in ds:
        if "A" in p or "B" in p:
            return True
    for a in ("A", "B"):
        for f in [f for f in Fs if a in f]:
            dums = set(f) - {a}
            for g2 in Fs:
                if g2 is not f and dums <= set(g2):
                    return True
    return False


def load_total(fam):
    tot, one, two = {}, {}, {}
    for lab, ent in fam.items():
        cd = L.to_cdict(ent)
        tot = L.add_cdict(tot, cd)
        for ck, e in cd.items():
            if is_one_site(ck):
                one = L.add_cdict(one, {ck: e})
            else:
                two = L.add_cdict(two, {ck: e})
    return tot, one, two


def onshell(cd):
    sub = {L.LEGS[0]["L"][2]: u0 * L.LEGS[0]["p"][0], L.LEGS[0]["L"][3]: u0 * L.LEGS[0]["p"][1]}
    out = {}
    for k, e in cd.items():
        e2 = sp.expand(sp.sympify(e).subs(sub, simultaneous=True))
        if e2 != 0:
            out[k] = e2
    return out


def norm(cd, free, syms):
    if not cd:
        return 0.0
    return L.fit(cd, [], free, syms, nsample=NS)[3]


class Fitter:
    """numeric vectors over (monomial x colour sample) with a shared monomial index"""

    def __init__(self, free, syms):
        self.free, self.syms = free, syms
        self.sample = L.colour_sample(len(free), NS, 36)
        self.mi = {}

    def vec(self, cd):
        return L.vectorize(cd, self.free, self.sample, self.syms, self.mi)

    def dense(self, vs):
        ns, nm = len(self.sample), len(self.mi)
        M = np.zeros((nm * ns, len(vs)), dtype=complex)
        for k, v in enumerate(vs):
            for m, x in v.items():
                M[self.mi[m] * ns:(self.mi[m] + 1) * ns, k] = x
        return M


def independent(M, order, tol=1e-7):
    """greedy column selection in the given priority order"""
    keep, Q = [], np.zeros((M.shape[0], 0), dtype=complex)
    for j in order:
        v = M[:, j].copy()
        nv = np.linalg.norm(v)
        if nv < 1e-12:
            continue
        if Q.shape[1]:
            v = v - Q @ (Q.conj().T @ v)
            v = v - Q @ (Q.conj().T @ v)
        if np.linalg.norm(v) > tol * nv:
            keep.append(j)
            Q = np.hstack([Q, (v / np.linalg.norm(v))[:, None]])
    return keep


def qr_(z):
    return str(L.qround(z, den=20000))


def fit_named(target, named, free, syms, priority=None, extra_fixed=None):
    """least squares of target {ck: expr} on named [(name, cdict)], independent columns only.
    Returns dict(coeffs, dropped (dependent) names, resid max, resid norm, target norm, rank)"""
    F = Fitter(free, syms)
    tv = F.vec(target)
    bvs = [F.vec(cd) for _, cd in named]
    M = F.dense(bvs)
    y = F.dense([tv])[:, 0]
    order = list(range(len(named))) if priority is None else priority
    keep = independent(M, order)
    if keep:
        r, *_ = np.linalg.lstsq(M[:, keep], y, rcond=None)
        res = y - M[:, keep] @ r
    else:
        r, res = np.zeros(0), y
    coeffs = {named[j][0]: qr_(x) for j, x in zip(keep, r) if abs(x) > 1e-9}
    return dict(coeffs=coeffs, zero_or_dependent=[named[j][0] for j in range(len(named)) if j not in keep],
                rank=len(keep), resid_max=float(np.abs(res).max()) if res.size else 0.0,
                resid_norm=float(np.linalg.norm(res)), target_norm=float(np.linalg.norm(y))), (M, y, keep, r)


def me(op, ext):
    return O.me(op, ext)


def files(pat, b):
    if pat == "0":
        g2 = json.load(open(T.S36 / "out" / "ff_offshell.json"))["g2_LV"]
        g3 = json.load(open(T.OUT / "g3_-_-.json"))["E"]
        return g2, g3
    tag = f"{b}_-" if pat == "A" else f"-_{b}"
    g2 = json.load(open(T.OUT / f"g2_{tag}.json"))["E"]
    g3d = json.load(open(T.OUT / f"g3_{tag}.json"))
    assert not g3d["D0"], "Delta_0 double insertion non-empty"
    return g2, g3d["E"]


def E_basis(pat, b):
    if pat == "0":
        out = []
        for cn, col in [("c4", BS.c4), ("c5", BS.c5)]:
            out.append((f"T2[{cn}] f E", O.pair(BS.f(), BS.E(), col)))
            out.append((f"T3[{cn}] V_a nab^a E", BS.epair(lambda a: O.Vp(a), lambda c: BS.nab(BS.E(), c), col)))
        return out
    return BS.E_terms(b)


def main(pat, b):
    t0 = time.time()
    res = {"pattern": pat, "b": b}
    g2, g3 = files(pat, b)
    syms2 = L.syms_for(T.EXT2) + [u0]
    syms3 = L.syms_for(T.EXT3) + [u0]
    tot2, one2, two2 = load_total(g2)
    tot3, one3, two3 = load_total(g3)
    # 1. J_L
    nb2 = {k: L.nonbps_part(e, T.EXT2) for k, e in tot2.items()}
    nb3 = {k: L.nonbps_part(e, T.EXT3) for k, e in tot3.items()}
    res["JL_nonBPS_norm"] = dict(g2=norm({k: v for k, v in nb2.items() if v != 0}, FREE2, syms2),
                                 g3=norm({k: v for k, v in nb3.items() if v != 0}, FREE3, syms3))
    res["norms"] = dict(g2_one=norm(one2, FREE2, syms2), g2_two=norm(two2, FREE2, syms2),
                        g3_one=norm(one3, FREE3, syms3), g3_two=norm(two3, FREE3, syms3))
    print("JL / norms", res["JL_nonBPS_norm"], res["norms"], round(time.time() - t0, 1), flush=True)
    # 2. g^2
    A1 = BS.one_site(pat, b)
    LIFT = BS.lift0() if pat == "0" else BS.lift(pat, b)
    EB = E_basis(pat, b)
    me_a2 = me(A1, T.EXT2)
    res["g2_one_site_minus_a_norm"] = norm(L.add_cdict(one2, me_a2, -1), FREE2, syms2)
    res["g2_one_site_fit_a"] = fit_named(one2, [("(a)", me_a2)], FREE2, syms2)[0]
    named2 = [("(b) lift", me(LIFT, T.EXT2))] + [(n, me(op, T.EXT2)) for n, op in EB]
    f2, (M2, y2, keep2, r2) = fit_named(two2, named2, FREE2, syms2)
    res["g2_two_site_fit"] = f2
    print("g2 one-site - (a):", res["g2_one_site_minus_a_norm"], "\ng2 two-site:", f2, round(time.time() - t0, 1), flush=True)
    ecoef = {named2[j][0]: complex(x) for j, x in zip(keep2, r2)}
    if pat != "0":
        # the lift pieces separately (four free weights)
        named2p = [(n, me(op, T.EXT2)) for n, op in BS.lift_pieces(pat, b)] + named2[1:]
        res["g2_two_site_fit_lift_pieces_free"] = fit_named(two2, named2p, FREE2, syms2)[0]
        print("g2 lift pieces free:", res["g2_two_site_fit_lift_pieces_free"]["coeffs"], flush=True)
    # 3. g^3 one-site
    me_a3 = me(A1, T.EXT3)
    res["g3_one_site_minus_a_norm"] = norm(L.add_cdict(one3, me_a3, -1), FREE3, syms3)
    res["g3_one_site_fit_a"] = fit_named(one3, [("(a)", me_a3)], FREE3, syms3)[0]
    print("g3 one-site - (a):", res["g3_one_site_minus_a_norm"], res["g3_one_site_fit_a"]["coeffs"], round(time.time() - t0, 1), flush=True)
    # 4. g^3 two-site remainder
    pred = {}
    lift3 = me(LIFT, T.EXT3)
    pred = L.add_cdict(pred, lift3, ecoef.get("(b) lift", 0.0))
    Ecomp = {}
    for n, op in EB:
        if n in ecoef:
            Ecomp = L.add_cdict(Ecomp, me(op, T.EXT3), ecoef[n])
    R = L.add_cdict(L.add_cdict(two3, lift3, -1), Ecomp, -1)
    Ron = onshell(R)
    res["g3_two_site_minus_lift_minus_Ecompletion_norm"] = norm(R, FREE3, syms3)
    res["g3_same_onshell_norm"] = norm(Ron, FREE3, syms3)
    print("g3 two-site R, R_on norms:", res["g3_two_site_minus_lift_minus_Ecompletion_norm"], res["g3_same_onshell_norm"], round(time.time() - t0, 1), flush=True)
    if pat == "0":
        W = [(f"Wch[{p}]", onshell(me(BS.wch0(p), T.EXT3))) for p in BS.PERMS]
        res["g3_R_on_fit_Wch"] = fit_named(Ron, W, FREE3, syms3)[0]
        print("m=n=0 R_on on Wch:", res["g3_R_on_fit_Wch"], flush=True)
        NL = [(n, onshell(me(op, T.EXT3))) for n, op in BS.three_letter(0)]
        res["g3_R_on_fit_Wch_plus_e"] = fit_named(Ron, W + NL, FREE3, syms3)[0]
    else:
        dp = [(n, onshell(me(op, T.EXT3))) for n, op in BS.wch_basis(b, "noncurl")]
        da = [(n, onshell(me(op, T.EXT3))) for n, op in BS.wch_basis(b, "all")]
        ee = [(n, onshell(me(op, T.EXT3))) for n, op in BS.three_letter(b)]
        qx = [(n, onshell(me(op, T.EXT3))) for n, op in BS.cov_exact(b)]
        print("bases built", round(time.time() - t0, 1), flush=True)
        res["rank_e_alone"] = fit_named({}, ee, FREE3, syms3)[0]["rank"]
        res["rank_dprime_alone"] = fit_named({}, dp, FREE3, syms3)[0]["rank"]
        res["rank_dall_alone"] = fit_named({}, da, FREE3, syms3)[0]["rank"]
        res["rank_dprime_plus_e"] = fit_named({}, dp + ee, FREE3, syms3)[0]["rank"]
        res["rank_dall_plus_e"] = fit_named({}, da + ee, FREE3, syms3)[0]["rank"]
        res["rank_e_plus_covexact"] = fit_named({}, ee + qx, FREE3, syms3)[0]["rank"]
        res["rank_covexact_alone"] = fit_named({}, qx, FREE3, syms3)[0]["rank"]
        print("ranks", {k: v for k, v in res.items() if k.startswith("rank")}, flush=True)
        dn = [(n, onshell(me(op, T.EXT3))) for n, op in BS.wch_basis(b, "nat")]
        res["rank_dnat_alone"] = fit_named({}, dn, FREE3, syms3)[0]["rank"]
        res["rank_dnat_plus_e"] = fit_named({}, dn + ee, FREE3, syms3)[0]["rank"]
        res["rank_dnat_plus_covexact"] = fit_named({}, dn + qx, FREE3, syms3)[0]["rank"]
        table = {}
        for nm, Bs in [("d_nat", dn), ("d_nat+covexact", dn + qx), ("d_nat+e", dn + ee), ("d_nat+covexact+e", dn + qx + ee),
                       ("d'", dp), ("d'+covexact", dp + qx), ("d'+e", dp + ee), ("d'+covexact+e", dp + qx + ee),
                       ("d_all", da), ("d_all+covexact", da + qx), ("e", ee), ("covexact", qx)]:
            fr = fit_named(Ron, Bs, FREE3, syms3)[0]
            table[nm] = dict(rank=fr["rank"], resid_norm=fr["resid_norm"])
            res["fit_R_on__" + nm] = fr
            print(f"R_on on {nm:18s} rank {fr['rank']:3d} resid {fr['resid_norm']:.3e}", flush=True)
        res["resid_table"] = table
        res["target_norm_R_on"] = res["fit_R_on__e"]["target_norm"]
        print("d_nat+covexact+e coeffs:", res["fit_R_on__d_nat+covexact+e"]["coeffs"], flush=True)
        print("d_nat+e coeffs:", res["fit_R_on__d_nat+e"]["coeffs"], flush=True)
        res["fit_R_on__dprime"] = fit_named(Ron, dp, FREE3, syms3)[0]
        print("R_on on d':", res["fit_R_on__dprime"]["resid_norm"], res["fit_R_on__dprime"]["target_norm"], flush=True)
        res["fit_R_on__e"] = fit_named(Ron, ee, FREE3, syms3)[0]
        print("R_on on e:", res["fit_R_on__e"]["resid_norm"], flush=True)
        res["fit_R_on__dprime_e"] = fit_named(Ron, dp + ee, FREE3, syms3)[0]
        print("R_on on d'+e:", res["fit_R_on__dprime_e"], flush=True)
        res["fit_R_on__dall"] = fit_named(Ron, da, FREE3, syms3)[0]
        print("R_on on d_all:", res["fit_R_on__dall"]["resid_norm"], flush=True)
        res["fit_R_on__dprime_covexact"] = fit_named(Ron, dp + qx, FREE3, syms3)[0]
        print("R_on on d'+covexact:", res["fit_R_on__dprime_covexact"]["resid_norm"], flush=True)
        res["fit_R_on__dprime_covexact_e"] = fit_named(Ron, dp + qx + ee, FREE3, syms3)[0]
        print("R_on on d'+covexact+e:", res["fit_R_on__dprime_covexact_e"], flush=True)
        # (b) at g^3 with a FREE coefficient next to d', e (is it separately determined?)
        lb3 = onshell(L.add_cdict(lift3, {}, 1))
        R2 = onshell(L.add_cdict(two3, Ecomp, -1))
        res["fit_two_on_minus_E__lift_free_dprime_e"] = fit_named(R2, [("(b) lift g3", lb3)] + dp + ee, FREE3, syms3)[0]
        print("free lift:", res["fit_two_on_minus_E__lift_free_dprime_e"]["coeffs"].get("(b) lift g3"),
              res["fit_two_on_minus_E__lift_free_dprime_e"]["resid_norm"], flush=True)
    res["seconds"] = round(time.time() - t0, 1)
    json.dump(res, open(T.OUT / f"fit_{pat}{b}.json", "w"), indent=1)
    print("done", res["seconds"])


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 0)
