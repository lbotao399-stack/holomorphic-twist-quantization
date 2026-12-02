#!/usr/bin/env python3
"""Stage 36 / Ch3-4 (closing discrepancy 4): the finite symmetry-restoring counterterm of the single-Majorana scheme
in the gaugino sector at order g^3, and its bracket with O_1 = phibar_A fhat_B.

The bracket {dS_fin, phibar_A fhat_B} reaches the order-g^3 lambdabar channel (phibar, lambdabar, V) through the
antifield of lambda_- in fhat (engine: fhat = f_++ + KS lambda^{ddagger}_{L-}, E_f = KS x hat part of dS/dLambda_{L-}),
i.e. through the lambda_- lambdabar V part of dS_fin.  That part is fixed by BRST restoration of the bulk one-loop
effective action of the gaugino in the matter loops:
  Gamma_2 (lambda lambdabar):    X = Y1, seq [Y2]                       (order g^2, momenta to first order)
  Gamma_3 (lambda lambdabar V):  X = Y1, seq perms {Pg, Y2}, {sg, Y2}  (order g^3, zero momentum)
  defect D (c lambda lambdabar): X = Delta_BRST (B_S and B_A parts), seq perms {Y1, Y2}   (order g^3, first order)
(the matter loops integrate out matter in a gaugino/gluon background, a gauge-invariant subset).  Checks:
  * pole parts R_0: Gamma_3 = covariant completion of Gamma_2 (gauge invariance of the poles);
  * finite evanescent parts: Gamma_2^{fin} = 0, so the non-invariant part of Gamma_3^{fin} is B = Gamma_3^{fin};
  * the defect D equals the BRST variation of B (V -> i p_c c), i.e. the Ward identity s_0 Gamma_1 = [Delta . Gamma]_1.
Then dS_fin^{(lambda lambdabar V)} = -B, and its bracket with O_1 is  KS x delta_{AC} x (-B)[(B, L-), (D, j), (E, mu)].
Output: out/fincount_A.pkl (raw ring results), out/fincount_A.json (checks), out/g3_A_O1_3_bracket.pkl (bracket store
in the format of g3run.py).  Usage: python3 fincount.py [VARIANT]
"""
import itertools, json, pickle, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
import majmodel as MJ
import mmodel as MM
import cring as CR
import model as MD
import bmhv as B
import conventions as CV
import g3analyze as GA
import majcompare as MC
import g3run as G3

variant = sys.argv[1] if len(sys.argv) > 1 else "A"
hg = variant == "H"
V = MJ.build(hat_gluon=hg, with_w=True, keep_ds=(3,))
DS, DB = MJ.insertion_vertices(V, hat_gluon=hg)
vt = {v.name: v for v in V["verts"]}
Y1, Y2, PG, SG = vt["Y1_P"], vt["Y2_P"], vt["Pg_P"], vt["sg_P"]


def ring_sum(X, seqs, ext, emax, order):
    eng = B.Engine(n_ext=len(ext), emax=emax)
    ring = CR.CRingT(MD.Model, eng)
    acc = defaultdict(lambda: defaultdict(dict))
    for s in seqs:
        for ck, d in ring.run(X, s, ext, order=order).items():
            for ee, dd in d.items():
                for p, arr in dd.items():
                    acc[ck][ee][p] = acc[ck][ee].get(p, 0) + np.asarray(arr)
    return {ck: {ee: dict(dd) for ee, dd in d.items()} for ck, d in acc.items()}


L0, L1, VV, CC = ("L", 0, "C"), ("L", 1, "D"), ("V", 2, "E"), ("c", 2, "E")
raw = {}
raw["G2"] = ring_sum(Y1, [[Y2]], [L0, L1], 1, 1)
raw["G3"] = ring_sum(Y1, [list(p) for p in itertools.permutations([PG, Y2])] +
                     [list(p) for p in itertools.permutations([SG, Y2])], [L0, L1, VV], 0, 2)
raw["D"] = {}
for Dv in DB:
    raw["D"][Dv.name] = ring_sum(Dv, [list(p) for p in itertools.permutations([Y1, Y2])], [L0, L1, CC], 1, 2)
pickle.dump(raw, open(HERE / "out" / f"fincount_{variant}.pkl", "wb"))


# ------------------------------------------------------------------------------------------------ numeric amplitudes
def amp(res, R, free, nlegs_axes, NE, npow, part):
    """ring result -> numeric array for the given npow: part 'const' -> [colour free..., axes...];
    part 'lin' -> [colour free..., axes..., leg, mu] (coefficient of p_{leg, mu})"""
    out = None
    for ck, d in res.items():
        col = 0
        for c0, net in GA.factors(ck):
            col = col + complex(c0) * GA.tensor(net, R, free)
        for ee, dd in d.items():
            if npow not in dd:
                continue
            a = np.asarray(dd[npow])
            k = [i for i, x in enumerate(ee) if x]
            if part == "const":
                if k:
                    continue
                t = np.multiply.outer(col, a)
            else:
                if not k:
                    continue
                assert len(k) == 1 and ee[k[0]] == 1
                mom = np.zeros((NE, 4)); mom[k[0] // 4, k[0] % 4] = 1
                t = np.multiply.outer(np.multiply.outer(col, a), mom)
            out = t if out is None else out + t
    return out


def adj_colour(facs, dps, R, free):
    """colour tensor of a network whose free names are all adjoint (gaugino, gluon, ghost legs)"""
    nadj = R["F"].shape[0]
    tens, subs = [], []
    for f in facs:
        tens.append(R["F"]); subs.append(f[1:])
    for a, b in dps:
        tens.append(np.eye(nadj)); subs.append((a, b))
    names = sorted({x for s_ in subs for x in s_} | set(free))
    lt = {n: chr(ord("a") + i) for i, n in enumerate(names)}
    return np.einsum(",".join("".join(lt[x] for x in s_) for s_ in subs) + "->" + "".join(lt[n] for n in free), *tens)


def tree(term, ext, R, NE):
    """tree amplitude of an action Term with all slots external, in the ring's convention (externals in list order,
    Grassmann sign of the permutation slot order -> external order); returns array like amp()."""
    sl = term.slots
    free = [e[2] for e in ext]
    fk = lambda s: "L" if s.f == "L" else s.f
    out = 0
    for perm in itertools.permutations(range(len(sl))):
        if any(fk(sl[perm[e]]) != ext[e][0] for e in range(len(ext))):
            continue
        # perm[e] = slot of external e
        odd = [perm[e] for e in range(len(ext)) if B.PARITY[sl[perm[e]].f]]
        inv = sum(1 for i in range(len(odd)) for j in range(i + 1, len(odd)) if odd[i] > odd[j])
        sign = -1 if inv % 2 else 1
        # colour
        name = {sl[perm[e]].col: ext[e][2] for e in range(len(ext))}
        facs, dps = [], []
        for c in term.colour:
            if c[0] == "d":
                dps.append((name.get(c[1], c[1]), name.get(c[2], c[2])))
            elif c[0] in ("r", "rA"):
                facs.append(("r",) + c[1:2] + tuple(name.get(x, x) for x in c[2:]))
            else:
                facs.append(("F",) + tuple(name.get(x, x) for x in c))
        col = adj_colour(facs, dps, R, free)
        # spinor/vector axes: tensor axes are bar slots in slot order, then mom axes
        bar = [i for i, s in enumerate(sl) if s.axis()]
        T = term.tensor
        nb = len(bar)
        ext_bar = [perm[e] for e in range(len(ext)) if sl[perm[e]].axis()]
        T = np.transpose(T, [bar.index(s) for s in ext_bar] + list(range(nb, T.ndim)))
        mom = np.zeros((NE, 4) + (4,) * 0)
        if term.mom_slots:
            assert len(term.mom_slots) == 1
            leg = [e for e in range(len(ext)) if perm[e] == term.mom_slots[0]][0]
            # T[..., mu] p_mu with p = momentum of leg -> array [..., leg, mu]
            Tm = np.zeros(T.shape[:-1] + (NE, 4), dtype=complex)
            Tm[..., leg, :] = T
            T = Tm
        else:
            T = np.multiply.outer(T, np.zeros((NE, 4)))      # constant: kept separately below
        out = out + sign * np.multiply.outer(col, T)
    return out


def tree_const(term, ext, R):
    """zero-momentum tree amplitude (no momentum axes)"""
    sl = term.slots
    free = [e[2] for e in ext]
    fk = lambda s: "L" if s.f == "L" else s.f
    out = 0
    for perm in itertools.permutations(range(len(sl))):
        if any(fk(sl[perm[e]]) != ext[e][0] for e in range(len(ext))):
            continue
        odd = [perm[e] for e in range(len(ext)) if B.PARITY[sl[perm[e]].f]]
        inv = sum(1 for i in range(len(odd)) for j in range(i + 1, len(odd)) if odd[i] > odd[j])
        sign = -1 if inv % 2 else 1
        name = {sl[perm[e]].col: ext[e][2] for e in range(len(ext))}
        facs, dps = [], []
        for c in term.colour:
            if c[0] == "d":
                dps.append((name.get(c[1], c[1]), name.get(c[2], c[2])))
            else:
                facs.append(("F",) + tuple(name.get(x, x) for x in c))
        col = adj_colour(facs, dps, R, free)
        bar = [i for i, s in enumerate(sl) if s.axis()]
        ext_bar = [perm[e] for e in range(len(ext)) if sl[perm[e]].axis()]
        T = np.transpose(term.tensor, [bar.index(s) for s in ext_bar])
        out = out + sign * np.multiply.outer(col, T)
    return out


def fit(y, x):
    num = np.vdot(np.ravel(x), np.ravel(y)); den = np.vdot(np.ravel(x), np.ravel(x))
    r = num / den if abs(den) > 0 else 0
    return complex(r), float(np.abs(y - r * x).max()), float(np.abs(y).max())


def reps_all():
    R = MC.reps()
    t = MC.RP.su_basis(3)
    F = R["su3_adj"]["F"]
    rng = np.random.default_rng(11)
    U, _ = np.linalg.qr(rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)))
    adj = R["su3_adj"]["rho"]
    R["su3_adj_complex_basis"] = dict(F=F, rho=np.einsum("ij,ajk,lk->ail", U, adj, U.conj()), U=U, eta=U)
    fund = MC.RP.rep_fund(t)
    def blockdiag(*ms):
        n = sum(m.shape[1] for m in ms)
        out = np.zeros((ms[0].shape[0], n, n), dtype=complex); o = 0
        for m in ms:
            k = m.shape[1]; out[:, o:o + k, o:o + k] = m; o += k
        return out
    R["su3_8+3"] = dict(F=F, rho=blockdiag(adj, fund), eta=np.vstack([np.eye(8), np.zeros((3, 8))]))
    R["su3_8+3+3b"] = dict(F=F, rho=blockdiag(adj, fund, -np.transpose(fund, (0, 2, 1))),
                           eta=np.vstack([np.eye(8), np.zeros((6, 8))]))
    rng2 = np.random.default_rng(13)
    W, _ = np.linalg.qr(rng2.normal(size=(11, 11)) + 1j * rng2.normal(size=(11, 11)))
    R["su3_(8+3)_mixed_basis"] = dict(F=F, rho=np.einsum("ij,ajk,lk->ail", W, R["su3_8+3"]["rho"], W.conj()),
                                      eta=W @ R["su3_8+3"]["eta"])
    rng3 = np.random.default_rng(17)
    W3, _ = np.linalg.qr(rng3.normal(size=(14, 14)) + 1j * rng3.normal(size=(14, 14)))
    R["su3_(8+3+3b)_mixed_basis"] = dict(F=F, rho=np.einsum("ij,ajk,lk->ail", W3, R["su3_8+3+3b"]["rho"], W3.conj()),
                                         eta=W3 @ R["su3_8+3+3b"]["eta"])
    # 3+3bar in its real (invariant) basis: the pairing 3 <-> 3bar is the identity in the basis (q + qbar)/sqrt2, i(q - qbar)/sqrt2
    Q = np.block([[np.eye(3), np.eye(3)], [1j * np.eye(3), -1j * np.eye(3)]]) / np.sqrt(2)
    r33 = np.einsum("ij,ajk,lk->ail", Q, blockdiag(fund, -np.transpose(fund, (0, 2, 1))), Q.conj())
    R["su3_8+(3+3b)_real_basis"] = dict(F=F, rho=blockdiag(adj, r33), eta=np.vstack([np.eye(8), np.zeros((6, 8))]))
    R["su3_adj"]["eta"] = np.eye(8)
    for k in ("su3_3", "su3_3+3b+1"):
        R[k]["eta"] = None
    for v in R.values():
        v.setdefault("Y", np.zeros((v["rho"].shape[1],) * 3)); v.setdefault("Yb", np.zeros((v["rho"].shape[1],) * 3))
    return R


def main():
    out = {}
    kin = MM.kinetic_spinor("G")[0]
    ggb = MD.gaugino_gluon().terms[0]
    R_all = reps_all()
    for rn, R in R_all.items():
        r = {}
        # Gamma_2: pole and finite parts versus the gaugino kinetic term
        G2p = amp(raw["G2"], R, ["C", "D"], 2, 2, 0, "lin")
        G2f = amp(raw["G2"], R, ["C", "D"], 2, 2, 1, "lin")
        G2c = amp(raw["G2"], R, ["C", "D"], 2, 2, 0, "const")
        r["Gamma2_pole_momentum_free_max"] = 0.0 if G2c is None else float(np.abs(G2c).max())
        K = tree(kin, [L0, L1], R, 2)
        z0, res0, sc0 = fit(G2p, K)
        r["Gamma2_pole_vs_kinetic"] = [z0.real, z0.imag, res0, sc0]
        r["Gamma2_finite_evanescent_max"] = 0.0 if G2f is None else float(np.abs(G2f).max())
        r["Gamma2_pole_scale"] = 0.0 if G2p is None else float(np.abs(G2p).max())
        # Gamma_3 pole versus covariant completion z0 x gaugino-gluon vertex
        G3p = amp(raw["G3"], R, ["C", "D", "E"], 3, 3, 0, "const")
        G3f = amp(raw["G3"], R, ["C", "D", "E"], 3, 3, 1, "const")
        Tgg = tree_const(ggb, [L0, L1, VV], R)
        zz, resz, scz = fit(G3p, Tgg)
        r["Gamma3_pole_vs_gaugino_gluon"] = [zz.real, zz.imag, resz, scz]
        r["pole Ward identity z(Gamma3)/z(Gamma2)"] = [(zz / z0).real if abs(z0) else None, (zz / z0).imag if abs(z0) else None]
        Bfin = -2 * G3f if G3f is not None else 0 * Tgg                       # finite local part, units 1/16pi^2
        r["Gamma3_finite_max"] = float(np.abs(Bfin).max())
        r["Gamma3_finite_vs_gaugino_gluon"] = list(map(lambda x: x if not isinstance(x, complex) else [x.real, x.imag],
                                                       fit(Bfin, Tgg)))
        # defect D = [Delta_BRST . Gamma] finite part, coefficient of p_c (leg 2)
        Dtot = 0
        for nm, res in raw["D"].items():
            Dp = amp(res, R, ["C", "D", "E"], 2, 3, 0, "lin")
            Df = amp(res, R, ["C", "D", "E"], 2, 3, 1, "lin")
            Dc0 = amp(res, R, ["C", "D", "E"], 2, 3, 1, "const")
            r[f"defect_{nm}_momentum_free_max"] = 0.0 if Dc0 is None else float(np.abs(Dc0).max())
            r[f"defect_{nm}_pole_max"] = 0.0 if Dp is None else float(np.abs(Dp).max())
            if Df is not None:
                Dtot = Dtot + (-2) * Df
        Dc = Dtot[..., 2, :] if not np.isscalar(Dtot) else None             # [C,D,E,i,j,mu]: coefficient of p_c,mu
        Dother = float(np.abs(Dtot[..., :2, :]).max()) if Dc is not None else 0.0
        sB = 1j * Bfin                                                       # s_BRST(B): V_mu -> i p_c,mu c
        if Dc is not None:
            rr, rres, rsc = fit(Dc, sB)
            r["defect_vs_BRST_variation_of_B"] = [rr.real, rr.imag, rres, rsc]
        r["defect_terms_without_p_c_max"] = Dother
        out[rn] = r
        print(rn, json.dumps(r), flush=True)
        R["_Bfin"] = Bfin
    # bracket store (symbolic colour, engine keys): KS x delta_{AC} x (-B)[(B, L-), j, mu]
    store = {}
    for ck, d in raw["G3"].items():
        facs, dps = ck
        ren = lambda x: "B" if x == "C" else x
        facs2 = tuple(tuple(ren(y) if not (isinstance(y, str) and y in ("r", "rA", "P")) else y for y in f) for f in facs)
        dps2 = tuple(tuple(ren(y) for y in p) for p in dps) + (("A", "C"),)
        expr = 0
        for ee, dd in d.items():
            if 1 not in dd:
                continue
            a = np.asarray(dd[1])                              # [Lambda0 (4), Lambda1 (4), V (4)]
            G = -(-2 * a)                                      # dS_fin amplitude = -B
            sub = MD.KS * G[CV.L_MINUS]                         # [Lambda1, V]
            expr += G3.bps3(sub.reshape(-1), sub.shape, [("SbP", 0, "C"), ("L", 1, "D"), ("V", 2, "E")], (0,) * 12)
        expr = GA.sp.expand(expr)
        if expr != 0:
            store.setdefault("BRACKET:dS_fin", {})[(facs2, dps2)] = expr
    pickle.dump(dict(variant=variant, op="O1", order=3, externals=[("SbP", 0, "C"), ("L", 1, "D"), ("V", 2, "E")],
                     store=store), open(HERE / "out" / f"g3_{variant}_O1_3_bracket.pkl", "wb"))
    json.dump(out, open(HERE / "out" / f"fincount_{variant}.json", "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
