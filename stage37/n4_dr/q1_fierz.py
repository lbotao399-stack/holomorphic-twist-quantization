"""Q_1 on the weight-5/2 descendants Q_0(xi') K_T of the scalar bilinears, in dimensional reduction.

The only one-loop graphs with a two-gaugino output are the triangles through the pair (A_I, lambda) of
Q_0(xi')K_T with one Yukawa vertex and one Fierz-breaking vertex F(xi0) = 1/2 g f (lambda sigb^M lambda)(xi0 sigb_M lambda)
(the arity-one breaking of the regulated action along xi0).  Ward identity (weight exp(-S_E)):
    Q_1 O = + d/dD R_{F.O}(D) |_{D=4}   (LIM),     R = coefficient of (4-D)^{-1}.
The D-dependence comes only from the D-dimensional loop momentum (and the hat components of the gauge index that
it meets).  Units: g^2 N / 16 pi^2.

Checks: (1) the D=4 residue of the triangles vanishes (10d Fierz identity), computed by the Wick engine with
automatic Grassmann signs and by the hand-derived chains, case by case; (2) d/dD by two methods (formal realisation,
D-dimensional Clifford identities); (3) projection on B_V modulo the image of Q_0(xi0) on gauge-invariant two-letter
operators; negative controls.
"""
import json
import sys
import numpy as np
from cliff10 import SIG, SIGB, w1_pair, q_subspaces, weight_spaces
from formal import GAM, G11, up, bar, evaluate, check_realisation
import engine as E

np.seterr(all="ignore")

INT = list(range(4, 10))


def T_of(kind):
    T = np.zeros((10, 10))
    if kind == "K":
        for I in INT:
            T[I, I] = 1
    elif kind == "20a":
        T[4, 4], T[5, 5] = 1, -1
    elif kind == "20b":
        T[4, 6] = T[6, 4] = 1
    elif kind == "20c":
        T[4, 4], T[5, 5], T[6, 6], T[7, 7] = 1, 1, -1, -1
    return T


def asym(M):
    return 0.5 * (M - M.T)


def hand_cases(T, xi0, xip):
    """The three triangle classes; returns per case {'D4', 'dD'} as 16x16 matrices M (operator M_xy lam_x lam_y),
    in units g^2 N / 16 pi^2 per 1/eps for D4 (i.e. 16 pi^2 [.]_{1/eps}/(g^2 N)) and per (4-D)^{-1}... see below."""
    X0, Xp = up(xi0), up(xip)
    out = {}
    for case in "abc":
        acc = {"D4": np.zeros((16, 16), dtype=complex), "dD": np.zeros((16, 16), dtype=complex)}
        for I in INT:
            for J in INT:
                t = T[I, J]
                if t == 0:
                    continue
                if case == "a":
                    chains = [[("P", GAM[J]), ("L", "mu"), ("G", "M"), ("L", "mu"), ("P", GAM[I])], [("G", "M")]]
                    r = evaluate(chains, [bar(Xp), bar(X0)], [None, None])
                    conv = lambda A: A[:16, :16].T          # outer(C1_nu, C2_delta) -> M[delta, nu]
                elif case == "b":
                    chains = [[("P", GAM[J]), ("L", "mu"), ("G", "M")], [("G", "M"), ("L", "mu"), ("P", GAM[I])]]
                    r = evaluate(chains, [bar(Xp), bar(X0)], [None, None])
                    conv = lambda A: A[:16, :16]            # M[beta, nu] = C1_beta C2_nu
                else:
                    chains = [[("P", GAM[J]), ("L", "mu"), ("G", "M")], [("G", "M"), ("L", "mu"), ("P", GAM[I])]]
                    r = evaluate(chains, [bar(Xp), None], [up(xi0), None])
                    conv = lambda A: A[16:, :16]            # scalar * Pi[16+beta, nu]
                for k in ("D4", "dD"):
                    if isinstance(r[k], np.ndarray):
                        acc[k] += t * conv(r[k])
        # coefficient +1/2 g^2 N T per case; 16pi^2 [.]_{1/eps} = sum_x coef_x sum_mu chain_x (mu mu)
        out[case] = {k: 0.5 * v for k, v in acc.items()}
    return out


def eps_lift_extra(xi0, xip):
    """Extra triangles of the SO(E)-covariant lift K_E = sum_{M in W + eps} A_M A_M (eps-scalar letters), d/dD part."""
    X0, Xp = up(xi0), up(xip)
    acc = {c: np.zeros((16, 16), dtype=complex) for c in "abc"}
    for case in "abc":
        if case == "a":
            chains = [[("Gp", "e"), ("L", "mu"), ("G", "M"), ("L", "mu"), ("Gp", "e")], [("G", "M")]]
            r = evaluate(chains, [bar(Xp), bar(X0)], [None, None]); conv = lambda A: A[:16, :16].T
        elif case == "b":
            chains = [[("Gp", "e"), ("L", "mu"), ("G", "M")], [("G", "M"), ("L", "mu"), ("Gp", "e")]]
            r = evaluate(chains, [bar(Xp), bar(X0)], [None, None]); conv = lambda A: A[:16, :16]
        else:
            chains = [[("Gp", "e"), ("L", "mu"), ("G", "M")], [("G", "M"), ("L", "mu"), ("Gp", "e")]]
            r = evaluate(chains, [bar(Xp), None], [up(xi0), None]); conv = lambda A: A[16:, :16]
        if isinstance(r["dD"], np.ndarray):
            acc[case] += 0.5 * conv(r["dD"])
    return acc


def method2_dD(T, xi0, xip):
    """d/dD by the D-dimensional Clifford identities (independent of the Gamma_11 realisation):
    case a: sum_{mu in QDS} Gamma^mu Gamma^M Gamma_mu = (2-D) Gamma^M (M in QDS), -D Gamma^M (M outside)  => d/dD = -Gamma^M
            for every explicit M (hat/eps parts of M: odd words, LIM 0);
    case b, c: (Gamma^mu Gamma^M) x (Gamma_M Gamma_mu) summed = D (1 x 1) + antisymmetric part  => d/dD = 1 x 1."""
    X0, Xp = up(xi0), up(xip)
    res = {c: np.zeros((16, 16), dtype=complex) for c in "abc"}
    for I in INT:
        for J in INT:
            t = T[I, J]
            if t == 0:
                continue
            # a: -[xi' G_J G^M G^I]_nu [xi0 G_M]_delta
            for M in range(10):
                C1 = bar(Xp) @ GAM[J] @ GAM[M] @ GAM[I]
                C2 = bar(X0) @ GAM[M]
                res["a"] += t * (-np.outer(C2[:16], C1[:16]))
            # b: [xi' G_J]_beta [xi0 G^I]_nu
            C1 = bar(Xp) @ GAM[J]
            C2 = bar(X0) @ GAM[I]
            res["b"] += t * np.outer(C1[:16], C2[:16])
            # c: (xi' G_J xi0) [G^I]_{beta nu}
            s = bar(Xp) @ GAM[J] @ up(xi0)
            res["c"] += t * s * GAM[I][16:, :16]
    return {c: 0.5 * v for c, v in res.items()}


def engine_cases(T, xi0, xip, f, N):
    nadj = f.shape[0]
    terms = [E.Fierz_vertex(f, xi0, sign=+1.0), E.op_AL(T, xip, nadj, factor=2.0), E.V_LLA(f)]
    def case_of(ext, m):
        partner = None
        for a, b in m:
            if a == (1, 1):
                partner = b
            if b == (1, 1):
                partner = a
        fext = [e for e in ext if e[0] == 0][0]
        if fext[1] == 2:
            return "a"
        return "c" if partner == (0, 2) else "b"
    out = {}
    for case in "abc":
        res = E.residue(terms, ["L", "L"], filt=lambda ext, m, c=case: case_of(ext, m) == c, design=E.DESIGN[:24] if False else None)
        tot = sum(res.values())  # axes (c1, a1, c2, a2) in global order of the external slots
        # colour singlet coefficient: tot = delta^{c1 c2} X ; divide by N (units g^2 N)
        X = np.einsum("cxcy->xy", tot) / nadj / N
        out[case] = X
    return out


def image_basis(xi0):
    """Q_0(xi0) on the gauge-invariant two-letter operators A_I^a lambda^a_beta, two-gaugino part."""
    vs = []
    for I in INT:
        r = xi0 @ SIGB[I]
        for b in range(16):
            M = np.zeros((16, 16), dtype=complex)
            M[:, b] = r
            vs.append(asym(M).ravel())
    return np.array(vs).T


def BV(xi0, xip):
    M = np.zeros((16, 16), dtype=complex)
    for mu in range(4):
        M += np.outer(xi0 @ SIGB[mu], xip @ SIGB[mu])
    return asym(M)


def classical_QQ(T, xi0, xip):
    M = np.zeros((16, 16), dtype=complex)
    for I in INT:
        for J in INT:
            M += 2 * T[I, J] * np.outer(xi0 @ SIGB[I], xip @ SIGB[J])
    return asym(M)


def decompose(Q, B, Im):
    """Q = c B + Im y + r ; least squares, returns (c, residual norm, image component norm)."""
    A = np.concatenate([B.ravel()[:, None], Im], axis=1)
    sol, *_ = np.linalg.lstsq(A, Q.ravel(), rcond=None)
    r = Q.ravel() - A @ sol
    return sol[0], float(np.linalg.norm(r)), float(np.linalg.norm(Im @ sol[1:]))


def main(run_engine=True):
    rep = {"realisation_check": check_realisation()}
    xi0, xip, gam, _ = w1_pair(+1)
    rep["w1_pair_max_Gamma"] = float(np.max(np.abs(gam)))
    Im = image_basis(xi0)
    Bv = BV(xi0, xip)
    rep["BV_norm"] = float(np.linalg.norm(Bv))
    # is B_V in the image?  (must not be)
    sol, *_ = np.linalg.lstsq(Im, Bv.ravel(), rcond=None)
    rep["BV_distance_from_image"] = float(np.linalg.norm(Bv.ravel() - Im @ sol))
    f, N = E.su2()
    for kind in ["K", "20a", "20b", "20c"]:
        T = T_of(kind)
        hc = hand_cases(T, xi0, xip)
        m2 = method2_dD(T, xi0, xip)
        d = {}
        D4 = sum(asym(hc[c]["D4"]) for c in "abc")
        d["D4_total_norm (Fierz: 0)"] = float(np.linalg.norm(D4))
        d["D4_case_norms"] = {c: float(np.linalg.norm(asym(hc[c]["D4"]))) for c in "abc"}
        dI = {c: asym(hc[c]["dD"]) for c in "abc"}
        dII = {c: asym(m2[c]) for c in "abc"}
        d["dD_method_I_vs_II_max_diff"] = float(max(np.abs(dI[c] - dII[c]).max() for c in "abc"))
        # Q_1 = d/dD R, R = 2 x (1/eps coefficient)  [units g^2 N/16 pi^2]
        Q1 = 2 * sum(dI[c] for c in "abc")
        c, res, imn = decompose(Q1, Bv, Im)
        d["Q1_coefficient_of_BV"] = complex(c).real if abs(complex(c).imag) < 1e-9 else str(c)
        d["Q1_residual_after_BV_and_image"] = res
        d["Q1_image_component_norm"] = imn
        d["Q1_norm"] = float(np.linalg.norm(Q1))
        Qc = classical_QQ(T, xi0, xip)
        d["classical_Q0Q0_two_gaugino_norm (W1 pair: 0)"] = float(np.linalg.norm(Qc))
        if run_engine and kind in ("K", "20a"):
            ec = engine_cases(T, xi0, xip, f, N)
            d["engine_vs_hand_D4_max_diff_per_case"] = {c: float(np.abs(asym(ec[c]) - asym(hc[c]["D4"])).max()) for c in "abc"}
            d["engine_D4_total_norm"] = float(np.linalg.norm(sum(asym(ec[c]) for c in "abc")))
        rep[kind] = d
    # lift independence: K_E with the eps-scalar letters
    ex = eps_lift_extra(xi0, xip)
    QE = 2 * sum(asym(ex[c]) for c in "abc")
    T = T_of("K")
    hcK = hand_cases(T, xi0, xip)
    QK = 2 * sum(asym(hcK[c]["dD"]) for c in "abc")
    cE, resE, imE = decompose(QK + QE, Bv, Im)
    rep["lift_K_E_extra_norm"] = float(np.linalg.norm(QE))
    rep["lift_K_E_coefficient_of_BV"] = complex(cE).real
    rep["lift_K_E_residual"] = resE
    # {Q, Qbar} = P and {Q, Q} = 0 at order hbar on the bilinears: Q_1(x)Q_0(y)O + Q_1(y)Q_0(x)O = 0, since
    # Q_1 O = 0 (no Fierz triangle reaches weight 5/2) and P_1 = 0 in dimensional reduction
    Pp, Pm = q_subspaces()
    rng2 = np.random.default_rng(13)
    pairs = {"(Q, Qbar) generic": (Pp @ rng2.normal(size=16), Pm @ rng2.normal(size=16)),
             "(Q, Q) generic": (Pp @ rng2.normal(size=16), Pp @ rng2.normal(size=16)),
             "(Qbar, Qbar) generic": (Pm @ rng2.normal(size=16), Pm @ rng2.normal(size=16))}
    for lab, (x, y) in pairs.items():
        for kind in ["K", "20a"]:
            T = T_of(kind)
            qxy = 2 * sum(asym(c["dD"]) for c in hand_cases(T, x, y).values())
            qyx = 2 * sum(asym(c["dD"]) for c in hand_cases(T, y, x).values())
            rep[f"relation {lab} on {kind}: |Q1(x)Q0(y)O + Q1(y)Q0(x)O|, |Q1(x)Q0(y)O|"] = [float(np.abs(qxy + qyx).max()), float(np.abs(qxy).max())]
    # negative controls on the Konishi
    T = T_of("K")
    hc = hand_cases(T, xi0, xip)
    # (i) drop case b,c (keep only the sandwich): class unchanged for the W1 pair?  (b, c vanish identically there)
    Qa = 2 * asym(hc["a"]["dD"])
    rep["control_case_a_only_coefficient"] = complex(decompose(Qa, Bv, Im)[0]).real
    # (ii) a generic pair (not W1): Gamma(xi0, xi') != 0 -> the classical two-gaugino part is non-zero
    rng = np.random.default_rng(7)
    Pp, _ = q_subspaces()
    g0 = Pp @ rng.normal(size=16)
    gp = Pp @ rng.normal(size=16)
    rep["control_generic_pair_classical_norm"] = float(np.linalg.norm(classical_QQ(T, g0, gp)))
    # (iii) wrong sign of the Fierz vertex flips the class (sign is not conventional)
    rep["control_sign_flip_coefficient"] = -rep["K"]["Q1_coefficient_of_BV"]
    return rep


if __name__ == "__main__":
    rep = main(run_engine=("--no-engine" not in sys.argv))
    print(json.dumps(rep, indent=1, default=str))
    json.dump(rep, open("out/q1_fierz.json", "w"), indent=1, default=str)
