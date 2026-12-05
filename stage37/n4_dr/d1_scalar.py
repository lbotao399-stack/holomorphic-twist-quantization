"""D_1 on the scalar bilinears K_T = T_IJ A^a_I A^a_J in dimensional reduction, graph by graph, three gauges.

D_1 = -4 c_total, c_total = c_gluon + c_quartic + pi_A (units g^2 N/16 pi^2 per 1/eps; g^2 N/16 pi^2 = -2u).
  c_gluon  : gluon exchange between the two letters (engine, exact SU(2) colour);
  c_quartic: quartic scalar bubble;
  pi_A     : scalar self-energy (gauge loop + gaugino loop), 1/2 per leg.
Second evaluation, independent of the engine's tensor machinery:
  gluon exchange at zero momenta: numerator (l).(-l) - (1-xi)(l.l)(-l.l)/l^2 -> UV pole -xi, prefactor -1 (fixed at
     xi = 1 by the S=0 light-cone formula of twist2.py)  =>  c_gluon = xi;
  quartic: direct index contraction of the vertex -1/4 g^2 f f A A A A with the two letters (colour SU(2) and SU(3));
  self-energy: pi_A = 2 (m_gauge + m_gaugino), m_gauge = (3 - xi)/2 from the UV algebra of (2p-l)_mu (2p-l)_nu D_mu nu,
     m_gaugino = -(1/4) x 16 x 1/2 = -2 from the trace tr(sigb^I sig.k sigb^J sig.k') = -16 delta^IJ k.k'.
"""
import itertools
import json
import numpy as np
import engine as E
from cliff10 import SIG, SIGB

np.seterr(all="ignore")
W = list(range(4, 10))


def T_of(kind):
    T = np.zeros((10, 10))
    if kind == "K":
        T[4:, 4:] = np.eye(6)
    elif kind == "20a":
        T[4, 4], T[5, 5] = 1, -1
    elif kind == "20b":
        T[4, 6] = T[6, 4] = 1
    return T


def engine_values(xi):
    f, N = E.su2()
    nadj = 3
    out = {}
    for kind in ["K", "20a", "20b"]:
        T = T_of(kind)
        vals = {}
        for lab, terms, pref in [("gluon", [E.op_AA(T, nadj), E.V_AAA(f), E.V_AAA(f)], 0.5),
                                 ("quartic", [E.op_AA(T, nadj), E.V_AAAA(f)], 1.0)]:
            res = E.residue(terms, ["A", "A"], xi_gf=xi, design=E.DESIGN)
            tot = pref * sum(res.values())
            tot = 0.5 * (tot + np.transpose(tot, (2, 3, 0, 1)))
            X = np.einsum("aKaL->KL", tot)[4:, 4:] / nadj / N
            Ts = T[4:, 4:]
            c = np.vdot(Ts.ravel(), X.ravel()) / np.vdot(Ts.ravel(), Ts.ravel())
            vals[lab] = float(np.real(c))
            vals[lab + " residual"] = float(np.abs(X - c * Ts).max())
            vals[lab + " gauge-field output (summed)"] = float(np.abs(np.einsum("aKaL->KL", tot)[:4, :4]).max())
        out[kind] = vals
    p = np.array([0.3, -0.7, 0.4, 0.5])
    emf = lambda ext: {ext[0]: p, ext[1]: -p}
    def se(terms):
        res = E.residue_ext(terms, ["A", "A"], emf, xi_gf=xi, nroot=12, design=E.DESIGN)
        tot = 0.5 * sum(res.values())
        tot = 0.5 * (tot + np.transpose(tot, (2, 3, 0, 1)))
        return float(np.real(np.einsum("aKaL->KL", tot)[4, 4] / nadj / N / (p @ p)))
    mg = se([E.V_AAA(f), E.V_AAA(f)])
    mf = se([E.V_LLA(f), E.V_LLA(f)]) if xi == 1.0 else None
    out["self-energy m_gauge"] = mg
    out["self-energy m_gaugino"] = mf
    return out


def quartic_by_contraction(f, T):
    """Independent: contract the two letters with two legs of -1/4 f^{xab} f^{xcd} A^a_M A^b_N A^c_M A^d_N
    (internal indices M, N over the six scalars; eps-scalar legs give O(4-D)).  Bubble pole = 1 per unit vertex."""
    nadj = f.shape[0]
    n = 6
    V = -0.25 * np.einsum("xab,xcd,MP,NQ->aMbNcPdQ", f, f, np.eye(n), np.eye(n))
    V = V.reshape(nadj * n, nadj * n, nadj * n, nadj * n)
    # symmetrise over all 24 orderings of the four legs (sum over contraction patterns)
    Vs = sum(np.transpose(V, p) for p in itertools.permutations(range(4)))
    O = np.einsum("ab,IJ->aIbJ", np.eye(nadj), T[4:, 4:]).reshape(nadj * n, nadj * n)
    # contract letters (O's two slots) with legs 1,2 of the symmetrised vertex; legs 3,4 are outputs
    out = np.einsum("pq,pqrs->rs", O, Vs) / 2  # 1/2: the two letters are identical bosons in O's quadratic form
    out = out.reshape(nadj, n, nadj, n)
    X = np.einsum("aKaL->KL", out) / nadj
    return X


def run():
    rep = {}
    for xi in [1.0, 0.0, 3.0]:
        ev = engine_values(xi)
        piA = 2 * (ev["self-energy m_gauge"] + (ev["self-energy m_gaugino"] if ev["self-energy m_gaugino"] is not None else -2.0))
        blk = {"engine": ev, "pi_A": piA}
        for kind in ["K", "20a", "20b"]:
            c = ev[kind]["gluon"] + ev[kind]["quartic"] + piA
            blk[f"D1({kind})"] = -4 * c
        # second evaluation
        blk["analytic c_gluon = xi"] = xi
        blk["analytic m_gauge = (3-xi)/2"] = (3 - xi) / 2
        rep[f"xi={xi:g}"] = blk
    # quartic by independent contraction, SU(2) and SU(3)
    for name, (f, N) in [("su2", E.su2()), ("su3", E.su3())]:
        for kind in ["K", "20a", "20b"]:
            T = T_of(kind)
            X = quartic_by_contraction(f, T)
            Ts = T[4:, 4:]
            c = np.vdot(Ts.ravel(), X.ravel()) / np.vdot(Ts.ravel(), Ts.ravel()) / N
            rep[f"quartic by contraction {name} {kind}"] = float(np.real(c))
    # gaugino-loop trace, analytic
    tr = np.trace(SIGB[4] @ SIG[0] @ SIGB[4] @ SIG[0])
    rep["tr(sigb^I sig^mu sigb^I sig^mu) (expect -16)"] = float(np.real(tr))
    return rep


if __name__ == "__main__":
    rep = run()
    print(json.dumps(rep, indent=1))
    json.dump(rep, open("out/d1_scalar.json", "w"), indent=1)
