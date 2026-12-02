"""Ch3-4 (closing discrepancy 4): the finite symmetry-restoring counterterm of the gaugino sector at order g^3 and its
bracket with eta^{IB} phibar_I fhat_B, added to the order-g^3 lambdabar-channel output.

1. Defect D = [Delta_BRST . Gamma]_{(c, lambda, lambdabar)} (fincount.py).  The ring routes no momentum through the
   inserted vertex, so its result is a function of the gaugino momenta p0, p1 with p_c = -(p0 + p1).  Found:
   D = D0 p0 + D1 p1 with D0 = D1 exactly, i.e. D = -D0 p_c: a pure (lambda lambdabar dc) structure.
2. Hence s_0 dS_fin = -D is solved by a non-invariant lambda lambdabar V counterterm, dS_fin amplitude G = -B_D with
   s(B_D) = D, s V_mu = i p_c,mu c:  -i B_D (p0 + p1) = D0 p0 + D1 p1  ->  B_D = i D0.
   Check of the action principle on scheme differences: D(P) - D(delta) = s(Gamma_3(P) - Gamma_3(delta)) exactly.
3. Bracket: {dS_fin, eta phibar fhat} = KS eta^{CB} G[(B, L-), (D, j), (E, mu)] in the lambdabar channel.
4. Class: (graphs + bracket) versus the covariant completion of the off-shell order-g^2 output.
Usage: python3 g3fin.py VARIANT -> out/g3fin_<VARIANT>.json"""
import json, pickle, sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import fincount as FC
import g3analyze as GA
import model as MD
import conventions as CV
import analyze as AN

variant = sys.argv[1] if len(sys.argv) > 1 else "A"
raw = pickle.load(open(f"out/fincount_{variant}.pkl", "rb"))
s2 = pickle.load(open(f"out/g3_{variant}_O1_2.pkl", "rb"))["store"]
s3 = pickle.load(open(f"out/g3_{variant}_O1_3.pkl", "rb"))["store"]
MH = np.array([[complex(AN.nsimp(AN.MH[mu, a])) for a in range(2)] for mu in range(4)])


def defect(R):
    Dt = 0
    for nm, res in raw["D"].items():
        Df = FC.amp(res, R, ["C", "D", "E"], 2, 3, 1, "lin")
        if Df is not None:
            Dt = Dt + (-2) * Df
    return Dt                                            # [C, D, E, i, j, leg, mu]


def bracket(G, eta):
    """lambdabar-channel output {(lb monomial, V index): tensor[C, D, E]} of KS eta^{CB} G[B, D, E, L-, j, mu]"""
    sub = MD.KS * G[:, :, :, CV.L_MINUS, :, :]           # [B, D, E, j, mu]
    out = {}
    for j, lbm in ((2, (1, 0)), (3, (0, 1))):
        for a in range(2):
            T = np.einsum("bdem,m->bde", sub[:, :, :, j, :], MH[:, a])
            T = np.einsum("cb,bde->cde", eta, T)
            out[(lbm, a)] = out.get((lbm, a), 0) + T
    return out


def cmp(x, y):
    keys = set(x) | set(y)
    z = 0 * next(iter(y.values()))
    num = sum(np.vdot(np.ravel(y.get(k, z)), np.ravel(x.get(k, z))) for k in keys)
    den = sum(np.vdot(np.ravel(v), np.ravel(v)) for v in y.values())
    r = num / den
    return dict(ratio=[complex(r).real, complex(r).imag],
                residual=max(float(np.abs(x.get(k, z) - r * y.get(k, z)).max()) for k in keys),
                difference_to_prediction=max(float(np.abs(x.get(k, z) - y.get(k, z)).max()) for k in keys),
                scale=max(float(np.abs(v).max()) for v in y.values()))



def main():
    out = {}
    R_all = FC.reps_all()
    for rn, R in R_all.items():
        Dt = defect(R)
        D0, D1, D2 = Dt[..., 0, :], Dt[..., 1, :], Dt[..., 2, :]
        r = dict(defect_max=float(np.abs(Dt).max()), D0_minus_D1=float(np.abs(D0 - D1).max()), D_on_c_leg=float(np.abs(D2).max()))
        G = -1j * D0                                          # dS_fin amplitude (lambda, lambdabar, V) = -B_D, B_D = i D0
        r["dS_fin_lambda_lambdabar_V_max"] = float(np.abs(G).max())
        eta = R.get("eta")
        if eta is None:
            r["class"] = "no invariant eta^{IB} (R contains no adjoint); open-index bracket only"
            out[rn] = r
            print(rn, json.dumps(r), flush=True)
            continue
        con = lambda acc: {k: np.einsum("ab,abcde->cde", eta, v) for k, v in acc.items()}
        pred = con(GA.covariant_prediction_O1(s2, R))
        act = con(GA.actual_O1(s3, R))
        br = bracket(G, eta)
        tot = {k: act.get(k, 0) + br.get(k, 0) for k in set(act) | set(br)}
        r["graphs_vs_completion"] = cmp(act, pred)
        r["bracket_max"] = max(float(np.abs(v).max()) for v in br.values())
        r["graphs_plus_bracket_vs_completion"] = cmp(tot, pred)
        out[rn] = r
        print(rn, json.dumps(r), flush=True)
    json.dump(out, open(f"out/g3fin_{variant}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
