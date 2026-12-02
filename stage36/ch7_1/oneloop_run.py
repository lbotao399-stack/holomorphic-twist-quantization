#!/usr/bin/env python3
r"""Stage 36 / ch7_1 -- run the one-loop transport u_{1,t} from graphs on BPS pairs (oneloop_u1.py) and check
  (k1) Wick form of the cut = engine antibracket cut, one sign per cut line;
  (k3) d_t Theta_t = Q u_{1,t} x - u_{1,t} (Q x)  on the two-site outputs (exact, t symbolic),
where Theta_t = s_{1,t}(X Y) (cut triangles), u_{1,t}(X Y) = -sum_m sigma_m [ sum_{m' != m} W(K on m, P' on m')
+ W(R on m) ], and Q x = (Q X) Y + (-1)^{|X|} X (Q Y) is fed to the same engine as a non-BPS input.
Usage: python3 oneloop_run.py <fam> <X> <Y>   -> out/u1_<fam>_<X>_<Y>.json
"""
import sys, json, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import oneloop_u1 as U
from oneloop_u1 import *          # noqa


def lc_letter(name, k):
    return bps_letter(name, k)[0]


def theta_and_u(E, Xlc, Ylc, sig=None):
    """Theta (engine cut graphs) and the two u-parts; returns dict"""
    out = {"Theta": {}, "uPp": {}, "uR": {}, "k1": {}}
    sig = dict(sig or {})
    for m in (1, 2, 3):
        eng = E.pair_kinds(Xlc, Ylc, m, None, mode="e")
        kinds = {l: ("K" if l == m else "P") for l in (1, 2, 3)}
        wk = E.pair_kinds(Xlc, Ylc, m, kinds, mode="w")
        # calibrate sigma_m:  engine = sigma_m * wick
        keys = set(eng) | set(wk)
        ratios = set()
        for kk in keys:
            a, b = eng.get(kk, Poly()), wk.get(kk, Poly())
            if (a - b).iszero():
                ratios.add(1)
            elif (a + b).iszero():
                ratios.add(-1)
            else:
                ratios.add(None)
        out["k1"][m] = sorted(str(r) for r in ratios)
        if m not in sig:
            sig[m] = 1 if ratios == {1} else (-1 if ratios == {-1} else None)
        # Theta
        out["Theta"] = ts_add(out["Theta"], two_site(eng, lambda n, m=m: integrate(n, m)))
        # P' marks
        for mk in (1, 2, 3):
            if mk == m:
                continue
            kinds = {l: ("K" if l == m else ("Pp" if l == mk else "P")) for l in (1, 2, 3)}
            res = E.pair_kinds(Xlc, Ylc, m, kinds, mode="w")
            A = two_site(res, lambda n, m=m, mk=mk: integrate_marked(n, m, mk))
            out["uPp"] = ts_add(out["uPp"], A, -(sig[m] or 0))
        # R cut
        kinds = {l: ("dG" if l == m else "P") for l in (1, 2, 3)}
        res = E.pair_kinds(Xlc, Ylc, m, kinds, mode="w")
        A = two_site(res, lambda n, m=m: integrate_marked(n, m, m))
        out["uR"] = ts_add(out["uR"], A, -(sig[m] or 0))
    out["sigma"] = sig
    return out


def qlc(Alc, k, ):
    """Q applied to a letter LC at momentum k"""
    out = {}
    for L, c in Alc.items():
        for L2, c2 in QOP(L, k).items():
            out = lc_add(out, {L2: c * c2})
    return out


def run(fam, X, Y):
    t0 = time.time()
    E = MarkedEngine(fam)
    Xlc, Ylc = lc_letter(X, vneg(K1)), lc_letter(Y, K3)
    base = theta_and_u(E, Xlc, Ylc)
    sig = base["sigma"]
    Theta, uPp, uR = base["Theta"], base["uPp"], base["uR"]
    # u_1 on Q x:  (Q X) Y  and  (-1)^{|X|} X (Q Y)
    QX, QY = qlc(Xlc, vneg(K1)), qlc(Ylc, K3)
    sx = -1 if par(next(iter(Xlc))) else 1
    a = theta_and_u(E, QX, Ylc, sig) if QX else {"uPp": {}, "uR": {}, "Theta": {}}
    b = theta_and_u(E, Xlc, QY, sig) if QY else {"uPp": {}, "uR": {}, "Theta": {}}
    uQx_Pp = ts_add(a["uPp"], b["uPp"], sx)
    uQx_R = ts_add(a["uR"], b["uR"], sx)
    dTheta = s_derivative(Theta)
    res = {"fam": fam, "pair": [X, Y], "sigma_m": sig, "k1 ratios": base["k1"],
           "Theta degree in t": max((e[12] for tr in Theta.values() for P in tr for e in P), default=0)}
    # test d_t Theta = Q2site(cP uPp + cR uR) - (cP uQx_Pp + cR uQx_R) for the four sign choices
    for cP in (1, -1):
        for cR in (1, -1):
            u = ts_add(ts_add({}, uPp, cP), uR, cR)
            uq = ts_add(ts_add({}, uQx_Pp, cP), uQx_R, cR)
            rhs = ts_add(Q2site(u), uq, -1)
            diff = ts_add(dTheta, rhs, -1)
            rhs0 = Q2site(u)
            res[f"cP={cP} cR={cR}: d_t Theta = Q u - u Q (exact)"] = ts_iszero(diff)
            res[f"cP={cP} cR={cR}: d_t Theta = Q u (output side only)"] = ts_iszero(ts_add(dTheta, rhs0, -1))
    res["u_Pp"] = ts_pretty(uPp)
    res["u_R"] = ts_pretty(uR)
    res["u(Qx) zero"] = ts_iszero(uQx_Pp) and ts_iszero(uQx_R)
    res["dTheta"] = ts_pretty(dTheta)
    res["seconds"] = round(time.time() - t0, 1)
    INT.save()
    return res, (Theta, uPp, uR, uQx_Pp, uQx_R)


if __name__ == "__main__":
    fam, X, Y = sys.argv[1], sys.argv[2], sys.argv[3]
    res, _ = run(fam, X, Y)
    (OUT / f"u1_{fam}_{X}_{Y}.json").write_text(json.dumps(res, indent=1, default=str))
    print(json.dumps({k: v for k, v in res.items() if not k.startswith("u_") and k != "dTheta"}, indent=1))
