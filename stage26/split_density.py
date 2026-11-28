"""Per-mechanism densities on the fan cell R_1 (barycentric y; y1 = 1 - y2 - y3), twisted-letter form.
Usage: python3 split_density.py  -> stage26/split_density.json"""
import json, sys
import sympy as sp
import dpost as DP, dcompare as DC, analyze as AN, mcompare as MC, density as D

def rho_parts(loader, ext_of, keys_parts, coup_pow=2):
    out = {}
    for part in keys_parts:
        out[part] = 0
    return out

def family_rho(datas, parts_map, mult):
    """datas: list of (data dict, coupling power); returns {part: rho(y)}"""
    res = {}
    for data, cp in datas:
        ext = data["externals"]
        for part in data["results"]:
            pre = DP.prefactors(data, [part])
            for (ck, sig), P in pre.items():
                if P == 0 or ck[1]:
                    continue
                n = sig[0]
                if n != 3 or sp.Poly(P, *DP.al, *DP.be, DP.s_).total_degree() > 0:
                    res.setdefault(part + " (not on R1 pointwise)", 0)
                    continue
                subs = {}
                for leg, (f, _, _) in enumerate(ext):
                    h = AN.bp if leg == 0 else AN.cp
                    if f == "L":
                        lb = AN.lb0 if leg == 0 else AN.lb1
                        v = DC.u if leg == 0 else DC.w
                        subs.update({lb[0]: v * h[0], lb[1]: v * h[1]})
                e = sp.expand(P.subs(subs, simultaneous=True))
                for leg, (f, _, _) in enumerate(ext):
                    if f == "V":
                        kappa, gauge, ok, rest = AN.gauge_to_f(e, leg)
                        e = sp.expand(kappa * (AN.fA if leg == 0 else AN.fB))
                aCD, aDC, a0, b0 = AN.planar_per_N(ck)
                par = [MC.PAR[f] for f, _, _ in ext]
                for coef, order_ in ((aCD, (0, 1)), (aDC, (1, 0))):
                    if coef == 0:
                        continue
                    sign = (-1) ** (par[0] * par[1]) if order_ == (1, 0) else 1
                    site_of = {order_[0]: 1, order_[1]: 2}
                    legunit = {leg: ((1, 0) if site_of[leg] == 1 else (0, 1)) for leg in (0, 1)}
                    xmap = {}
                    for i in range(3):
                        qX = D.node_coords(sig, "X", i)
                        qY = D.node_coords(sig, "Y", i)
                        tX = tuple(sum(qX[j] * legunit[j][k] for j in range(2)) for k in range(2))
                        tY = tuple(sum(qY[j] * legunit[j][k] for j in range(2)) for k in range(2))
                        xmap[DP.xs[i]] = D.y[D.VERT.index((tX, tY))]
                    sub, ee = {}, e
                    for leg in (0, 1):
                        st = site_of[leg]
                        h = AN.bp if leg == 0 else AN.cp
                        Hh = DC.Bm if st == 1 else DC.Cm
                        sub.update({h[0]: Hh[0], h[1]: Hh[1]})
                        f = ext[leg][0]
                        if f == "L":
                            sub[DC.u if leg == 0 else DC.w] = DC.U[st - 1]
                        elif f == "V":
                            sub[AN.fA if leg == 0 else AN.fB] = DC.Fs[st - 1]
                        elif f == "c":
                            ee = ee * DC.Ks[st - 1]
                        elif f == "Sb":
                            ee = ee * MC.PB[st - 1]
                        elif f == "LP":
                            sub[DP.PSI_LEG[leg]] = MC.PS[st - 1]
                    sub.update(xmap)
                    pt = sign * coef * sp.expand(ee.subs(sub, simultaneous=True))
                    if ext[0][0] == ext[1][0]:
                        pt = pt / 2
                    pt = sp.expand(pt * DC.g ** cp * mult)
                    pt = sp.expand(pt.subs({DC.U[0]: sp.I / 2 * DC.cc[0], DC.U[1]: sp.I / 2 * DC.cc[1],
                                            DC.Ks[0]: DC.cc[0], DC.Ks[1]: DC.cc[1]}, simultaneous=True))
                    res[part] = sp.expand(res.get(part, 0) + pt.subs(D.y[0], 1 - D.y[1] - D.y[2]))
    return {k: (sp.factor(v) if v != 0 else 0) for k, v in res.items()}

if __name__ == "__main__":
    out = {}
    gauge = [("f f", "f", "f", 1, ["g2_LV"]), ("f lb0", "f", "lb0", 2, ["g2_LL"]), ("lb0 f", "lb0", "f", 2, ["g2_LL"])]
    for name, X, Y, mult, chans in gauge:
        datas = [(DP.load(X, Y, ch), 2) for ch in chans]
        r = family_rho(datas, None, mult)
        out[name] = {k: str(v) for k, v in r.items()}
        print(name, out[name])
    for key in ["f phib", "phib f", "f Psi", "Psi f", "Psi Psi", "Psi phib", "phib Psi", "f f (matter outputs)"]:
        X, Y, mult, XH, YH, eX, eY, odd, chans, outs = MC.ROWS[key]
        datas = [(MC.load(X, Y, code, coup), 2 if coup == "g2" else 1) for code, coup in chans]
        r = family_rho(datas, None, mult)
        out[key] = {k: str(v) for k, v in r.items()}
        print(key, out[key])
    json.dump(out, open("split_density.json", "w"), indent=1)
