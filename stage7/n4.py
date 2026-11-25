"""N=4 super Yang-Mills written as N=1: vector multiplet plus three adjoint
chiral multiplets with superpotential tr Phi_1[Phi_2,Phi_3], twisted at
xi = (1,0).  Every interaction coefficient is solved from the master equation."""
import sys, os
OUT7 = os.path.dirname(os.path.abspath(__file__))
for sub in ("stage1", "stage2", "stage3", "stage4"):
    sys.path.insert(0, os.path.join(OUT7, "..", sub))
from sym import *
from setup3 import split_data, at as at3, neg, full

NF4, N4 = 36, 72
PARF4 = PAR_F + [0, 1, 1, 0, 0, 1, 1, 0] * 3
PAR4 = PARF4 + [1 - p for p in PARF4]
CH = dict(phi=0, psi=1, F=3, phib=4, psib=5, Fb=7)
EPS3 = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}


def build(md):
    S = md.S
    f_ = md.field
    tr = lambda A: trace(S, A)
    add = S.add
    V = [f_(mu) for mu in range(4)]
    lam, lamb, D, c = [f_(4), f_(5)], [f_(6), f_(7)], f_(8), f_(9)
    S2v, Tv, Tq, Psi = structures(md, NF4)

    def mult(i):
        b = 12 + 8 * i
        m = dict(phi=f_(b), psi=[f_(b + 1), f_(b + 2)], F=f_(b + 3), phib=f_(b + 4), psib=[f_(b + 5), f_(b + 6)], Fb=f_(b + 7))
        m.update(phis=f_(NF4 + b), psis=[f_(NF4 + b + 1), f_(NF4 + b + 2)], Fs=f_(NF4 + b + 3),
                 phibs=f_(NF4 + b + 4), psibs=[f_(NF4 + b + 5), f_(NF4 + b + 6)], Fbs=f_(NF4 + b + 7))
        return m
    M = [mult(i) for i in range(3)]
    sbxi = lambda mu, a: SIGB[mu][a][0]                       # (sigmabar^mu xi)_a for xi = (1,0)
    xe = [sum((XI[a] * EPS[a][b] for a in range(2)), gq(0)) for b in range(2)]     # (xi^T eps)_b

    # ---- free chiral actions (stage-1 coefficients)
    S2c = {}
    for m in M:
        for mu in range(4):
            S2c = add(S2c, tr(m["phib"].d(mu) * m["phi"].d(mu)))
            for a in range(2):
                for b in range(2):
                    for cc in range(2):
                        co = II * EPS[a][b] * SIGB[mu][b][cc]
                        if co:
                            S2c = add(S2c, tr(co * (m["psib"][a] * m["psi"][cc].d(mu))))
                if sbxi(mu, a):
                    S2c = add(S2c, tr((II * sbxi(mu, a)) * (m["psibs"][a] * m["phib"].d(mu))))
                    for b in range(2):
                        if EPS[a][b]:
                            S2c = add(S2c, tr((-II * sbxi(mu, a) * EPS[a][b]) * (m["Fbs"] * m["psib"][b].d(mu))))
        S2c = add(S2c, tr(m["Fb"] * m["F"]))
        S2c = add(S2c, tr(m["phis"] * lin(xe, m["psi"])))
        for a in range(2):
            if XI[a]:
                S2c = add(S2c, tr(XI[a] * (m["psis"][a] * m["F"])))

    # ---- matter-gauge cubic structures, summed over the three flavours
    G = {}
    def acc(name, pol):
        G[name] = add(G.get(name, {}), pol)
    for m in M:
        for mu in range(4):
            acc("dphib [V,phi]", tr(m["phib"].d(mu) * comm(V[mu], m["phi"])))
            acc("[V,phib] dphi", tr(comm(V[mu], m["phib"]) * m["phi"].d(mu)))
            for a in range(2):
                for b in range(2):
                    for cc in range(2):
                        co = II * EPS[a][b] * SIGB[mu][b][cc]
                        if co:
                            acc("psib sigb [V,psi]", tr(co * (m["psib"][a] * comm(V[mu], m["psi"][cc]))))
                if sbxi(mu, a):
                    acc("psib+ (sigb xi) [V,phib]", tr(sbxi(mu, a) * (m["psibs"][a] * comm(V[mu], m["phib"]))))
                    for b in range(2):
                        if EPS[a][b]:
                            acc("Fb+ (sigb xi) eps [V,psib]", tr((sbxi(mu, a) * EPS[a][b]) * (m["Fbs"] * comm(V[mu], m["psib"][b]))))
        acc("phi+ [phi,c]", tr(m["phis"] * comm(m["phi"], c)))
        acc("psi+ [psi,c]", add(*[tr(m["psis"][a] * comm(m["psi"][a], c)) for a in range(2)]))
        acc("F+ [F,c]", tr(m["Fs"] * comm(m["F"], c)))
        acc("phib+ [phib,c]", tr(m["phibs"] * comm(m["phib"], c)))
        acc("psib+ [psib,c]", add(*[tr(m["psibs"][a] * comm(m["psib"][a], c)) for a in range(2)]))
        acc("Fb+ [Fb,c]", tr(m["Fbs"] * comm(m["Fb"], c)))
        acc("Fb+ [xi lam, phib]", tr(m["Fbs"] * comm(lin(xe, lam), m["phib"])))
        for a in range(2):
            for b in range(2):
                if EPS[a][b]:
                    acc("phib [lam,psi]", tr(EPS[a][b] * (m["phib"] * comm(lam[a], m["psi"][b]))))
                    acc("phi [lamb,psib]", tr(EPS[a][b] * (m["phi"] * comm(lamb[a], m["psib"][b]))))
        acc("D [phib,phi]", tr(D * comm(m["phib"], m["phi"])))

    # ---- superpotential structures
    U = {"F phi phi": {}, "phi psi psi": {}, "Fb phib phib": {}, "phib psib psib": {}}
    for (i, j, k), sg in EPS3.items():
        U["F phi phi"] = add(U["F phi phi"], tr(sg * (M[i]["F"] * (M[j]["phi"] * M[k]["phi"]))))
        U["Fb phib phib"] = add(U["Fb phib phib"], tr(sg * (M[i]["Fb"] * (M[j]["phib"] * M[k]["phib"]))))
        for a in range(2):
            for b in range(2):
                if EPS[a][b]:
                    U["phi psi psi"] = add(U["phi psi psi"], tr((sg * EPS[a][b]) * (M[i]["phi"] * (M[j]["psi"][a] * M[k]["psi"][b]))))
                    U["phib psib psib"] = add(U["phib psib psib"], tr((sg * EPS[a][b]) * (M[i]["phib"] * (M[j]["psib"][a] * M[k]["psib"][b]))))
    return dict(S2=add(S2v, S2c), Tv=Tv, Tq=Tq, Psi=Psi, G=G, U=U)


# ---- combined index maps and lifts of the stage-1 splitting data
def blocks():
    """(model name, combined indices of its 2*nf coordinates in stage-1 order)"""
    out = [("vector", list(range(12)) + [NF4 + I_ for I_ in range(12)])]
    for i in range(3):
        b = 12 + 8 * i
        out.append(("chiral", [b + J for J in range(8)] + [NF4 + b + J for J in range(8)]))
    return out


def lift4(dsplit, key, md, only=None):
    T = {}
    for mm in md.modes:
        if only is not None and mm not in only:
            continue
        base = md.idx[mm] * N4
        for name, idxs in blocks():
            for j, col in at3(dsplit[name][key], mm).items():
                if col:
                    T[base + idxs[j]] = {base + idxs[i]: cf for i, cf in col.items()}
    return T
