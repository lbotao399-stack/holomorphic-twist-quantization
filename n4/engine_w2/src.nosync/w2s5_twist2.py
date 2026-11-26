"""Lane W2 session 5, item (c), continued: zero and first displacement jet of the b gamma channel [BK (3.68)] with general derivative-letter
targets (the closed representative of the zero-derivative class of X, multiplied by (2i)^r y_{-a_1}..y_{-a_r}).  Entries stored in
S5_twist_entries.json with the naming of w2s5_twist.py (channels 'bgcg': outputs (c, gamma_(0)), 'bggc': outputs (gamma_(0), c)).
usage: python3 w2s5_twist2.py"""
import os, sys, json
import sympy as sp
import hk2 as H
H.activate('new')
import w2s5_twist as TW
D, S = TW.D, TW.S
OUTW = TW.OUTW
SEC0 = {'c': (S.wt5(), 1), 'g0': (D.GCH[0], 2), 'g2': (D.GCH[2], 2), 'b0': (D.BCH[0], 3), 'b': (D.CHI_b, 4)}


def sec_X(X, dlist):
    chi0, t0 = SEC0[X]
    R = S.cohomology(chi0, t0)
    Z = R['Z']
    assert len(Z) >= 1
    # representative: the first closed vector not in the image (dim H = 1 in these sectors)
    Bm = sp.Matrix.hstack(*R['Bim']) if R['Bim'] else None
    rep = None
    for z in Z:
        if Bm is None or sp.Matrix.hstack(Bm, z).rank() > Bm.rank():
            rep = z; break
    chi = chi0
    for d in dlist:
        chi = D.vsum(chi, S.wt5(d))
    add = tuple(TW.NEG(d) for d in dlist)
    tgt = {}
    for b, cf in zip(R['B0'], list(rep)):
        if cf == 0:
            continue
        m = tuple(sorted(tuple(b[1]) + add, key=S.YV.index))
        tgt[S.name((b[0], m))] = sp.nsimplify(cf) * (2 * sp.I) ** len(dlist)
    return (chi, t0 + 2 * len(dlist), tgt)


def specs(which='bg'):
    sp_ = []
    LX, LY = (D.L_b(), D.L_gamma(0)) if which == 'bg' else (D.L_beta(0), D.L_beta(1))
    chans = (('bgcg', 'c', 'g0'), ('bggc', 'g0', 'c')) if which == 'bg' else (('bbcg', 'c', 'g2'), ('bbgc', 'g2', 'c'))
    for (dU, dV) in ((D.D1, D.D2), (D.D2, D.D1)):
        tag = 'd1d2' if dU == D.D1 else 'd2d1'
        for ch, U, V in chans:
            sp_.append(('%s_%s' % (ch, tag), LX, LY, sec_X(U, [dU]), sec_X(V, [dV])))
            for k, kt in ((D.D1, 'k1'),):
                for on, LXd, LYd in (('X', TW.with_d(LX, [k]), LY), ('Y', LX, TW.with_d(LY, [k]))):
                    sp_.append(('%s_d%s_%s_%s_outU' % (ch, on, kt, tag), LXd, LYd, sec_X(U, [dU, k]), sec_X(V, [dV])))
                    sp_.append(('%s_d%s_%s_%s_outV' % (ch, on, kt, tag), LXd, LYd, sec_X(U, [dU]), sec_X(V, [dV, k])))
    return sp_


if __name__ == '__main__':
    fn = os.path.join(OUTW, 'S5_twist_entries.json')
    done = json.load(open(fn)) if os.path.exists(fn) else {}
    for nm, La, Lb, sU, sV in specs(sys.argv[1] if len(sys.argv) > 1 else 'bg'):
        if nm in done:
            continue
        done[nm] = TW.run_spec(nm, La, Lb, sU, sV)
        json.dump(done, open(fn, 'w'), indent=1, default=str)
