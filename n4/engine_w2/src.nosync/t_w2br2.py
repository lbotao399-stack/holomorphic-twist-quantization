"""gates for the exact two-injection bracket w2br2:
 G1  sym2(k, k) = translation-invariant symbol of w2dens.gpoly (mode model, two modes)
 G2  G translation invariant, F position dependent: canon_bracket = canon(w2dens.brd)
 G3  the failed brd_x case of t_w2brdx.py: {x^nu G, F} (F translation invariant WITH derivatives) = s {F, x^nu G} (exact brd)
 G4  both position dependent: {x^nu G, x^mu F} = s {x^mu F, x^nu G} (graded antisymmetry, two Sym2's)"""
import json, os, time
import numpy as np
import hk2 as H
H.activate('new')
import w2dens as D, w2dfun as DF, w2br2 as B2, w2_KP as KP, w2_ee_mme as EM, w2_run_eng1 as R1, w2_run_eng2 as R2_
SS = [np.asarray(m) for m in H.S1.SS]
t0 = time.time()
e1, e2 = R2_.ETA['P1'], R2_.ETA['M1']
Gp = DF.S_xi(SS[2] @ np.asarray(e1))
Fp = DF.S_xi(SS[1] @ np.asarray(e2))
sG = B2.Sym2(Gp.d[()], 0)
sF = B2.Sym2(Fp.d[()], 0)
print('Sym2 fits %.0f s' % (time.time() - t0), flush=True)
gG = D.gpoly(lambda mm: EM.pf_to_mm(mm, Gp), 0)
gF = D.gpoly(lambda mm: EM.pf_to_mm(mm, Fp), 0)
print('gpolys %.0f s' % (time.time() - t0), flush=True)
out = {}
mx = 0.0
for k in ([1, 2, -1, 1], [0, 1, -2, 3], [2, -1, 0, 1]):
    mx = max(mx, float(np.abs(sG(k, k) - gG(np.array(k))).max()))
out['G1 max |sym2(k,k) - gpoly(k)|'] = mx
R = np.random.default_rng(3)
def rpol(t):
    B = H.E.BASIS[t]
    while True:
        c = R.integers(-2, 3, size=len(B))
        if c.any():
            return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
s00 = KP.sgn(0, 0)
res = {'G2': [0.0, 0.0], 'G3': [0.0, 0.0], 'G4': [0.0, 0.0]}
for (t1, t2) in R1.BOS + R1.FER:
    for kk in range(2):
        u1, u2 = rpol(t1), rpol(t2); p = R1.MOMS[kk]
        # G2
        F1 = Fp.times_x(2)
        a = B2.canon_bracket_pf(lambda m: sG, Gp, F1, t1, u1, t2, u2, p)
        b = np.array(D.canon_vec(D.brd(gG, 0, F1), t1, u1, t2, u2, p))
        res['G2'][0] = max(res['G2'][0], float(np.abs(a - b).max())); res['G2'][1] = max(res['G2'][1], float(np.abs(b).max()))
        # G3: {x^3 G, F} vs s {F, x^3 G}
        G3 = Gp.times_x(3)
        a = B2.canon_bracket_pf(lambda m: sG, G3, Fp, t1, u1, t2, u2, p)
        b = s00 * np.array(D.canon_vec(D.brd(gF, 0, G3), t1, u1, t2, u2, p))
        res['G3'][0] = max(res['G3'][0], float(np.abs(a - b).max())); res['G3'][1] = max(res['G3'][1], float(np.abs(b).max()))
        # G4: {x^3 G, x^1 F} vs s {x^1 F, x^3 G}
        a = B2.canon_bracket_pf(lambda m: sG, G3, Fp.times_x(1), t1, u1, t2, u2, p)
        b = s00 * B2.canon_bracket_pf(lambda m: sF, Fp.times_x(1), G3, t1, u1, t2, u2, p)
        res['G4'][0] = max(res['G4'][0], float(np.abs(a - b).max())); res['G4'][1] = max(res['G4'][1], float(np.abs(b).max()))
    print(t1, t2, {k: '%.2e / %.1f' % tuple(v) for k, v in res.items()}, '%.0f s' % (time.time() - t0), flush=True)
out.update({k: {'max diff': v[0], 'scale': v[1], 'pass': v[0] < 1e-8 * max(1.0, v[1])} for k, v in res.items()})
out['G1 pass'] = out['G1 max |sym2(k,k) - gpoly(k)|'] < 1e-8
out['seconds'] = round(time.time() - t0, 1)
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(H.OUTD, 'w2', 't_w2br2.json'), 'w'), indent=1)
