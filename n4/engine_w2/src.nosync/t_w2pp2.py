"""tree-only: are the lambda-sector parts of {S^V(xi1),S(xi2)} and {S(xi1),S^V(xi2)} Q-exact (generic (lam*,lam*) psi)?"""
import numpy as np
import hk2 as H
H.activate('new')
import w2fun as W, w2sym as WS, w2_pairs as WP, w2_run_eng1 as R1, w2lin as WL
XI = R1.XI
R = np.random.default_rng(3)
def rpol(t):
    B = H.E.BASIS[t]
    while True:
        c = R.integers(-2, 3, size=len(B))
        if c.any():
            return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
for nm, (x1, x2) in (('pp', (XI['P1'], XI['P2'])), ('pm', (XI['P1'], XI['M1']))):
    rows_t = {}
    cols = None
    allrows = []
    for p in R1.MOMS:
        S = WS.Sym(p)
        known, theta = WP.columns_oddodd(S, x1, x2, with_P=False)
        psis = [F for n_, F in WP.psi_generic(S.mm, 'even5') if n_.startswith('ls')]
        Qpsi = [S.Q(S.from_ga(F)) for F in psis]
        for (t1, t2) in (('lamP', 'lamsP'), ('lamP', 'lamsM'), ('lamM', 'lamsP'), ('lamM', 'lamsM')):
            for _ in range(12):
                u1, u2 = rpol(t1), rpol(t2)
                tv = [WS.cround(WS.Sym.value(C, t1, u1, t2, u2)) for _, C in theta]
                kv = WS.cround(WS.Sym.value(known[0][1], t1, u1, t2, u2))
                qv = [WS.cround(WS.Sym.value(C, t1, u1, t2, u2)) for C in Qpsi]
                allrows.append((tv, kv, qv))
    # real system: aux psi (complex), theta (complex) ; rhs: known column (as a test of its exactness)
    rows, rhs = [], []
    for tv, kv, qv in allrows:
        for part in (0, 1):
            row = []
            for (qr, qi) in qv:
                row += ([-qr, qi] if part == 0 else [-qi, -qr])
            for (tr, ti) in tv:
                row += ([tr, -ti] if part == 0 else [ti, tr])
            rows.append(row); rhs.append(-(kv[part]))
    names = []
    for n_, _ in theta:
        names += [n_ + '.re', n_ + '.im']
    res = WL.solve_conditions(rows, [rhs], 2 * len(Qpsi), names)
    print(nm, 'rows', len(rows), 'aux', 2 * len(Qpsi), 'rank aux', res['rank_aux'], 'rank', res['rank'], 'consistent', res['consistent'])
    for c, rh in res['conditions']:
        print('   ', {k: str(v) for k, v in c.items()}, '=', [str(x) for x in rh])
