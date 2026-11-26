"""gates of the density calculus: (a) values = mode model; (b) Q = mode model; (c) Q S(x)|_2 = 0 with position
dependence; (d) {S(xi), S(Delta)} = c S(xi); (e) classical MME for (xi, eta) -> [xi, eta] = c_D Delta + M + R"""
import time, json, numpy as np
import hk2 as H
H.activate('new')
import w2fun as W, w2sym as WS, w2dens as D, w2dfun as DF
SO = H.SO
t0 = time.time()
R = np.random.default_rng(5)
def rpol(t):
    B = H.E.BASIS[t]
    while True:
        c = R.integers(-2, 3, size=len(B))
        if c.any():
            return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
xi = SO.xi_generic('P'); xim = SO.xi_generic('M', coef=(2, -1, 1, 0, 1, 1, -1, 2)); eta = SO.eta_generic('P')
b = np.array([1, -1, 2, 1])
out = {}
# (a) values
S = WS.Sym([1, 2, -1, 1])
pairs = [('Sxi', DF.S_xi(xi), S.from_ga(W.S2xi(S.mm, xi))), ('SP', DF.S_P(b), S.from_ga(W.SP(S.mm, b, 'all'))),
         ('S2pm', DF.S2_pair(xi, xim), S.from_ga(W.S2pair(S.mm, xi, xim)))]
LT = ['AV', 'AW', 'AsV', 'AsW', 'lamP', 'lamM', 'lamsP', 'lamsM', 'c', 'cs', 'cb', 'cbs']
mx = {}
for nm, F, C in pairs:
    m = 0
    for t1 in LT:
        for t2 in LT:
            u1, u2 = rpol(t1), rpol(t2)
            v1 = D.canon(F, t1, u1, t2, u2, [1, 2, -1, 1])[0]
            v2 = WS.Sym.value(C, t1, u1, t2, u2)
            m = max(m, abs(v1 - v2))
    mx[nm] = m
out['(a) density value - mode model (max over all leg-type pairs)'] = mx
print(out, round(time.time() - t0, 1), flush=True)
# (b) Q
qp = D.qpoly()
print('qpoly', round(time.time() - t0, 1), flush=True)
m = 0
F = DF.S2_pair(xi, xim); C = S.Q(S.from_ga(W.S2pair(S.mm, xi, xim)))
QF = D.Qd(F, qp)
for t1 in LT:
    for t2 in LT:
        u1, u2 = rpol(t1), rpol(t2)
        m = max(m, abs(D.canon(QF, t1, u1, t2, u2, [1, 2, -1, 1])[0] - WS.Sym.value(C, t1, u1, t2, u2)))
out['(b) Q S2 density - mode model'] = m
print(out['(b) Q S2 density - mode model'], flush=True)
# (c) closedness of the generators, position dependence included
gens = {'eta': DF.S_eta(eta), 'Delta': DF.S_Delta(), 'M': DF.S_M(np.array([[0, 1, -2, 1], [-1, 0, 1, 2], [2, -1, 0, -1], [-1, -2, 1, 0]])),
        'K': DF.S_K(b), 'R': DF.S_R(np.array([[0, 1, 0, 0, 0, 0], [-1, 0, 0, 0, 2, 0], [0, 0, 0, 0, 0, -1], [0, 0, 0, 0, 1, 0], [0, -2, 0, -1, 0, 0], [0, 0, 1, 0, 0, 0]])),
        'xi': DF.S_xi(xi), 'P': DF.S_P(b)}
cl = {}
for nm, F in gens.items():
    QF = D.Qd(F, qp)
    m = 0; mF = 0
    for t1 in LT:
        for t2 in LT:
            u1, u2 = rpol(t1), rpol(t2)
            p = R.integers(-2, 3, size=4)
            cv = D.canon_vec(QF, t1, u1, t2, u2, p)
            m = max(m, max(abs(z) for z in cv))
            mF = max(mF, max(abs(z) for z in D.canon_vec(F, t1, u1, t2, u2, p)))
    cl[nm] = {'max |canon(Q S)|': m, 'max |canon(S)|': mF}
    print(nm, cl[nm], round(time.time() - t0, 1), flush=True)
out['(c) Q S_2(x) = 0'] = cl
json.dump({k: str(v) for k, v in out.items()}, open('../out.nosync/w2/t_w2dens.json', 'w'), indent=1)
print('done', round(time.time() - t0, 1))
