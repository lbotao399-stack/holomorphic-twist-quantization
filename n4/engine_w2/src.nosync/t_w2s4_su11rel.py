"""su(1|1) chain consistency tests with the computed densities (O_su11QS.json, w2_su11QS.apply_op): {Q_0,Q_1} = 0 and {S_0,S_1} = 0
(Gamma(xi,xi) = 0, Gamma(eta,eta) = 0 for the weight-vector supercharges), [D_1,Q_0] = [D_1,S_0] = 0, the tree relation
{Q_0,S_0} - 1/2 (xi,eta) D_0 (letter counting) on every graded cyclic state L <= 5; one-body theta-dependence kept symbolic."""
import json, os
import sympy as sp
import hk2 as H
H.activate('new')
import w2_su11QS as SQ
OUT = os.path.join(H.OUTD, 'w2')
d = json.load(open(os.path.join(OUT, 'O_su11QS.json')))
def parse(dct):
    out = {}
    for k, v in dct.items():
        X, Y, w = eval(k)
        val = sp.sympify(v)
        if val != 0:
            out.setdefault((X, Y), []).append((w, val))
    return out
hQ, hS, hD = parse(d['h_Q']), parse(d['h_S']), parse(d['h_D'])
qx = sp.sympify(d['q_xi'].replace('j', '*I')); se = sp.sympify(d['s_eta n_eta'].replace('j', '*I'))
Ls = sp.Symbol('log3') - sp.Symbol('log2')
c_xi = SQ.thx + Ls - sp.Rational(79, 12); c_eta = SQ.the - 3 * Ls + sp.Rational(3, 2)
Q0 = ({'Z': [('psi', qx)]}, {}, True); S0 = ({'psi': [('Z', se)]}, {}, True)
Q1 = ({'Z': [('psi', -c_xi * qx)]}, hQ, True); S1 = ({'psi': [('Z', -c_eta * se)]}, hS, True)
D1 = ({'Z': [('Z', -8)], 'psi': [('psi', -16)]}, hD, False)
def AB(st, a, b):
    x = SQ.apply_op(st, *a)
    return SQ.apply_op(x, *b) if x else {}
def comb(*terms):
    tot = {}
    for sgn, t in terms:
        for k, v in t.items():
            tot[k] = sp.expand(tot.get(k, 0) + sgn * v)
    return {k: v for k, v in tot.items() if sp.simplify(v) != 0}
res = {}
for L in range(2, 6):
    for M in range(0, L + 1):
        for w in SQ.chain_states(L, M):
            if SQ.is_zero_state(w):
                continue
            st = {w: sp.Integer(1)}
            tag = 'L%d M%d %s' % (L, M, ''.join('p' if x == 'psi' else 'Z' for x in w))
            r = {'{Q0,Q1}': comb((1, AB(st, Q0, Q1)), (1, AB(st, Q1, Q0))),
                 '{S0,S1}': comb((1, AB(st, S0, S1)), (1, AB(st, S1, S0))),
                 '[D1,Q0]': comb((1, AB(st, Q0, D1)), (-1, AB(st, D1, Q0))),
                 '[D1,S0]': comb((1, AB(st, S0, D1)), (-1, AB(st, D1, S0)))}
            res[tag] = {k: ({str(kk): str(vv) for kk, vv in v.items()} if v else 'holds') for k, v in r.items()}
summary = {k: all(res[s][k] == 'holds' for s in res) for k in ('{Q0,Q1}', '{S0,S1}', '[D1,Q0]', '[D1,S0]')}
fails = {s: {k: v for k, v in r.items() if v != 'holds'} for s, r in res.items() if any(v != 'holds' for v in r.values())}
out = {'summary (holds on every state L <= 5)': summary, 'failures': fails}
print(json.dumps(out, indent=1)[:4000])
json.dump(out, open(os.path.join(OUT, 't_w2s4_su11rel.json'), 'w'), indent=1)
