"""gate for w2s4_lin: a planted Q(i) system with known conditions (theta0 - theta1 = 2 + i, theta2 = 0), one consistent rhs,
one inconsistent rhs; ranks, consistency, reconstructed conditions, second prime."""
import json, os
from fractions import Fraction
import numpy as np
import w2s4_lin as L4
R = np.random.default_rng(1)
def rz():
    return (Fraction(int(R.integers(-3, 4)), int(R.integers(1, 4))), Fraction(int(R.integers(-3, 4)), int(R.integers(1, 3))))
def cm(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def ca(a, b):
    return (a[0] + b[0], a[1] + b[1])
m, ne = 40, 20
M = [[rz() for _ in range(ne)] for _ in range(m)]
v = [rz() for _ in range(m)]; w = [rz() for _ in range(m)]; u = [rz() for _ in range(m)]
C = [[rz() for _ in range(3)] for _ in range(ne)]
d = [rz() for _ in range(ne)]
Z = (Fraction(0), Fraction(0))
def Mx(x):
    out = []
    for i in range(m):
        s = Z
        for j in range(ne):
            s = ca(s, cm(M[i][j], x[j]))
        out.append(s)
    return out
T = []
for k, extra in enumerate([(v, 1), (v, -1), (w, 1)]):
    col = Mx([C[j][k] for j in range(ne)])
    vec, sg = extra
    T.append([ca(col[i], (sg * vec[i][0], sg * vec[i][1])) for i in range(m)])
rows = [M[i] + [T[k][i] for k in range(3)] for i in range(m)]
two_plus_i = (Fraction(2), Fraction(1))
rhs1 = [ca(x, cm(two_plus_i, v[i])) for i, x in enumerate(Mx(d))]
rhs2 = u
sol = L4.solve(rows, [rhs1, rhs2], ne, ['th0', 'th1', 'th2'])
pr = L4.pretty(sol['conditions'], ['ok', 'bad'])
out = {'rank': sol['rank'], 'rank_aux': sol['rank_aux'], 'consistent': sol['consistent'], 'conditions': pr,
       'embeddings agree': sol['embeddings agree'], 'second prime agrees': sol['second prime agrees'],
       'conditions reproduced at the second prime': sol.get('conditions reproduced at the second prime')}
exp = ['1 th0 + -1 th1 = {\'ok\': \'(2+1i)\'}', '1 th2 = 0']
out['pass'] = (sol['rank_aux'] == ne and sol['consistent'] == [True, False] and pr == exp and sol['embeddings agree']
               and sol['second prime agrees'] and out['conditions reproduced at the second prime'])
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.expanduser('~/N4_BV_HK2/engine_a/out.nosync/w2/t_w2s4_lin.json'), 'w'), indent=1)
