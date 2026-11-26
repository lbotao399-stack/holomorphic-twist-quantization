"""Gram_1 at N = 0 from the one-loop two-point graphs: m_W - m_V for V_0 = tr ZZ, W_0 = tr Z psi (gram1.md section 3).

Method (gram1_graphs.md): at one loop every divergent subgraph of a two-point graph is a one-loop subgraph sitting at one
point (self-energy bubble on a line, triangle or bubble at an operator), and these regions are disjoint.  So for each
graph  G^HK - G^DRED = sum over divergent subgraphs gamma of (local constant c_gamma) x (reduced graph = tree),
with the same, regulator-independent remainder on both sides.  In DRED, Poincare supersymmetry gives m_W = m_V
(<Wbar W> is a derivative of <Vbar V>).  Hence  m_W - m_V (heat kernel) = sum_W c_gamma - sum_V c_gamma.

Local constants from the Schwinger form of a one-loop subgraph with E edges, t_e = lam a_e (a on the simplex):
  heat kernel: every t_e >= eps  <=>  lam >= eps / min(a);  DRED: lam^eps, tensor moments <l_mu l_nu> = g^(d)_mu nu/(2 lam).
  log term  int dlam/lam e^{-lam v}:     HK - DR = N0 log min(a) - N0'        (N0' = d N0/d eps, d = 4 - 2 eps)
  power term int dlam/lam^2 e^{-lam v}:  HK - DR = -C v log min(a) + C' v      (the 1/eps pole is cancelled by I^CT)
  with -log eps <-> 1/eps; the offset of this map multiplies the total log coefficient of each operator, which is 0.
Graphs (planar, Feynman gauge, 10d notation: Z = A_8 + i A_9, psi = PSI.lambda):
  V_0: self-energy on two Z lines; gluon triangle at each operator; quartic scalar bubble at each operator.
  W_0: self-energy on the Z and psi lines; gluon triangle and Yukawa triangle (fermion exchange) at each operator.
  (s-channel Z psi -> psi and ZZ -> A vanish by colour: f^{abc} delta^{ab} = 0.)
Triangle log coefficients are not computed here: they are fixed by D_1(V_0) = D_1(W_0) = 0 (the log coefficients of
each operator sum to zero), and every triangle has the same local constant c_3 (checked below: its divergent
numerator is l_mu l_nu with a symmetric part proportional to delta_mu nu, so C^(d) = (d/4) C).
Units: U = g^2 N/(16 pi^2) = -2u,  u = -g^2 N/(32 pi^2),  L = log(3/2).
Run from this folder: python3 gram1_graphs.py   (writes gram1_graphs.json)
"""
import os, sys, json, itertools, warnings
import numpy as np
warnings.filterwarnings('ignore', message='.*encountered in matmul')   # spurious Accelerate-BLAS warnings on 16x16 complex products
import sympy as sp
from scipy import integrate

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'engine_w2', 'vendor', 'step2', 'twoletter', 'engine_a', 'src.nosync', 'vendor'))
from cliff import s as S_, sb as SB_       # noqa: E402  rho on Sigma* (s) and on Sigma (sb), M = 0..3 spacetime, 4..9 scalars

out = {}
a, eps_d = sp.symbols('a epsilon', positive=True)
log2, log3 = sp.log(2), sp.log(3)
L = sp.Symbol('L', real=True)
to_L = lambda e: sp.nsimplify(sp.expand(sp.expand_log(e, force=True)).subs(sp.log(3), sp.log(2) + L), [sp.log(2)])

# ------------------------------------------------------------------ 1. universal simplex integrals of log min(a)
Lm1 = lambda w: sp.integrate(sp.expand((w + w.subs(a, 1 - a)) * sp.log(a)), (a, 0, sp.Rational(1, 2)))   # int_0^1 w log min(a,1-a)
x1, x2 = sp.symbols('x1 x2', positive=True)
Lm2 = 3 * sp.integrate(sp.integrate(sp.log(x1), (x2, x1, 1 - 2 * x1)), (x1, 0, sp.Rational(1, 3)))     # int_simplex log min, area 1/2
c2 = sp.simplify(Lm1(sp.Integer(1)))                                   # bubble, constant numerator, no DRED term
c2_ferm = sp.simplify(Lm1(a) / sp.integrate(a, (a, 0, 1)))             # fermion self-energy: weight a_b, no DRED term
c3 = sp.simplify((2 * Lm2) + sp.Rational(1, 2))                        # triangle: 2 int log min, DRED C' = -C/2
out['1. local constants'] = {'int_simplex2 log min': str(sp.simplify(Lm2)), 'c_2 = c_ferm': [str(c2), str(c2_ferm)],
                             'c_3 (triangle, incl. DRED -C\'/C = 1/2)': str(c3)}
assert sp.simplify(c2 - c2_ferm) == 0

# ------------------------------------------------------------------ 2. Clifford facts used by the fermion pieces
S = [np.asarray(m) for m in S_]; SB = [np.asarray(m) for m in SB_]
cl = all(np.allclose(SB[M] @ S[N] + SB[N] @ S[M], 2 * (M == N) * np.eye(16)) for M in range(10) for N in range(10))
cl2 = all(np.allclose(S[M] @ SB[N] + S[N] @ SB[M], 2 * (M == N) * np.eye(16)) for M in range(10) for N in range(10))
sym = all(np.allclose(SB[M], SB[M].T) and np.allclose(S[M], S[M].T) for M in range(10))
contr = all(np.allclose(sum(SB[M] @ S[n] @ SB[M] for M in range(10)), -8 * SB[n]) for n in range(4))
trace = all(np.isclose(np.trace(S[m] @ SB[n]), 16 * (m == n)) for m in range(4) for n in range(4))
yuk = all(np.allclose(S[m] @ SB[M] @ S[n] + S[n] @ SB[M] @ S[m], -2 * (m == n) * S[M]) for m in range(4) for n in range(4) for M in range(4, 10))
glu = all(np.allclose(SB[r] @ S[n] + SB[n] @ S[r], 2 * (r == n) * np.eye(16)) for r in range(4) for n in range(4))
out['2. Clifford checks'] = {'sb s + sb s = 2 delta (10d)': cl, 's sb + s sb = 2 delta (10d)': cl2, 's, sb symmetric': sym,
                             'sum_M sb^M s^n sb^M = -8 sb^n': contr, 'tr s^m sb^n = 16 delta': trace,
                             'Yukawa triangle: sym part of s^m sb^M s^n = -delta_mn s^M': yuk,
                             'psi-gluon triangle: sym part of sb^r s^n = delta_rn': glu}
assert all(out['2. Clifford checks'].values())

# ------------------------------------------------------------------ 3. scalar self-energy (momentum space, Feynman gauge)
# Pi = -g^2N I_B - 8 g^2N I_F (effective action (1/2) phi (p^2 + Pi) phi; signs from (1/2)Tr log H_B - (1/2)Tr log K_F)
#   I_B = int (k1 - 2p)^2 / (k1^2 (k1-p)^2)   gauge loop,  I_F = int k1.(k1-p) / (k1^2 (k1-p)^2)   fermion loop (tr s sb = 16)
# Schwinger t1 (k1), t2 (k1 - p): k1 = l + a p, a = t2/lam; v = a(1-a) p^2.  Numerator -> C^(d)/(2 lam)... + N0 p^2:
d = 4 - 2 * eps_d
bub = {'I_B': {'N0': (2 - a) ** 2, 'Cd': d / 2}, 'I_F': {'N0': -a * (1 - a), 'Cd': d / 2}}   # Cd: <l^2> coefficient d/2
v = a * (1 - a)
for k, r in bub.items():
    C = r['Cd'].subs(eps_d, 0); Cp = sp.diff(r['Cd'], eps_d)
    r['A (coefficient of -log eps, per p^2)'] = sp.integrate(r['N0'], (a, 0, 1)) - C * sp.integrate(v, (a, 0, 1))
    r['HK - DR (per p^2)'] = sp.simplify(Lm1(r['N0']) - C * Lm1(v) + Cp * sp.integrate(v, (a, 0, 1)))
Pi_A = -bub['I_B']['A (coefficient of -log eps, per p^2)'] - 8 * bub['I_F']['A (coefficient of -log eps, per p^2)']
Pi_d = sp.simplify(-bub['I_B']['HK - DR (per p^2)'] - 8 * bub['I_F']['HK - DR (per p^2)'])
aZ = -Pi_A                     # relative line correction -Pi/p^2 (units U)
FZ = sp.simplify(-Pi_d)
out['3. scalar self-energy'] = {k: {kk: str(vv) for kk, vv in r.items()} for k, r in bub.items()}
out['3. scalar self-energy'].update({'line: -log eps coefficient a_Z (U)': str(aZ), 'line: HK - DR F_Z (U)': str(FZ)})

# numerical check of the heat-kernel expansion on I_B and I_F (p = 1, factor 1/16pi^2 dropped):
#   int_{t1,t2 >= eps} lam^-2 [C/lam + N0(a)] e^{-lam v}  =  int da { C [m/eps + v log eps + v log v - v log m + (g-1) v]
#                                                               + N0 [-log eps - log v + log m - g] } + o(1)
g = float(sp.EulerGamma)
def hk_numeric(N0f, C, e):
    f = lambda s2, s1: (lambda t1, t2: (lambda lam: (lambda aa: lam ** -2 * (C / lam + N0f(aa)) * np.exp(-lam * aa * (1 - aa))
                                                    * t1 * t2)(t2 / lam))(t1 + t2))(np.exp(s1), np.exp(s2))
    val, err = integrate.dblquad(f, np.log(e), np.log(e) + 60, np.log(e), np.log(e) + 60, epsabs=1e-11, epsrel=1e-11)
    return val
def hk_pred(N0f, C, e):
    m = lambda aa: min(aa, 1 - aa)
    def h(aa):
        vv = aa * (1 - aa)
        return (C * (m(aa) / e + vv * np.log(e) + vv * np.log(vv) - vv * np.log(m(aa)) + (g - 1) * vv)
                + N0f(aa) * (-np.log(e) - np.log(vv) + np.log(m(aa)) - g))
    return integrate.quad(h, 0, 1, points=[0.5], limit=200, epsabs=1e-12)[0]
num = {}
for k, N0f in (('I_B', lambda aa: (2 - aa) ** 2), ('I_F', lambda aa: -aa * (1 - aa))):
    num[k] = {('eps=%g' % e): [hk_numeric(N0f, 2.0, e), hk_pred(N0f, 2.0, e)] for e in (1e-3, 1e-4)}
out['3. scalar self-energy']['numerical HK check [direct, predicted]'] = num
ok_num = all(abs(x - y) < 2e-3 * max(1, abs(y)) * 1 for r in num.values() for x, y in r.values())

# ------------------------------------------------------------------ 4. fermion self-energy
# Sigma = 8 i g^2N int (k_f . sb)/(k_f^2 k_b^2)  (sum_M sb^M s sb^M = -8 sb, all 10 components: no DRED term), <k_f> = a_b p
# relative line correction -Sigma/K: -log eps coefficient -8 int a_b = -4 U; HK - DR = -8 int a_b log min
a_psi = -8 * sp.integrate(a, (a, 0, 1))
F_psi = sp.simplify(-8 * Lm1(a))
out['4. fermion self-energy'] = {'a_psi (U)': str(a_psi), 'F_psi (U)': str(F_psi)}

# ------------------------------------------------------------------ 5. quartic bubble at the operator, colour x flavour exactly
def su_f(N):
    if N == 2:
        f = np.zeros((3, 3, 3))
        for p in itertools.permutations(range(3)):
            f[p] = np.linalg.det(np.eye(3)[list(p)])
        return f
    lam = np.zeros((8, 3, 3), complex)
    lam[0][0, 1] = lam[0][1, 0] = 1; lam[1][0, 1] = -1j; lam[1][1, 0] = 1j; lam[2][0, 0] = 1; lam[2][1, 1] = -1
    lam[3][0, 2] = lam[3][2, 0] = 1; lam[4][0, 2] = -1j; lam[4][2, 0] = 1j; lam[5][1, 2] = lam[5][2, 1] = 1
    lam[6][1, 2] = -1j; lam[6][2, 1] = 1j; lam[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    T = lam / 2
    return np.real(-2j * (np.einsum('aij,bjk,cki->abc', T, T, T) - np.einsum('bij,ajk,cki->abc', T, T, T)))   # f = -2i tr([T,T]T)
def quartic_ratio(N, C):
    """one-loop/tree for <Obar O (-S_4)>, S_4 = (g^2/4) f^{abe} f^{cde} phi^a_M phi^b_N phi^c_M phi^d_N, both ends;
    returned per end and per N, in units g^2 N x (int d^4y P(y)^2 P(x-y)^2 / P(x)^2) = U (-log eps) + ..."""
    f = su_f(N); dim = f.shape[0]
    V = np.einsum('abe,cde->abcd', f, f)                      # colour of legs (1,2,3,4); flavour: legs 1,3 share M, legs 2,4 share N
    I6 = np.eye(6)
    Fl = np.einsum('mp,nq->mnpq', I6, I6)                     # flavour tensor of legs (1,2,3,4)
    tot = 0
    for (i, j) in itertools.permutations(range(4), 2):
        k, l = [x for x in range(4) if x not in (i, j)]
        for (kk, ll) in ((k, l), (l, k)):
            # O = C_IJ phi_I^e phi_J^e on legs (i, j); Obar = conj(C)_KL phi_K^e' phi_L^e' on legs (kk, ll)
            col = np.einsum(V, [0, 1, 2, 3], np.eye(dim), [[0, 1, 2, 3][i], [0, 1, 2, 3][j]],
                            np.eye(dim), [[0, 1, 2, 3][kk], [0, 1, 2, 3][ll]], [])
            fl = np.einsum(Fl, [0, 1, 2, 3], C, [[0, 1, 2, 3][i], [0, 1, 2, 3][j]],
                           np.conj(C), [[0, 1, 2, 3][kk], [0, 1, 2, 3][ll]], [])
            tot += col * fl / 2                               # each unordered pair counted twice by the two orders of (i,j)
    tot *= 2                                                  # ordered (i,j): both orders give the 2 C_IJ symmetric factor
    tree = 2 * np.sum(C * np.conj(C)) * dim
    ratio = -0.25 * tot / tree                                # x g^2 x int P^2 P^2 / P^2
    return ratio / N                                          # int P(y)^2 P(x-y)^2 / P(x)^2 = (1/16pi^2)(-log eps) at EACH end + ...
zz = np.zeros(6, complex); zz[0] = 1; zz[1] = 1j
C20 = np.outer(zz, zz); CK = np.eye(6)
Aq = {}
for N in (2, 3):
    Aq[N] = {'20prime (tr ZZ)': quartic_ratio(N, C20), 'Konishi (tr phi.phi)': quartic_ratio(N, CK)}
A_q = sp.nsimplify(round(Aq[2]['20prime (tr ZZ)'].real, 10))
A_qK = sp.nsimplify(round(Aq[2]['Konishi (tr phi.phi)'].real, 10))
gammaK = -2 * (A_qK - A_q)                                   # Konishi: lines and gluon triangles as for 20' (flavour blind)
out['5. quartic bubble'] = {'per end, units U, N = 2, 3': {N: {k: round(v.real, 10) for k, v in r.items()} for N, r in Aq.items()},
                            'A_q (20prime)': str(A_q), 'gamma_Konishi = -2(A_qK - A_q) (U; must be 12 = 3 g^2N/(4pi^2))': str(gammaK)}

# ------------------------------------------------------------------ 6. assemble
# log relations (D_1 = 0): V: 2 a_Z + 2 (A_gV + A_q) = 0;  W: a_Z + a_psi + 2 (A_gW + A_Y) = 0
A_gV = -aZ - A_q
A_gW_plus_Y = -(aZ + a_psi) / 2
dV = 2 * FZ + 2 * A_gV * c3 + 2 * A_q * c2
dW = FZ + F_psi + 2 * A_gW_plus_Y * c3
U2u = -2                                                      # U = -2u
res = {k: to_L(sp.expand(U2u * val)) for k, val in (('m_V^HK - m_V^DRED', dV), ('m_W^HK - m_W^DRED', dW), ('m_W - m_V', dW - dV))}
target = sp.sympify(json.load(open(os.path.join(HERE, 'gram1_target.json')))['m_W - m_V (th^eta = conj th^xi)'], locals={'L': L})
lc0 = {'a_Z (u)': str(U2u * aZ), 'a_psi (u)': str(U2u * a_psi),
       'engine I^CT log eps [-(dA,dA) + 4(lam,dslash lam)] u, kinetic -1/4 (dA,dA), 1/2 (lam,dslash lam): a_Z = 4u, a_psi = 8u':
       (U2u * aZ == 4 and U2u * a_psi == 8)}
neg = {'c_3 -> c_2 (triangle constant of a bubble)': to_L(U2u * sp.expand((FZ + F_psi + 2 * A_gW_plus_Y * c2) - (2 * FZ + 2 * A_gV * c2 + 2 * A_q * c2))),
       'no DRED evanescent term (c_3 = 2 int log min)': to_L(U2u * sp.expand((FZ + F_psi + 2 * A_gW_plus_Y * (c3 - sp.Rational(1, 2))) - (2 * FZ + 2 * A_gV * (c3 - sp.Rational(1, 2)) + 2 * A_q * c2))),
       'fermion loop sign flipped in Pi': None}
# flipped fermion-loop sign: Pi = -I_B + 8 I_F (then a_Z no longer matches the engine's log counterterm)
aZf = bub['I_B']['A (coefficient of -log eps, per p^2)'] - 8 * bub['I_F']['A (coefficient of -log eps, per p^2)']
FZf = sp.simplify(bub['I_B']['HK - DR (per p^2)'] - 8 * bub['I_F']['HK - DR (per p^2)'])
dVf = 2 * FZf + 2 * (-aZf - A_q) * c3 + 2 * A_q * c2; dWf = FZf + F_psi + 2 * (-(aZf + a_psi) / 2) * c3
neg['fermion loop sign flipped in Pi'] = to_L(U2u * sp.expand(dWf - dVf))
out['6. assembly'] = {'log relations': {'A_gV (U)': str(A_gV), 'A_gW + A_Y (U)': str(A_gW_plus_Y)},
                      'checks against the engine log counterterm': lc0,
                      'results (units u)': {k: str(v) for k, v in res.items()},
                      'target from Q_1, S_1 (gram1_target.json)': str(target),
                      'm_W - m_V == target': sp.simplify(res['m_W - m_V'] - target) == 0,
                      'negative controls (must differ from target)': {k: [str(v), sp.simplify(v - target) != 0] for k, v in neg.items()}}
out['ALL PASS'] = bool(out['6. assembly']['m_W - m_V == target'] and lc0[list(lc0)[-1]] and ok_num
                       and sp.simplify(gammaK - 12) == 0 and all(v[1] for v in out['6. assembly']['negative controls (must differ from target)'].values()))
print(json.dumps(out, indent=1, default=str))
json.dump(out, open(os.path.join(HERE, 'gram1_graphs.json'), 'w'), indent=1, default=str)
