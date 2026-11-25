"""Stage 11: conventions, and the class of the direct result in the physical complex.

Part 1  Sign conventions of the one-loop defect in the engine of stages 6 and 11:
        (a) the explicit bracket used for the vertices is the bracket derived from the BV Laplacian,
            Delta(FG) = (Delta F) G + (-1)^F F Delta G + (-1)^F {F, G};
        (b) the free differential on coordinates (the matrix M) is {S_2, .};
        (c) [Q, d_P] = q^2 Delta_0 for the propagator contraction d_P = -(1/2)[d_G, Delta_0]_+ .
        With (a)-(c) the defect of I + eta O is  Q + {I,.} + hbar(one loop)  applied to eta O, and
        for an odd source it equals  - eta (Q_0 + hbar Q_1) O.
Part 2  The source: in the solved couplings of stage 6 the background gaugino lam_2 multiplies
        -i phib (psi_1 + Fb^+).  The Konishi operator is the operator sourced by the gaugino of the
        flavour vector multiplet, in its closed form.
Part 3  The class.  With W_1 = i(V_3 + i V_4), W_2 = i(V_1 - i V_2) (the holomorphic components of
        the gauge field, D W_1 = v_1 c - 2i lamb_2, D W_2 = v_2 c + 2i lamb_1), exactly

            defect = - eta * (2/16pi^2) eps^{ab} lamb_a lamb_b  +  D( eta * (i/16pi^2) W_a lamb_a ),

        polarised on the two legs.  So  Q_1(phib psi_1) = (1/8pi^2) eps lamb lamb + D(...).
"""
import sys, os, json, pickle, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stage6"))
from matter import *
from setup3 import split_data, mode_space, lift, wv, at as at3, w1, w2, v1, v2
import konishi_direct as KD

log = {}
MOM = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7))
negm = lambda mm: tuple(-x for x in mm)

# ------------------------------------------------------------------ Part 1
d = split_data("chiral")
S2m, idx = mode_space(d, [MOM, negm(MOM)])
n = d["n"]
# (a) explicit bracket = bracket derived from the Laplacian, on linear and bilinear test functions
par = S2m.par + [1, 0]                                   # two spectators: one odd, one even
SS = Space(par, S2m.pairs)
D0 = SS.laplacian(1)
brD = SS.bracket(D0)
ok_a, count = True, 0
spect = [None, 2 * n, 2 * n + 1]
for g1 in range(2 * n):
    for g2 in range(2 * n):
        for s1 in spect:
            for s2 in spect:
                F = {(g1,): gq(1)} if s1 is None else SS.mul({(g1,): gq(1)}, {(s1,): gq(1)})
                G = {(g2,): gq(1)} if s2 is None else SS.mul({(s2,): gq(1)}, {(g2,): gq(1)})
                if not F or not G:
                    continue
                ok_a = ok_a and not SS.sub(bracket(SS, F, G), brD(F, G))
                count += 1
log["(a) explicit bracket = bracket derived from Delta"] = [bool(ok_a), f"{count} pairs of test functions"]

# (b) M = {S_2, .}: the free action as an engine polynomial, then its bracket with each coordinate
sym_c = symbolic("chiral")
S2 = {}
mdl, pos, sub = free_action(sym_c, MOM, idx, (1, 0))
for (i, j), cf in mdl.S.items():
    cv = sp.nsimplify(sp.sympify(cf).subs(sub))
    if cv == 0:
        continue
    a, b_ = pos[i], pos[j]
    if a == b_:
        mono, s = (a, a), 1
    else:
        s, mono = S2m.mmul((a,), (b_,))
    S2[mono] = S2.get(mono, gq(0)) + gq(sp.expand(cv)) * s
S2 = S2m.clean(S2)
Mcols = lift(d, "M", [MOM, negm(MOM)], idx)
ok_b = True
for g in range(2 * n):
    img = bracket(S2m, S2, {(g,): gq(1)})
    want = {(j,): cf for j, cf in Mcols.get(g, {}).items()}
    ok_b = ok_b and not S2m.sub(img, want)
log["(b) the matrix M of the free differential equals {S_2, .} on every coordinate"] = bool(ok_b)

# (c) [Q, d_P] = q^2 Delta_0 on all monomials of degree two
Q = S2m.derivation(Mcols, 1)
DG = S2m.derivation(lift(d, "G0", [MOM, negm(MOM)], idx), 1)
L0 = S2m.laplacian(1)
dP = lambda p: S2m.scale(Fr(-1, 2), S2m.add(DG(L0(p)), L0(DG(p))))
q2 = sum(x * x for x in MOM)
ok_c = True
for mono in S2m.monomials(2):
    p = {mono: gq(1)}
    ok_c = ok_c and not S2m.sub(S2m.sub(Q(dP(p)), dP(Q(p))), S2m.scale(q2, L0(p)))
log["(c) [Q, d_P] = q^2 Delta_0 in the physical gauge, all monomials of degree <= 2"] = bool(ok_c)

# ------------------------------------------------------------------ Part 2
names, ns = solve_couplings()
x = ns[0]
nrm = gq(1) / x[names.index("psib sigb V psi")]
coup = {k: v * nrm for k, v in zip(names, x)}
T = structures()
par4 = MPAR * 2 + [1, 1]                                  # two matter modes, then lam_2 and eta
S4 = Space(par4, [])
LAM2, ETA4 = 2 * NM, 2 * NM + 1
one = gq(1)
k_out, k_in, p_bg = (gq(0),) * 4, (gq(0),) * 4, (gq(0),) * 4     # no derivatives in these couplings
lam_coupling = {}
for name in ("phib lam psi", "Fb+ (xi lam) phib"):
    v = vertex(S4, T[name], NM, 0, k_out, k_in, {6: LAM2}, p_bg, one)
    lam_coupling = S4.add(lam_coupling, S4.scale(coup[name], v))
op = {}
for name in KD.OPS:
    op = S4.add(op, vertex(S4, KD.OPS[name], NM, 0, k_out, k_in, {10: LAM2}, p_bg, one))
ratio = None
if set(lam_coupling) == set(op):
    rs = {repr(lam_coupling[m_] / op[m_]) for m_ in op}
    ratio = rs.pop() if len(rs) == 1 else None
log["the background gaugino lam_2 couples to (ratio) x phib (psi_1 + Fb^+)"] = ratio

# ------------------------------------------------------------------ Part 3
# background space: eta ; (c, lamb1, lamb2, V1..V4) on the leg B ; the same on the leg C
E, cB, l1B, l2B, VB, cC, l1C, l2C, VC = 0, 1, 2, 3, 4, 8, 9, 10, 11
Sb = Space([1] + [1, 1, 1, 0, 0, 0, 0] * 2, [])
sym_v = symbolic("vector")
Mv = sym_v["Mbv"] + sym_v["Ms"]                           # D(z^I) = sum_J z^J Mv[J, I];  V: 0..3, lamb: 6,7, c: 9
cols, Dshow = {}, {}
for leg, blk, (c_, l1_, l2_, V_) in (("B", 1, (cB, l1B, l2B, VB)), ("C", 2, (cC, l1C, l2C, VC))):
    subp = {QS[i]: KD.SV[blk][i] for i in range(4)}
    for mu in range(4):
        col = {}
        for row, g in ((9, c_), (6, l1_), (7, l2_)):
            e = sp.expand(Mv[row, mu].subs(subp))
            if e != 0:
                col[g] = from_sym(e)
        cols[V_ + mu] = col
        for row in range(Mv.shape[0]):
            assert row in (6, 7, 9) or sp.expand(Mv[row, mu]) == 0
Dbg = Sb.derivation(cols, 1)
P = lambda c_: Poly.const(c_)
mono = lambda *gens: {tuple(gens): P(1)}
lin = lambda *terms: Sb.add(*[Sb.scale(P(cf), pol) for cf, pol in terms])
W1 = lambda V_: lin((II, mono(V_ + 2)), (-1, mono(V_ + 3)))          # i (V3 + i V4)
W2 = lambda V_: lin((II, mono(V_ + 0)), (1, mono(V_ + 1)))           # i (V1 - i V2)
vB = [-(KD.PV[1][2] + II * KD.PV[1][3]), -(KD.PV[1][0] - II * KD.PV[1][1])]   # v_1, v_2 of the leg B
DW1 = Dbg(W1(VB)); DW2 = Dbg(W2(VB))
log["D W_1 = v_1 c - 2i lamb_2"] = not Sb.sub(DW1, Sb.add({(cB,): vB[0]}, {(l2B,): P(-2 * II)}))
log["D W_2 = v_2 c + 2i lamb_1"] = not Sb.sub(DW2, Sb.add({(cB,): vB[1]}, {(l1B,): P(2 * II)}))

theta = pickle.load(open(os.path.join(HERE, "theta.pkl"), "rb"))[("phys", "phib psi1")]
remap = {KD.ETA: E, KD.BG0 + 1: cB, KD.BG0 + 2: l1B, KD.BG0 + 3: l2B, KD.BG0 + 4: cC, KD.BG0 + 5: l1C, KD.BG0 + 6: l2C}
loc = {str(s_): s_ for s_ in BASE}
Theta = {}
for m_, expr in theta.items():
    Theta[tuple(remap[g] for g in m_)] = from_sym(sp.sympify(expr, locals=loc))
# X = i W_a lamb_a, polarised on the legs (the gauge field on one leg, the gaugino on the other)
X = Sb.add(Sb.mul(W1(VB), mono(l1C)), Sb.mul(W2(VB), mono(l2C)),
           Sb.mul(W1(VC), mono(l1B)), Sb.mul(W2(VC), mono(l2B)))
X = Sb.scale(P(II), X)
etaX = Sb.mul(mono(E), X)
eps_ll = Sb.sub(Sb.mul(mono(l1B), mono(l2C)), Sb.mul(mono(l2B), mono(l1C)))     # eps^{ab} lamb_a(B) lamb_b(C)
target = Sb.sub(Dbg(etaX), Sb.scale(P(4), Sb.mul(mono(E), eps_ll)))             # polarisation of 2 eps lamb lamb is 4 eps lamb(B) lamb(C)
log["defect = D(eta i W_a lamb_a) - eta 2 eps lamb lamb   (units 1/16 pi^2, polarised)"] = not Sb.sub(Theta, target)
log["D(eta Y) = - eta D(Y) for the odd source"] = not Sb.add(Dbg(etaX), Sb.mul(mono(E), Dbg(X)))
# the raw result in closed form: defect = -i eta (v_a c) lamb_a, polarised
vC = [-(KD.PV[2][2] + II * KD.PV[2][3]), -(KD.PV[2][0] - II * KD.PV[2][1])]
raw = Sb.add({(E, cB, l1C): vB[0] * (-II), (E, cB, l2C): vB[1] * (-II)},
             {(E, l1B, cC): vC[0] * II, (E, l2B, cC): vC[1] * II})
log["defect = - i eta (d_a c) lamb_a   (d_a = holomorphic derivative with symbol v_a)"] = not Sb.sub(Theta, raw)

for k_, v_ in log.items():
    print(k_, ":", v_)
json.dump(log, open(os.path.join(HERE, "check_class.json"), "w"), indent=1)
