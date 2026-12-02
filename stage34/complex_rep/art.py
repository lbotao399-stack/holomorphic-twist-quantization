#!/usr/bin/env python3
"""Stage 34 / complex_rep: the article's tensors and formulas for the restricted gl(NG) theory, in the engine basis.

Dictionary (Stage 33 oneloop_product/analysis.py, there validated on the adjoint; here re-derived at tree level by
tree_dict.py for the complex representation):
  gauge basis  T_A = E_ij (i, j < NG),   matter basis  e_I = E_ij ((i, j) not both < NG),  both NT x NT matrices;
  kappa_AB = -tr(T_A T_B),  [T_B, T_C] = -C^A_BC T_A,  [T_A, e_J] = i (t_A)^I_J e_I   (t_A = -i ad T_A on R);
  engine matrix components:  c_eng = c_eng^A T_A,  phibar_eng = phibar^J e_J,  Psi_eng = Psi^I e_I,  b_eng = b^A T_A;
  article letters:  c^A = -c_eng^A,  phibar_I = kappa_IJ phibar^J (kappa_IJ = -tr(e_I e_J)),  psihat^I = Psi^I,
                    fhat^A = GAMMA * b^A  (GAMMA fixed by tree_dict.py),  lambdabar_adot^A = lambdabar_eng^A.
R = N x NF + Nbar x NF + singlets is real as a whole: kappa_IJ pairs the (i,a) and (a,i) blocks, i.e. phibar_I for
I = Q_i^a is minus the engine component at the transposed colour, which is the conjugate of Q_i^a in the kinetic term.
"""
import itertools
from fractions import Fraction as Fr
import sympy as sp

I_ = sp.I
SQ2 = sp.sqrt(2)


class Tensors:
    def __init__(self, NG, NT):
        self.NG, self.NT = NG, NT
        cols = list(itertools.product(range(NT), repeat=2))
        self.GA = [c for c in cols if c[0] < NG and c[1] < NG]
        self.MI = [c for c in cols if not (c[0] < NG and c[1] < NG)]

    # matrices as dicts {(i,j): coef}
    @staticmethod
    def E(c):
        return {tuple(c): 1}

    @staticmethod
    def mul(A, B):
        out = {}
        for (i, j), a in A.items():
            for (k, l), b in B.items():
                if j == k:
                    out[(i, l)] = out.get((i, l), 0) + a * b
        return {k: v for k, v in out.items() if v != 0}

    def comm(self, A, B):
        out = dict(self.mul(A, B))
        for k, v in self.mul(B, A).items():
            out[k] = out.get(k, 0) - v
        return {k: v for k, v in out.items() if v != 0}

    @staticmethod
    def tr(A):
        return sum(v for (i, j), v in A.items() if i == j)

    # kappa (both gauge and matter): -tr(E_a E_b) = -delta(a = rev b)
    @staticmethod
    def kap(a, b):
        return -1 if (a[0] == b[1] and a[1] == b[0]) else 0

    @staticmethod
    def kapinv(a, b):            # inverse of kap: same matrix (kap^2 = 1 on the basis)
        return -1 if (a[0] == b[1] and a[1] == b[0]) else 0

    @staticmethod
    def lower(a):                # the only index b with kap(a, b) != 0, and its value
        return (a[1], a[0]), -1

    def C(self, A, B, Cc):
        """C^A_BC with [T_B, T_C] = -C^A_BC T_A"""
        return -self.comm(self.E(B), self.E(Cc)).get(tuple(A), 0)

    def t(self, A, Iu, J):
        """(t_A)^I_J with [T_A, e_J] = i (t_A)^I_J e_I"""
        return -I_ * self.comm(self.E(A), self.E(J)).get(tuple(Iu), 0)


def check_tensors(T):
    """representation property [t_A, t_B] = i C^C_AB t_C, Jacobi, kappa invariance; Casimir and index"""
    GA, MI = T.GA, T.MI
    ok_rep = True
    for A, B in itertools.product(GA, GA):
        for Iu, J in itertools.product(MI, MI):
            lhs = sum(T.t(A, Iu, K) * T.t(B, K, J) - T.t(B, Iu, K) * T.t(A, K, J) for K in MI)
            rhs = sum(I_ * T.C(Cc, A, B) * T.t(Cc, Iu, J) for Cc in GA)
            if sp.expand(lhs - rhs) != 0:
                ok_rep = False
    # Casimir C_2(R) = kappa^{AB} t_A t_B  and index tr_R(t_A t_B) = T(R) kappa_AB (per block)
    cas = {}
    for Iu, J in itertools.product(MI, MI):
        v = sum(T.kapinv(A, B) * T.t(A, Iu, K) * T.t(B, K, J) for A in GA for B in GA for K in MI)
        v = sp.expand(v)
        if v != 0:
            cas[(Iu, J)] = v
    idx = {}
    for A, B in itertools.product(GA, GA):
        v = sp.expand(sum(T.t(A, Iu, K) * T.t(B, K, Iu) for Iu in MI for K in MI))
        if v != 0:
            idx[(A, B)] = (v, T.kap(A, B))
    return {"[t_A,t_B] = i C^C_AB t_C": ok_rep, "Casimir kappa^AB (t_A t_B)^I_J (nonzero entries)": cas,
            "tr_R(t_A t_B) vs kappa_AB": idx}
