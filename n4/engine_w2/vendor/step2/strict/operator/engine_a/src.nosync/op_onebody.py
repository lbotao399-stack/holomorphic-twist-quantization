"""Engine A (route A), operator side, task OP5: the one-body terms -{hbar F_1^(1)(x), X} of the master formula
(Thm thm:op-master (iii)) on single letters, from the action-side solutions of s(hbar F_1) = hbar Ob, with every free
direction kept as a sympy symbol.  Units u.

Action-side input (step2/strict/action/engine_a/results.json, engine_b/results.json; read only through the one-body
interface):
  Delta:  Ob^(1)(Delta)|_2 = -11/3 int(dA,dA) [A_V and A_perp] + 47/3 int(lam,dslash lam) - 14/3 int(dc,A*)
          = 4 s(u N)|_2 + u[1/3, -1/3, -2/3]  (lc^(0)|_2 = s(uN)|_2 = u[-1, 4, -1]: both engines),
          theta^Delta_perp = theta^Delta_lambda = theta^Delta_V = -1/3 (fixed by Ob^(2)(Delta,P_b), Thm at-theta; both
          engines).  Particular solution on two legs: hbar F_1^(1)(Delta)|_2 = 4 u N + y_A int(A,A*) + y_lam int(lam*,lam)
          + y_c int(c*,c) with Q-images fixed by Q N|_2 = [-1, 4, -1]: Q int(A,A*) -> -1/2 on int(dA,dA),
          Q int(lam*,lam) -> -1 on int(lam,dslash lam); hence y_A = -2/3, y_lam = 1/3 (no sign ambiguity), and on the
          ghost line y_A a_3 + y_c c_3 = -2/3 with 2 a_3 - c_3 = -1: (a_3, c_3) = (-1, -1) [Q A = -dc, Q c* = d*A*]
          gives y_c = 4/3 (flagged: the ghost one-body constant depends on this sign; alternative (0, 1): y_c = -2/3).
          Brackets {N, X} = n_F(X) X, n_F = 1, 2, 4, -2, -4, -1 on c, A, lam, A*, lam*, c*;
          {int(A,A*), A} = A, {int(lam*,lam), lam} = -lam, {int(c*,c), c} = -c (from N).
          One-body on a letter X of sector d and Weyl weight w (derivatives included), at the point x_O = 0:
             -{hbar F_1^(1)(Delta), X} = -(phi_d + theta_d (2w + 2 x_O.d)) X,
             phi_A = 8 - 2/3 = 22/3,  phi_lam = 16 - 1/3 = 47/3,  phi_c = 4 - 4/3 = 8/3 (flagged),  antifields -phi;
          kappa_V, kappa_lam directions are s-exact: zero on cohomology, carried as symbols.
  P_b:    Ob^(1)(P_b)|_2 = 0: hbar F_1^(1)(P_b)|_2 = theta_P (sector parts of S^(1)(P_b)) (free):
             -{hbar F_1^(1)(P_b), X} = -theta_{P,d} d_b X.
  M_Om:   hbar F_1^(1)(M_Om)|_2 = 1/3 u int Om_{mu nu}(A_mu, A*_nu) [spin, A|_V] + lambda spin part (preimage of
          -1/12 int(rho(Om) lam, dslash lam), coefficient m_lam, derived -1/3 relative to the classical spin action,
          flagged) + theta_M sector parts:  -{.., X} = -(m_d spin_Om X + theta_{M,d} M_Om.X).
  R:      Ob^(1)(R) = 0 (both engines): hbar F_1^(1)(R) = theta_R sector parts: -theta_{R,d} R.X.
  xi:     hbar F_1^(1)(xi)|_2 = (log(3/2) - 79/12)(T1 + T2) + u(theta^xi_V S^V_2(xi) + theta^xi_perp S^perp_2(xi))
          (+ beta-shifts {N_f, S_2(xi)}, outer direction G_B: a B), both chiralities; on A|_perp letters only T2
          (and S^perp_2) act: {S^perp_2(xi), A_perp} = {S^(1)(xi), A_perp}.
  eta, K_b: not provided by the action side (T6: Ob^(1)(eta)|_2 intrinsic only; T7 open): carried as unknown
          one-body maps."""
import sympy as sp
from fractions import Fraction

thD = {'perp': sp.Symbol('theta_perp'), 'V': sp.Symbol('theta_V'), 'lam': sp.Symbol('theta_lambda')}
THETA_DELTA_ACTION = {'perp': sp.Rational(-1, 3), 'V': sp.Rational(-1, 3), 'lam': sp.Rational(-1, 3)}
PHI = {'A': sp.Rational(22, 3), 'lam': sp.Rational(47, 3), 'c': sp.Rational(8, 3)}
PHI_C_ALT = sp.Rational(14, 3)
thP = {'perp': sp.Symbol('thetaP_perp'), 'V': sp.Symbol('thetaP_V'), 'lam': sp.Symbol('thetaP_lambda')}
thM = {'perp': sp.Symbol('thetaM_perp'), 'V': sp.Symbol('thetaM_V'), 'lam': sp.Symbol('thetaM_lambda')}
thR = {'perp': sp.Symbol('thetaR_perp'), 'lam': sp.Symbol('thetaR_lambda')}
thXi = {'V': sp.Symbol('thetaXi_V'), 'perp': sp.Symbol('thetaXi_perp')}
P_XI = sp.log(sp.Rational(3, 2)) - sp.Rational(79, 12)          # particular coefficient of T1 + T2
WEYL = {'AV': sp.Integer(1), 'AW': sp.Integer(1), 'lamP': sp.Rational(3, 2), 'lamM': sp.Rational(3, 2), 'c': sp.Integer(0)}
SECTOR = {'AV': 'V', 'AW': 'perp', 'lamP': 'lam', 'lamM': 'lam', 'c': 'V'}
PHISLOT = {'AV': 'A', 'AW': 'A', 'lamP': 'lam', 'lamM': 'lam', 'c': 'c'}


def delta_letter(t, nder=0, theta=None):
    """coefficient of X in -{hbar F_1^(1)(Delta), X} at x_O = 0 for a letter of type t with nder derivatives"""
    th = thD if theta is None else theta
    w = WEYL[t] + nder
    return -(PHI[PHISLOT[t]] + th[SECTOR[t]] * 2 * w)


def delta_word(types_nders, theta=None):
    return sum(delta_letter(t, n, theta) for t, n in types_nders)


def at_action(expr):
    return sp.simplify(expr.subs({thD[k]: v for k, v in THETA_DELTA_ACTION.items()}))
