#!/usr/bin/env python3
"""Stage 40: the evanescent part of the one-loop matter two-point pole, Paper I single-Majorana BMHV scheme
(Calculation s09:calc:evpole, table s09:eq:evtable).

Lines and vertices (Paper I, eqs. s09:eq:Psi, s09:eq:L, s09:eq:hat), delta = identity (unitary basis):
  (a) bar gluon:  gb^mu T_A,             T_A = t_A P_L - t_A^T P_R
  (b) hat gluon:  gh^m (t_A - t_A^T)/2   (the gamma5 part drops: C gh^m gamma5 is symmetric)
  (c), (d) scalar loops: P_L k P_R and P_R k P_L chains (<phi phi> = 0).
BMHV realisation in d = 4 + nh: gb^mu = gamma^mu (x) 1, gh^m = gamma5 (x) G^m with nh Clifford generators G^m
(nh = 1..4); chain coefficients are affine in nh, so nh -> d - 4 = -2 eps is exact.
Normalisation: a chain c(d) kslash gives the pole -(c(4)/2) / (16 pi^2 eps) in Gamma^(1)/Gamma^(0)
(gaugino (b1) of Paper I: c = 2 - d -> +1).

Checks (exact matrix identities, random complex t_A that need not close an algebra):
 1. (a): gb^mu T kslash gb_mu T = -2 kbar T T - 4 khat (t P_R - t^T P_L) T
         = -2 kbar T T + 4 khat (t t^T P_R + t^T t P_L)
 2. (b): gh^m h kslash gh_m h = ((4-d) kbar + (6-d) khat) h h,  h = (t - t^T)/2
 3. (c),(d): P_L kslash P_R = kbar P_R,  P_R kslash P_L = kbar P_L
 4. table entries (units 1/(16 pi^2 eps), g = 1), read off 1-3 with c -> -c(4)/2 (not a separate check):
      (a) kbar: T T, khat: -2 (t t^T P_R + t^T t P_L);  (b) kbar: 0, khat: -h h;  (c) kbar: T T, khat: 0
 5. instances of s_1 (bar, hat coefficient sums, W = 0): U(1) charges +-q: (2 q^2, -2 q^2);
    real basis (t^T = -t): (2 t t, t t);  adjoint gaugino, pure SYM ((a)+(b) only): (C2, C2)
"""
import itertools, json
from pathlib import Path
import numpy as np

# numpy + Accelerate on macOS emits spurious matmul RuntimeWarnings on small complex matrices; every result is
# asserted finite below, and allclose() is False on nan/inf.
np.seterr(all="ignore")
rng = np.random.default_rng(7)
I2 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex)
g4 = [np.kron(sx, s) for s in (sx, sy, sz)] + [np.kron(sy, I2)]
g5 = g4[0] @ g4[1] @ g4[2] @ g4[3]
assert all(np.allclose(g4[a] @ g4[b] + g4[b] @ g4[a], 2 * (a == b) * np.eye(4)) for a, b in itertools.product(range(4), repeat=2))
CLIFF = {1: [np.eye(1, dtype=complex)], 2: [sx, sy], 3: [sx, sy, sz], 4: g4}


def setup(ts, nh):
    r = ts[0].shape[0]; G = CLIFF[nh]; dh = G[0].shape[0]
    K = lambda R, S, H: np.kron(np.kron(R, S), H)
    IR, IS, IH = np.eye(r), np.eye(4), np.eye(dh)
    gb = [K(IR, x, IH) for x in g4]; gh = [K(IR, g5, x) for x in G]
    PL, PR, G5 = K(IR, (IS + g5) / 2, IH), K(IR, (IS - g5) / 2, IH), K(IR, g5, IH)
    rep = lambda M: K(M, IS, IH)
    T = [rep(t) @ PL - rep(t.T) @ PR for t in ts]
    h = [rep((t - t.T) / 2) for t in ts]
    kb, kh = rng.normal(size=4), rng.normal(size=nh)
    kbs = sum(c * x for c, x in zip(kb, gb)); khs = sum(c * x for c, x in zip(kh, gh))
    return dict(gb=gb, gh=gh, PL=PL, PR=PR, T=T, h=h, rep=rep, kbs=kbs, khs=khs, d=4 + nh, ts=ts)


def checks(ts, nh):
    s = setup(ts, nh); gb, gh, PL, PR, T, h, rep, kbs, khs, d = (s[k] for k in "gb gh PL PR T h rep kbs khs d".split())
    ks = kbs + khs
    TT = sum(a @ a for a in T); hh = sum(a @ a for a in h)
    tP = sum(rep(t @ t.T) @ PR + rep(t.T @ t) @ PL for t in ts)
    Na = sum(x @ A @ ks @ x @ A for A in T for x in gb)
    Nb = sum(y @ a @ ks @ y @ a for a in h for y in gh)
    assert all(np.isfinite(M).all() for M in (Na, Nb, TT, hh, tP))
    out = {}
    out["1 (a) chain"] = bool(np.allclose(Na, -2 * kbs @ TT + 4 * khs @ tP)) and bool(
        np.allclose(Na, -2 * kbs @ TT - 4 * khs @ sum((rep(t) @ PR - rep(t.T) @ PL) @ A for t, A in zip(ts, T))))
    out["2 (b) chain"] = bool(np.allclose(Nb, ((4 - d) * kbs + (6 - d) * khs) @ hh))
    out["3 (c),(d) projectors"] = bool(np.allclose(PL @ ks @ PR, kbs @ PR) and np.allclose(PR @ ks @ PL, kbs @ PL))
    return out, TT, hh, tP, s


res = {}
cts = []
for _ in range(3):
    a = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); cts.append((a + a.conj().T) / 2)
for nh in (1, 2, 3, 4):
    res[f"generic complex t_A, nh={nh}"] = checks(cts, nh)[0]


def s1_coeffs(ts, scalar_loop=True):
    """bar and hat coefficient matrices of (1/32 pi^2) delta Psibar (gb.d bar + gh.d hat) Psi, g = 1, W = 0"""
    _, TT, hh, tP, s = checks(ts, 2)
    bar = (2 if scalar_loop else 1) * TT          # (a) + (c)
    hat = -2 * tP - hh                            # (a) + (b)
    return bar, hat, s


q = 1.7
bar, hat, s = s1_coeffs([np.diag([q, -q]).astype(complex)])
one = np.eye(bar.shape[0])
res["5 U(1) charges +-q: bar = 2q^2, hat = -2q^2"] = bool(np.allclose(bar, 2 * q**2 * one) and np.allclose(hat, -2 * q**2 * one))
rts = []
for _ in range(3):
    a = rng.normal(size=(3, 3)); rts.append(1j * (a - a.T))
bar, hat, s = s1_coeffs(rts)
tt = sum(s["rep"](t @ t) for t in rts)
res["5 real basis: bar = 2tt, hat = tt"] = bool(np.allclose(bar, 2 * tt) and np.allclose(hat, tt))
# adjoint of su(2) in a real basis: (t_A)_{BC} = -i eps_{ABC}, C2 = 2; pure SYM: (a)+(b) only
eps3 = np.zeros((3, 3, 3))
for (i, j, k), sg in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    eps3[i, j, k] = sg
adj = [-1j * eps3[A] for A in range(3)]
bar, hat, s = s1_coeffs(adj, scalar_loop=False)
res["5 gaugino su(2), pure SYM: bar = hat = C2 = 2"] = bool(np.allclose(bar, 2 * np.eye(bar.shape[0])) and np.allclose(hat, bar))
print(json.dumps(res, indent=1))
Path(__file__).with_name("matter_pole.json").write_text(json.dumps(res, indent=1))
