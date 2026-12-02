#!/usr/bin/env python3
"""Stage 31 / q2general, Step 2: the general two-loop kernel as explicit tensor networks, in physical letters.

Physical letters and index placement: c^A, fhat_A (= kappa_AB fhat^B), phibar_I, psihat^I.  Tensors: C^A_{BC} ('C'),
(t_A)^I_J ('t'), Wbar^{IJK} ('W').  Physical tree-level vertex tensors S_X (article sign convention; = chain.py
S read through the dictionary) and the one-loop pairing M (fixed by eq:all-16-general in check_n1.py).
The sign convention is chain.CONVENTION (environment variable Q2_SIGNS, default C111).  The table below is the preC111
one; in the C111 convention every entry with an odd number of c letters among X, E, U (resp. U, V) flips sign:

  S_{c^A}:       (c^D, c^E)        g C^A_{DE}
  S_{phibar_I}:  (c^D, phibar_L)   i g (t_D)^L_I          (phibar_L, c^D)   i g (t_D)^L_I
  S_{psihat^I}:  (c^D, psihat^L)  -i g (t_D)^I_L          (psihat^L, c^D)   i g (t_D)^I_L
                 (phibar_L, phibar_M)  -i sqrt2 Wbar^{ILM}
  S_{fhat_A}:    (c^D, fhat_E)     g C^E_{AD}             (fhat_E, c^D)     g C^E_{AD}
                 (phibar_L, psihat^M)  2 sqrt2 g (t_A)^L_M   (psihat^M, phibar_L)  2 sqrt2 g (t_A)^L_M
  M:  M_{c fhat} = -4,  M_{fhat c} = +4,  M_{phibar psihat} = -i sqrt2,  M_{psihat phibar} = +i sqrt2   (times delta)

B_n(X_0 ... X_n)_{E E'} = (S_{X_0} M S_{X_1} M ... M S_{X_n})_{E E'} as a sum of tensor networks.
This script builds B_1 (16 pairs) and B_2 (64 triples) symbolically, verifies every network numerically against the
engine chain.py on all test theories, compares B_1 with eq:all-16-general network by network, and writes
q2_table.json and the LaTeX fragment q2_general_table.tex.
"""
import itertools, json
from collections import defaultdict
import numpy as np
import sympy as sp
import theories as TH
import chain as CH

g, Wsym = sp.symbols("g Wbar")
s2 = sp.sqrt(2)
I = sp.I
PH = ["c", "f", "phib", "psi"]
KIND = {"c": "adj", "f": "adj", "phib": "mat", "psi": "mat"}
UP = {"c": True, "f": False, "phib": False, "psi": True}        # index position of the letter


def S_terms(X, x):
    """list of (coef, factors, (E, e), (U, u)); x = name of the input index; e/u placeholders 'e', 'u'.
    The preC111 tensors below; C111 multiplies each entry by (-1)^(number of c among X, E, U)."""
    T = S_terms_preC111(X, x)
    if CH.CONVENTION in ("C111", "C135"):
        T = [(((-1) ** CH.n_c(X, E, U)) * coef, facs, (E, e), (U, u)) for coef, facs, (E, e), (U, u) in T]
    if CH.CONVENTION == "C135":                     # C135 = C111 with g -> -g
        T = [(sp.expand(coef.subs(g, -g)), facs, Eu, Uu) for coef, facs, Eu, Uu in T]
    return T


def S_terms_preC111(X, x):
    e, u = "#e", "#u"
    T = []
    if X == "c":
        T.append((g, [("C", (x, e, u))], ("c", e), ("c", u)))
    elif X == "phib":
        T.append((I * g, [("t", (e, u, x))], ("c", e), ("phib", u)))
        T.append((I * g, [("t", (u, e, x))], ("phib", e), ("c", u)))
    elif X == "psi":
        T.append((-I * g, [("t", (e, x, u))], ("c", e), ("psi", u)))
        T.append((I * g, [("t", (u, x, e))], ("psi", e), ("c", u)))
        T.append((-I * s2, [("W", (x, e, u))], ("phib", e), ("phib", u)))
    elif X == "f":
        T.append((g, [("C", (u, x, e))], ("c", e), ("f", u)))
        T.append((g, [("C", (e, x, u))], ("f", e), ("c", u)))
        T.append((2 * s2 * g, [("t", (x, e, u))], ("phib", e), ("psi", u)))
        T.append((2 * s2 * g, [("t", (x, u, e))], ("psi", e), ("phib", u)))
    return T


MPH_preC111 = {("c", "f"): -4, ("f", "c"): 4, ("phib", "psi"): -I * s2, ("psi", "phib"): I * s2}
MPH = {k: (((-1) ** CH.n_c(*k)) * v if CH.CONVENTION in ("C111", "C135") else v) for k, v in MPH_preC111.items()}
CONJ = {"c": "f", "f": "c", "phib": "psi", "psi": "phib"}


def chain_sym(word):
    """returns list of terms (coef, factors, E, e_name, E', e'_name) with input indices x0, x1, ... and dummies d0.."""
    cnt = [0]

    def fresh():
        cnt[0] += 1
        return f"d{cnt[0]}"

    def sub(facs, mp):
        return [(nm, tuple(mp.get(i, i) for i in idx)) for nm, idx in facs]

    cur = []
    for coef, facs, (E, e), (U, u) in S_terms(word[0], "x0"):
        en, un = "oE", fresh()
        cur.append((coef, sub(facs, {e: en, u: un}), E, en, U, un))
    for r, X in enumerate(word[1:], start=1):
        nxt = []
        for coef, facs, E, en, U, un in cur:
            V = CONJ[U]
            m = MPH[(U, V)]
            for c2, f2, (V2, v), (U2, u2) in S_terms(X, f"x{r}"):
                if V2 != V:
                    continue
                un2 = fresh()
                nxt.append((sp.expand(coef * m * c2), facs + sub(f2, {v: un, u2: un2}), E, en, U2, un2))
        cur = nxt
    out = []
    for coef, facs, E, en, Ep, epn in cur:
        out.append((coef, [(nm, tuple("oEp" if i == epn else i for i in idx)) for nm, idx in facs], E, Ep))
    return out


# ------------------------------------------------------------------------------- numeric evaluation of networks
def eval_term(th, coef, facs, word, E, Ep, gval):
    tens = {"C": th["C"], "t": th["t"], "W": th["W"]}
    names = sorted({i for _, idx in facs for i in idx})
    letters = {}
    pool = iter("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ")
    for nm in names:
        letters[nm] = next(pool)
    ins = ",".join("".join(letters[i] for i in idx) for _, idx in facs)
    outs = "".join(letters[f"x{r}"] for r in range(len(word))) + letters["oE"] + letters["oEp"]
    val = complex(coef.subs({g: gval}))
    arr = np.einsum(ins + "->" + outs, *[tens[nm] for nm, _ in facs])
    return val * arr


def verify(words, gval=0.71):
    worst = 0.0
    for nm in TH.TEST_THEORIES:
        th = TH.make_theory(nm, seed=5)
        S = CH.build_S(th, gval)
        for w in words:
            num = CH.chain_physical(w, S, CH.M_EXACT)
            sym = defaultdict(lambda: 0)
            for coef, facs, E, Ep in chain_sym(w):
                sym[(E, Ep)] = sym[(E, Ep)] + eval_term(th, coef, facs, w, E, Ep, gval)
            for k in set(num) | set(sym):
                a = num.get(k, 0)
                b = sym.get(k, 0)
                worst = max(worst, float(np.abs(np.asarray(a) - np.asarray(b)).max()))
    return worst


# ------------------------------------------------------------------------------- canonical display
ADJ_FREE = ["A", "B", "C"]
MAT_FREE = ["I", "J", "K"]


def canon_term(coef, facs, word, E, Ep):
    """rename indices for display: inputs A,B,C / I,J,K by slot; outputs D/L (at zeta), E/M (at zeta');
    dummies F,G,H / N,P,Q.  Uses antisymmetry of C in its lower pair and symmetry of Wbar; returns (coef, facs)"""
    kind = {}
    for r, X in enumerate(word):
        kind[f"x{r}"] = KIND[X]
    kind["oE"], kind["oEp"] = KIND[E], KIND[Ep]
    for nm, idx in facs:                                   # infer dummy kinds from tensor slots
        slots = {"C": ("adj", "adj", "adj"), "t": ("adj", "mat", "mat"), "W": ("mat", "mat", "mat")}[nm]
        for i, k in zip(idx, slots):
            kind.setdefault(i, k)
    fixed = {}
    for r, X in enumerate(word):
        fixed[f"x{r}"] = (ADJ_FREE if KIND[X] == "adj" else MAT_FREE)[r]
    fixed["oE"] = "D" if KIND[E] == "adj" else "L"
    fixed["oEp"] = "E" if KIND[Ep] == "adj" else "M"
    best = None
    for perm in itertools.permutations(range(len(facs))):
        fl = [facs[p] for p in perm]
        mp = dict(fixed)
        pa, pm = iter(["F", "G", "H", "R", "S"]), iter(["N", "P", "Q", "T", "U"])
        for nm, idx in fl:
            for i in idx:
                if i not in mp:
                    mp[i] = next(pa) if kind[i] == "adj" else next(pm)
        sign = 1
        out = []
        for nm, idx in fl:
            idx = tuple(mp[i] for i in idx)
            if nm == "C" and idx[1] > idx[2]:
                idx = (idx[0], idx[2], idx[1]); sign = -sign
            if nm == "W":
                idx = tuple(sorted(idx))
            out.append((nm, idx))
        key = tuple(out)
        if best is None or key < best[1]:
            best = (sign, key)
    return sp.expand(best[0] * coef), list(best[1])


def combine(terms, word):
    acc = defaultdict(lambda: 0)
    for coef, facs, E, Ep in terms:
        c, f = canon_term(coef, facs, word, E, Ep)
        acc[(E, Ep, tuple(f))] = sp.expand(acc[(E, Ep, tuple(f))] + c)
    out = defaultdict(list)
    for (E, Ep, f), c in acc.items():
        if c != 0:
            out[(E, Ep)].append((c, list(f)))
    return out


# ------------------------------------------------------------------------------- LaTeX
LET_TEX = {"c": r"\ghc", "f": r"\fhat", "phib": r"\bar{\phi}", "psi": r"\hat{\psi}_+"}


def letter_tex(X, idx):
    base = LET_TEX[X]
    if X == "f":
        return r"\fhat{}_{%s}" % idx
    if X == "psi":
        return r"\hat{\psi}_+{}^{%s}" % idx
    if UP[X]:
        return base + "^{%s}" % idx
    return base + "_{%s}" % idx


def fac_tex(nm, idx):
    if nm == "C":
        return r"C^{%s}{}_{%s%s}" % idx
    if nm == "t":
        return r"(t_{%s})^{%s}{}_{%s}" % idx
    if nm == "W":
        return r"\Wb^{%s%s%s}" % idx


def coef_tex(c):
    c = sp.nsimplify(c)
    s = sp.latex(c)
    s = s.replace(r"\overline{W}", r"\Wb").replace("i", r"\ii")
    return s


def term_tex(c, facs):
    cs = sp.latex(sp.factor(c)).replace("i", r"\ii")
    if cs.startswith("-"):
        sign, cs = "-", cs[1:]
    else:
        sign = "+"
    return sign, cs + r"\," + r"\,".join(fac_tex(nm, idx) for nm, idx in facs)


# ------------------------------------------------------------------------------- eq:all-16-general as networks
def all16_networks():
    if CH.CONVENTION == "C135":                     # C135 = C111 with g -> -g
        K = all16_networks_C111()
        return defaultdict(list, {k: [(sp.expand(c.subs(g, -g)), f, E, Ep) for c, f, E, Ep in v] for k, v in K.items()})
    return all16_networks_C111() if CH.CONVENTION == "C111" else all16_networks_preC111()


def all16_networks_C111():
    """eq:all-16-general as printed in the C111 article (source_new/sec3_dr_oneloop.tex), transcribed directly"""
    K = defaultdict(list)
    K[("phib", "psi")] += [(I * s2 * g**2, [("t", ("oE", "k", "x0")), ("t", ("oEp", "x1", "k"))], "c", "c")]
    K[("psi", "phib")] += [(I * s2 * g**2, [("t", ("oE", "x0", "k")), ("t", ("oEp", "k", "x1"))], "c", "c")]
    K[("c", "f")] += [(-4 * g**2, [("C", ("x0", "f", "oE")), ("C", ("f", "x1", "oEp"))], "c", "c")]
    K[("f", "c")] += [(-4 * g**2, [("C", ("f", "x0", "oE")), ("C", ("x1", "f", "oEp"))], "c", "c")]
    K[("phib", "f")] += [(-4 * g**2, [("t", ("oE", "l", "x0")), ("t", ("x1", "oEp", "l"))], "c", "phib"),
                         (4 * I * g**2, [("t", ("f", "oE", "x0")), ("C", ("f", "x1", "oEp"))], "phib", "c")]
    K[("f", "phib")] += [(-4 * I * g**2, [("C", ("f", "x0", "oE")), ("t", ("f", "oEp", "x1"))], "c", "phib"),
                         (4 * g**2, [("t", ("x0", "oE", "l")), ("t", ("oEp", "l", "x1"))], "phib", "c")]
    K[("psi", "f")] += [(-4 * g**2, [("t", ("oE", "x0", "l")), ("t", ("x1", "l", "oEp"))], "c", "psi"),
                        (4 * I * g**2, [("t", ("f", "x0", "oE")), ("C", ("f", "x1", "oEp"))], "psi", "c"),
                        (-4 * s2 * g, [("W", ("x0", "oE", "m")), ("t", ("x1", "oEp", "m"))], "phib", "phib")]
    K[("f", "psi")] += [(4 * I * g**2, [("C", ("f", "x0", "oE")), ("t", ("f", "x1", "oEp"))], "c", "psi"),
                        (-4 * g**2, [("t", ("x0", "l", "oE")), ("t", ("oEp", "x1", "l"))], "psi", "c"),
                        (4 * s2 * g, [("t", ("x0", "oE", "m")), ("W", ("m", "x1", "oEp"))], "phib", "phib")]
    K[("psi", "psi")] += [(2 * I * g, [("t", ("oE", "x0", "m")), ("W", ("m", "x1", "oEp"))], "c", "phib"),
                          (2 * I * g, [("W", ("x0", "oE", "m")), ("t", ("oEp", "x1", "m"))], "phib", "c")]
    K[("f", "f")] += [(4 * g**2, [("C", ("oE", "x0", "f")), ("C", ("f", "x1", "oEp"))], "f", "c"),
                      (-4 * g**2, [("C", ("f", "x0", "oE")), ("C", ("oEp", "x1", "f"))], "c", "f"),
                      (-8 * s2 * I * g**2, [("t", ("x0", "m", "oE")), ("t", ("x1", "oEp", "m"))], "psi", "phib"),
                      (8 * s2 * I * g**2, [("t", ("x0", "oE", "m")), ("t", ("x1", "m", "oEp"))], "phib", "psi")]
    return K


def all16_networks_preC111():
    """the preC111 article's one-loop kernel in the same format: (X, Y) -> list of (coef, factors, E, E');
    inputs x0 (at x'), x1 (at x''); outputs oE (at x_1), oEp (at x_2); dummies k, l, m, f"""
    K = defaultdict(list)
    K[("phib", "psi")] += [(I * s2 * g**2, [("t", ("oE", "k", "x0")), ("t", ("oEp", "x1", "k"))], "c", "c")]
    K[("psi", "phib")] += [(I * s2 * g**2, [("t", ("oE", "x0", "k")), ("t", ("oEp", "k", "x1"))], "c", "c")]
    K[("c", "f")] += [(4 * g**2, [("C", ("x0", "f", "oE")), ("C", ("f", "x1", "oEp"))], "c", "c")]
    K[("f", "c")] += [(4 * g**2, [("C", ("f", "x0", "oE")), ("C", ("x1", "f", "oEp"))], "c", "c")]
    K[("phib", "f")] += [(4 * g**2, [("t", ("oE", "l", "x0")), ("t", ("x1", "oEp", "l"))], "c", "phib"),
                         (-4 * I * g**2, [("t", ("f", "oE", "x0")), ("C", ("f", "x1", "oEp"))], "phib", "c")]
    K[("f", "phib")] += [(4 * I * g**2, [("C", ("f", "x0", "oE")), ("t", ("f", "oEp", "x1"))], "c", "phib"),
                         (-4 * g**2, [("t", ("x0", "oE", "l")), ("t", ("oEp", "l", "x1"))], "phib", "c")]
    K[("psi", "f")] += [(4 * g**2, [("t", ("oE", "x0", "l")), ("t", ("x1", "l", "oEp"))], "c", "psi"),
                        (-4 * I * g**2, [("t", ("f", "x0", "oE")), ("C", ("f", "x1", "oEp"))], "psi", "c"),
                        (-4 * s2 * g, [("W", ("x0", "oE", "m")), ("t", ("x1", "oEp", "m"))], "phib", "phib")]
    K[("f", "psi")] += [(-4 * I * g**2, [("C", ("f", "x0", "oE")), ("t", ("f", "x1", "oEp"))], "c", "psi"),
                        (4 * g**2, [("t", ("x0", "l", "oE")), ("t", ("oEp", "x1", "l"))], "psi", "c"),
                        (4 * s2 * g, [("t", ("x0", "oE", "m")), ("W", ("m", "x1", "oEp"))], "phib", "phib")]
    K[("psi", "psi")] += [(-2 * I * g, [("t", ("oE", "x0", "m")), ("W", ("m", "x1", "oEp"))], "c", "phib"),
                          (-2 * I * g, [("W", ("x0", "oE", "m")), ("t", ("oEp", "x1", "m"))], "phib", "c")]
    K[("f", "f")] += [(-4 * g**2, [("C", ("oE", "x0", "f")), ("C", ("f", "x1", "oEp"))], "f", "c"),
                      (4 * g**2, [("C", ("f", "x0", "oE")), ("C", ("oEp", "x1", "f"))], "c", "f"),
                      (-8 * s2 * I * g**2, [("t", ("x0", "m", "oE")), ("t", ("x1", "oEp", "m"))], "psi", "phib"),
                      (8 * s2 * I * g**2, [("t", ("x0", "oE", "m")), ("t", ("x1", "m", "oEp"))], "phib", "psi")]
    return K


def compare_one_loop_symbolic():
    """B_1 = S M S versus eq:all-16-general, network by network after canonical renaming (no group chosen)"""
    art = all16_networks()
    res = {}
    for w in itertools.product(PH, repeat=2):
        mine = combine(chain_sym(w), w)
        theirs = combine(art.get(w, []), w)
        keys = set(mine) | set(theirs)
        same = all(sorted((str(sp.expand(c)), str(f)) for c, f in mine.get(k, [])) ==
                   sorted((str(sp.expand(c)), str(f)) for c, f in theirs.get(k, [])) for k in keys)
        res[" ".join(w)] = same
    return res


def header():
    """LaTeX fragment stating the formula, in the convention CH.CONVENTION"""
    c111 = CH.CONVENTION in ("C111", "C135")
    sg = (lambda s: ("-" if s == "+" else "+")) if c111 else (lambda s: s)   # sign of an entry odd in c
    flip = (lambda s: ("-" if s == "+" else "+")) if CH.CONVENTION == "C135" else (lambda s: s)  # entries odd in g
    lam = r"-\frac{1}{2}" if c111 else r"\frac{1}{2}"
    two = "-2" if c111 else "2"
    pm = lambda s: "" if s == "+" else "-"
    return (r"""% Stage 31 / q2general: the two-loop supercharge Q_2 of a general four-dimensional N=1 gauge theory.
% Generated by stage31/q2general/symbolic.py (do not edit by hand), sign convention """ + CH.CONVENTION + r""".
% Macros of article_rewrite/main.tex: \fhat, \Wb, \ghc, \cR, \fg, \ii, \dd.  Every entry of the table is verified
% numerically against the engine chain.py on ten theories (su(2), su(3), u(1), su(2)+u(1); fundamental, adjoint,
% reducible anomaly-free R, random invariant Wbar).
In the twist-adapted scheme ($\Wb(\hbar) = \Wb$) the two-loop supercharge of a general $\mathcal{N}=1$ theory $(\fg, \cR, W, \Wb)$
is the $3\to2$ fan. On a word $\mathcal{O} = X_1\cdots X_m$ of physical letters $X \in \{\ghc^A, \fhat{}_A, \bar{\phi}_I, \hat{\psi}_+{}^I\}$
at points $x_1, \dots, x_m$, with symmetrized $\nabla_{+\dot{a}}$-strings and with $\bar{\lambda}_{\dot{a}}{}^A$ read as $""" + lam + r"""\partial_{+\dot{a}}\ghc^A$,
\begin{equation}\label{eq:q2-general}
\begin{aligned}
Q_2\,\mathcal{O} = \frac{1}{2(32\pi^2)^2}\sum_{\substack{(r_0,r_1,r_2)\\ \mathrm{distinct\ positions}}}\epsilon_{\mathrm{K}}(r)\sum_{\substack{E,E'\\\mathrm{outputs}}}
&B_2(X_{r_0},X_{r_1},X_{r_2})_{EE'}\\
&\times\int_{R_2}\dd^2\alpha\,\dd^2\beta\;
\big(\nabla_{+\dot{a}}\nabla_{+\dot{b}}E\big)\big(x(\alpha)\big)\,\big(\nabla_+{}^{\dot{a}}\nabla_+{}^{\dot{b}}E'\big)\big(x(\beta)\big)\;\mathcal{O}_{\widehat{r}},
\end{aligned}
\end{equation}
where $\epsilon_{\mathrm{K}}(r)$ is the Koszul sign of moving $X_{r_0}X_{r_1}X_{r_2}$ (in this order) to the front, $\mathcal{O}_{\widehat{r}}$
is the word with the three letters removed, $x(\alpha) = \sum_k\alpha_kx_{r_k}$, $x(\beta) = \sum_k\beta_kx_{r_k}$, and
\begin{equation}\label{eq:q2-general-chain}
\begin{gathered}
B_2(X,Y,Z)_{EE'} = \sum_{U,V,U',V'}(S_X)_{EU}M_{UV}(S_Y)_{VU'}M_{U'V'}(S_Z)_{V'E'},\\
R_2 = \Big\{(\alpha,\beta)\in\Delta^2\times\Delta^2 : \tfrac{\alpha_0}{\beta_0}\ge\tfrac{\alpha_1}{\beta_1}\ge\tfrac{\alpha_2}{\beta_2}\Big\},\qquad \vol R_2 = \tfrac{1}{24}.
\end{gathered}
\end{equation}
The tree-level tensors are the second derivatives $(S_X)_{EU} = \partial_E\partial_U(s_0X)$ of $s_0$ on letters,
$s_0\ghc^A = """ + pm(flip(sg("+"))) + r"""\frac{g}{2}C^A{}_{BC}\ghc^B\ghc^C$, $s_0\bar{\phi}_I = """ + pm(flip(sg("+"))) + r"""\ii g\,\ghc^A\bar{\phi}_J(t_A)^J{}_I$,
$s_0\hat{\psi}_+{}^I = """ + pm(flip(sg("-"))) + r"""\ii g\,\ghc^A(t_A)^I{}_J\hat{\psi}_+{}^J - \frac{\ii}{\sqrt{2}}\Wb^{IJK}\bar{\phi}_J\bar{\phi}_K$,
$s_0\fhat{}_A = """ + pm(flip(sg("+"))) + r"""g\,C^E{}_{AB}\ghc^B\fhat{}_E """ + flip("+") + r""" 2\sqrt{2}\,g\,\bar{\phi}_J(t_A)^J{}_I\hat{\psi}_+{}^I$:
\[
\begin{gathered}
(S_{\ghc^A})_{\ghc^D\ghc^E} = """ + pm(flip(sg("+"))) + r"""g\,C^A{}_{DE},\qquad
(S_{\bar{\phi}_I})_{\ghc^D\bar{\phi}_L} = (S_{\bar{\phi}_I})_{\bar{\phi}_L\ghc^D} = """ + pm(flip(sg("+"))) + r"""\ii g\,(t_D)^L{}_I,\\
(S_{\hat{\psi}_+^I})_{\ghc^D\hat{\psi}_+^L} = -(S_{\hat{\psi}_+^I})_{\hat{\psi}_+^L\ghc^D} = """ + pm(flip(sg("-"))) + r"""\ii g\,(t_D)^I{}_L,\qquad
(S_{\hat{\psi}_+^I})_{\bar{\phi}_L\bar{\phi}_M} = -\ii\sqrt{2}\,\Wb^{ILM},\\
(S_{\fhat{}_A})_{\ghc^D\fhat{}_E} = (S_{\fhat{}_A})_{\fhat{}_E\ghc^D} = """ + pm(flip(sg("+"))) + r"""g\,C^E{}_{AD},\qquad
(S_{\fhat{}_A})_{\bar{\phi}_L\hat{\psi}_+^M} = (S_{\fhat{}_A})_{\hat{\psi}_+^M\bar{\phi}_L} = """ + pm(flip("+")) + r"""2\sqrt{2}\,g\,(t_A)^L{}_M,
\end{gathered}
\]
and the one-loop pairing, fixed by the one-loop kernel~\eqref{eq:all-16-general} (which $B_1 = S_XMS_Y$ reproduces identically, with no Lie algebra chosen), is
\[
M_{\ghc^A\fhat{}_B} = -M_{\fhat{}_B\ghc^A} = """ + pm(sg("-")) + r"""4\,\delta^A{}_B,\qquad M_{\bar{\phi}_I\hat{\psi}_+^J} = -M_{\hat{\psi}_+^J\bar{\phi}_I} = -\ii\sqrt{2}\,\delta_I{}^J .
\]
A derivative $\nabla_{+\dot{a}}$ on the input in chain position $k$ becomes $\alpha_k\nabla_{+\dot{a}}$ on $E$ plus $\beta_k\nabla_{+\dot{a}}$ on $E'$,
the strings on each output are symmetrized, and an output $\partial_{+(\dot{a}_1}\cdots\partial_{+\dot{a}_k)}\ghc$ is
$""" + two + r"""\nabla_{+(\dot{a}_1}\cdots\nabla_{+\dot{a}_{k-1}}\bar{\lambda}_{\dot{a}_k)}$. The chiral superpotential $W$ and the mass and linear terms of $\Wb$
do not enter; the couplings are $g^3$ and $g^2\Wb$, with at most one $\Wb$.
""")


def make_tex(tab2, nz2):
    lines = [header()]
    lines.append(r"\begin{table}[H]")
    lines.append(r"\centering\footnotesize")
    lines.append(r"\renewcommand{\arraystretch}{1.18}")
    lines.append(r"\begin{tabular}{@{}l l l@{}}")
    lines.append(r"\toprule")
    lines.append(r"input $(X,Y,Z)$ & output $(E,E')$ & $B_2(X,Y,Z)_{EE'}$ \\")
    lines.append(r"\midrule")
    for w in nz2:
        ins = [letter_tex(X, (ADJ_FREE if KIND[X] == "adj" else MAT_FREE)[r]) for r, X in enumerate(w)]
        first = True
        for (E, Ep), terms in sorted(tab2[w].items(), key=lambda kv: (ORD[kv[0][0]], ORD[kv[0][1]])):
            outs = r"$(%s,\ %s)$" % (letter_tex(E, "D" if KIND[E] == "adj" else "L"),
                                     letter_tex(Ep, "E" if KIND[Ep] == "adj" else "M"))
            body = ""
            for k, (c, f) in enumerate(terms):
                sign, tx = term_tex(c, f)
                body += ("" if (k == 0 and sign == "+") else sign) + tx
            lines.append((r"$(%s)$" % r",\ ".join(ins) if first else "") + " & " + outs + r" & $" + body + r"$ \\")
            first = False
    lines.append(r"\bottomrule")
    lines.append(r"\end{tabular}")
    lam = r"\frac{1}{2}" if CH.CONVENTION == "preC111" else r"-\frac{1}{2}"
    lines.append(r"\caption{The two-loop fan tensors $B_2(X,Y,Z)_{EE'}$ of~\eqref{eq:q2-general} for a general $\mathcal{N}=1$ theory "
                 r"$(\fg,\cR,\Wb)$, in physical letters; every triple of letter types absent from the table gives zero. "
                 r"Input indices $A,B,C$ (adjoint) or $I,J,K$ (matter) follow the chain order; the output $E$ sits at $x(\alpha)$ with index $D$ or $L$, "
                 r"$E'$ at $x(\beta)$ with index $E$ or $M$; $F,G$ and $N,P$ are summed. Inputs $\ghc$ are read as $\bar{\lambda} = " + lam + r"\partial_+\ghc$.}")
    lines.append(r"\label{tab:q2-general}")
    lines.append(r"\end{table}")
    return "\n".join(lines) + "\n"


ORD = {"c": 0, "f": 1, "phib": 2, "psi": 3}


def main():
    words1 = list(itertools.product(PH, repeat=2))
    words2 = list(itertools.product(PH, repeat=3))
    w1 = verify(words1)
    w2 = verify(words2)
    print("symbolic networks vs engine: n=1 worst", w1, " n=2 worst", w2)
    # one loop: networks vs eq:all-16-general (network by network, after canonical renaming)
    sym1 = compare_one_loop_symbolic()
    print("one loop, symbolic network identity with eq:all-16-general:", all(sym1.values()), sym1)
    tab1 = {w: combine(chain_sym(w), w) for w in words1}
    tab2 = {w: combine(chain_sym(w), w) for w in words2}
    nz2 = [w for w in words2 if tab2[w]]
    print("nonzero triples:", len(nz2))
    # coupling structures
    struct = defaultdict(int)
    for w in nz2:
        for (E, Ep), terms in tab2[w].items():
            for c, f in terms:
                key = "g^3" if not any(nm == "W" for nm, _ in f) else "g^2 Wbar"
                nW = sum(nm == "W" for nm, _ in f)
                struct[(key, nW)] += 1
    print("coupling structures (term counts):", dict(struct))
    # JSON
    out = {"letters": "physical: c^A, fhat_A, phibar_I, psihat^I; free indices inputs A,B,C / I,J,K by slot, "
                      "outputs D/L at zeta (E) and E/M at zeta' (E'); dummies F,G,H / N,P,Q",
           "verification (max abs dev of the symbolic networks vs chain.py, 10 theories)": {"n=1": w1, "n=2": w2},
           "B_1": {" ".join(w): {f"{E} {Ep}": [[str(c), f] for c, f in t] for (E, Ep), t in tab1[w].items()} for w in words1},
           "B_2": {" ".join(w): {f"{E} {Ep}": [[str(c), f] for c, f in t] for (E, Ep), t in tab2[w].items()} for w in words2},
           "nonzero triples": [" ".join(w) for w in nz2],
           "B_1 = eq:all-16-general network by network (symbolic, canonical renaming)": sym1,
           "convention": CH.CONVENTION}
    out["convention"] = CH.CONVENTION
    json.dump(out, open("q2_table" + CH.SUFFIX + ".json", "w"), indent=1)
    open("q2_general_table" + CH.SUFFIX + ".tex", "w").write(make_tex(tab2, nz2))
    return tab1, tab2


if __name__ == "__main__":
    main()
