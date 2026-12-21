# Stage 69. All leading coupling terms in the ordinary BMHV projection

[Proof of exhaustion](COUNT.md) · [Component evaluator](ordinary.py) · [Comparison](compare.py) · [Composition](square.py) · [All physical degrees](../stage43/OPERATORS.md)

## 1. Exhaustion

Take the untwisted action with canonical vector and chiral kinetic terms, off-shell auxiliaries, sterile matter partners and polynomial $W,\bar W$ about the massless free theory. Use the Lorenz–Feynman inverse, the graph-generated [open pole and lower Ward insertion](../stage62/FORESTS.md#1-take-the-pole-on-open-indices), and the [Paper I external letters](../papers/I_dr_axiomatic/sections/s09_general.tex#L61-L70). Count one interaction degree for each $g$ and each coefficient of either potential. For $n\ge1$ the projected positive-loop Ward coefficient $s_n$ vanishes below degree $n+1$. At degree $n+1$ it acts on exactly $n+1$ slots, adds $2n$ plus derivatives, and has precisely the following possible terms. A representation, an odd repetition, or a vanishing moment can eliminate an allowed coefficient.

| Touched inputs, in any order | Projected outputs | Coupling | Direct ordinary vertices |
|---|---|---|---|
| $\widetilde f^{\,n+1}$ | $\mathfrak c\,\widetilde f$ | $g^{n+1}$ | [62](../stage62/README.md) |
| $\mathfrak c\,\widetilde f^{\,n}$ | $\mathfrak c\,\mathfrak c$ | $g^{n+1}$ | [63](../stage63/README.md) |
| $\bar\phi\,\widetilde f^{\,n}$ | $\mathfrak c\,\bar\phi$ | $g^{n+1}$ | [64](../stage64/README.md) |
| $\widetilde f^{\,n+1}$ | $\bar\phi\,\widetilde\psi_+$ | $g^{n+1}$ | [65](../stage65/README.md) |
| $\widetilde\psi_+\,\widetilde f^{\,n}$ | $\mathfrak c\,\widetilde\psi_+$ | $g^{n+1}$ | [66](../stage66/README.md) |
| $\widetilde\psi_+\bar\phi\,\widetilde f^{\,n-1}$ | $\mathfrak c\,\mathfrak c$ | $g^{n+1}$ | [67](../stage67/README.md) |
| $\widetilde\psi_+^{\,h+1}\widetilde f^{\,n-h}$ | $\mathfrak c^{\,h}\bar\phi^{\,K-1-h}$ | $g^n$ times a degree-$K$ coefficient of $\bar W$ | [68](../stage68/README.md) |

Powers stand for distinct tagged slots with arbitrary components and symmetric plus jets. In the last row $0\le h\le\min(n,K-1)$ and $K\ge3$. Exactly these kernels are the [holomorphic differential](../stage42/eft/COEFFICIENTS.md#2-slot-algorithm) after matching letters. For example, if a ghost occurs between $j$ curvatures on its left and $n-j$ on its right, transport the two outgoing gauge indices inwards by $C^U{}_{AV}$ for each curvature $A$. Join the transported indices $U,V$ by $C^D{}_{UV}$ for the input ghost $D$. The left and right factors before Fourier conversion are $(-4)^j4^{n-j}$. Multiplication by $(-1/2)^n$ and division by two for the two orientations give $2^{n-1}(-1)^{n-j}$ in the denominator $(16\pi^2)^n$. This is the oriented implementation of Stage 63 and does not require identifying the Lie algebra with its dual.

For higher interaction degree in the **same physical regulator**, [the general bound and incidence equality](COUNT.md#2-exact-incidence-equality) still apply to unfolded graphs. Off-shell components and corrections to the representative may be present. For example, see the [auxiliary term](../stage59/WZ.md) and [gauge subtraction](../stage57/README.md). For a matched basis use [the source map](../stage43/OPERATORS.md#3-which-composite-represents-a-holomorphic-word) at all orders. An undifferentiated open ghost is not a physical operator.

## 2. Reproduce a coefficient

From the repository root run `python3 stage69/check.py`. For a single example use

```sh
PYTHONPATH=stage69 python3 - <<'PY'
from ordinary import Ordinary, sp
g = sp.Symbol("g")
T = Ordinary({}, {(0,0,0):1,(0,1,1):-1}, {}, g)
word = (("beta",0,0,0), ("gamma",0,0,0))
print(T.act(1,word))
PY
```

In a letter tuple the species `c`, `b`, `gamma`, `beta` mean $\mathfrak c,\widetilde f,\bar\phi,\widetilde\psi_+$ respectively, followed by the component and the counts of $\partial_{+\dot+},\partial_{+\dot-}$. The constructor takes $C^A{}_{BD}$, $(t_A)^I{}_J$, actual monomial coefficients of $\bar W$ and $g$. The two tensor dictionaries use indices in the displayed order. The constructor in the example describes a pair of charges $1,-1$. With the sorted negative dotted derivative first the nonzero coefficient is
$$
 [s_1(\widetilde\psi_+{}^0\bar\phi_0)]_{\rm leading}
 =
 -\frac{i g^2}{16\sqrt2\,\pi^2}
 (\partial_{+\dot-}\mathfrak c^0)(\partial_{+\dot+}\mathfrak c^0).
$$
Here $0$ is a component label. The two assignments of the differentiated ghosts have already been combined. The evaluator returns the loop denominator, the coupling and the external conversion factors. At $n=0$ it differentiates the full classical rows by Leibniz. At $n\ge1$ it selects each subset of $n+1$ sites once, moves them to the front by their odd interchange sign, applies the ordered formulas and appends spectators.

## 3. Tests

* [Unreduced equations](selection.log) enumerate input multiplicities and solve for nonnegative output multiplicities through six loops, at most four potential vertices of valences two through six. Both Ward and unvaried insertions are checked.
* [Comparison](compare.log) uses the ordered Hessian engine with the same scalar moments. It checks 6,299 positive-loop coefficients including all species words through length four on two adjoint assignments, derivative terms at loops four and five and spectators in two oppositely charged doublets of $SU(2)\times U(1)$ with a singlet. The cubic and quartic coefficients are independent.
* [Composition](square.log) first tests 60 classical coefficients. For the doublets the potential is $y(\bar\phi_0\bar\phi_3-\bar\phi_1\bar\phi_2)\bar\phi_4+z(\bar\phi_0\bar\phi_3-\bar\phi_1\bar\phi_2)^2$. On $\widetilde\psi_+{}^4\widetilde\psi_+{}^0\widetilde\psi_+{}^3\widetilde f_3$ the supports of $s_j s_{3-j}$ in increasing $j$ are $56,72,72,8$, with zero sum of the four polynomials. For a single anomalous charge $+1$, the coefficient of the sorted pair of ghost derivatives in $(s_0s_1+s_1s_0)\widetilde f_0$ is $ig^3/(8\pi^2)$. This last test deliberately drops gauge anomaly cancellation.
