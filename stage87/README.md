# Strict lifted BV bracket with the original BMHV Gaussian

[Ordinary cut and both markings](../stage80/CUT.md) · [How to extract all orders](SUBTRACTION.md) · [An antifield cut in a covariant background](SCALAR.md) · [Fixed action convention](../papers/I_dr_axiomatic/sections/s02_axioms.tex)

## 1. Where the strict equality holds

Use the weight $e^{-S/\hbar}$ and [Paper I's right-left bracket and Laplacian](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L72-L83). Use four-dimensional field components and their canonically paired antifields. Embed them with complementary spinor and dual tests of identity evaluation. Lift all physical derivatives as barred derivatives. At each hatted coordinate copy the physical action density, allowing the component fields to depend on that coordinate. For an integrated density integrate also over the hatted coordinate. This is the fibrewise lift $\sharp$. The same choice of Darboux coordinates is understood on both sides of any gauge-fermion substitution.

Let $S$ be the four-dimensional physical Hamiltonian, with arbitrary BV terms, and $\mathcal O$ a field or antifield polynomial with its right test. Then
$$
 \boxed{\displaystyle
 \{S^\sharp,\mathcal O^\sharp\}_d-\{S,\mathcal O\}^\sharp=0 .}            \tag{1}
$$
A variational derivative of a lifted density differentiates only the physical component tests. Transposition in spacetime uses barred integrations by parts. The bracket contracts a test with its dual and the hatted delta identifies the two hatted arguments. No hatted differentiation or extra tensor trace remains. This proves (1) on the entire physical jet algebra, including covariant products. Keep the actual component tensors open before specialization. A general continuation of a spinor identity on already contracted $d$-dimensional tensors need not be this lift.

Write $S_{\rm tot}=S^\sharp+\mathcal E$ for the **given** ordinary BMHV action with all counterterms. $\mathcal E$ is the exact difference, including quadratic terms, regulator fields, changes of transformations and unassigned counterterms. It need not be evanescent coefficient by coefficient. The propagator is the inverse of the **full** continued quadratic form. The decomposition does not expand the hatted kinetic term as a small interaction. Equation (1) uses $S^\sharp$ as the Hamiltonian of the physical bracket. Replacing it by $S_{\rm tot}$ adds $\{\mathcal E,\mathcal O^\sharp\}_d$. Requiring that term to vanish for every canonical insertion prevents $\mathcal E$ from even changing the scalar kinetic operator, by [the variational derivative test](../stage80/LIFT.md#2-why-strictness-on-every-bv-insertion-is-stronger).

## 2. Put the regulator in the BV operator

The following conjugation is an identity on formal BV weights. For any polynomial $F$,
$$
 \boxed{\begin{aligned}
 e^{\mathcal E/\hbar}\hbar^2\Delta_d(e^{-\mathcal E/\hbar}F)
 &=\hbar^2\Delta_d F-\hbar\{\mathcal E,F\}_d\\
 &\quad+\left(\tfrac12\{\mathcal E,\mathcal E\}_d
                   -\hbar\Delta_d\mathcal E\right)F .
 \end{aligned}}                                                      \tag{2}
$$
Apply the BV product identity twice. This gives the displayed sign for an even $\mathcal E$. The square of the conjugated operator is zero by cancellation of consecutive exponentials. If $\mathcal E$ depends only on fields, the multiplication term vanishes and the correction is a first-order Hamiltonian derivation. In general keep the multiplication term. Dividing (2) by $\hbar^2$ can give an operator nonzero on $1$.

Now put the independent sources in $S$ and in the given total action. Thus $S_J$ includes the physical source vertices, and $\mathcal E_J=S_{{\rm tot},J}-S_J^\sharp$ includes every difference in insertion and collision counterterms. Apply (2) with this same $\mathcal E_J$ and $F=e^{-S_J^\sharp/\hbar}$. After division by $F$ the result is
$$
 \begin{aligned}
 &\left(\tfrac12\{S_J,S_J\}\right)^\sharp-\hbar\Delta_d S_J^\sharp\\
 &\quad+\underbrace{\{S_J^\sharp,\mathcal E_J\}_d+
    \tfrac12\{\mathcal E_J,\mathcal E_J\}_d-\hbar\Delta_d\mathcal E_J}
      _{\text{regulator contribution to the sourced master defect}}\\
 &=\tfrac12\{S_{{\rm tot},J},S_{{\rm tot},J}\}_d
          -\hbar\Delta_d S_{{\rm tot},J}.
 \end{aligned}                                                       \tag{3}
$$
In BMHV the two local Laplacians vanish by the polynomial loop of Paper I. The bracket between distinct test locations can contain a delta between tests and is retained. At linear source degree write $S_J=S+\mathcal O J$ and $\mathcal E_J=\mathcal E+\mathcal E_{\mathcal O}J$. The underbrace gives
$$
 \{\mathcal E,\mathcal O^\sharp\}_d+
 \{S_{\rm tot},\mathcal E_{\mathcal O}\}_d-\hbar\Delta_d\mathcal E_{\mathcal O}.
$$
This is where the insertion marking now resides. With a field-only regulator the source-independent multiplication term of (2) is zero, but the first term in this last line can still be nonzero. A **source-independent scalar defect** alone would miss it. The example in [SCALAR](SCALAR.md) has zero free bulk master defect at zero rigid ghost and a finite one-loop source coefficient.

Neither the physical continuation nor the measure used to compute a graph changes between the two organizations. In particular no regulator determinant or new propagator is introduced. [SUBTRACTION](SUBTRACTION.md) constructs the one residual to insert after the lower coefficients are known. No twist of the BMHV theory is used.

Run `python3 -B research.py check 87`. The tests use Euclidean momentum measure $d^d k/(2\pi)^d$ and the coupling in the covariant derivative of [the axiomatic source](../papers/I_dr_axiomatic/sections/s09_general.tex). In the [geometric convention](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/14875fceb66070373ea94358e13ecc13abcd10fd/papers/I_dr_arxiv/sec02_setup.tex#L48-L54) use the same connection and endomorphism as operators. The geometric $V,D$ equal $gV,gD$ of the cited axiomatic formulas.

[Plane-wave and constant-connection calculations](MOMENTS.md) give independent ordinary residue tests. [defect.py](defect.py) verifies the graded conjugation, the linear test variation and the residual consistency equation with two canonical pairs and a nonlinear bare map. That algebra test keeps even the local Laplacian. [Results](check.log).
