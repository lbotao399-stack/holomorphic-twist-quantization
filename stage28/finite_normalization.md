# Fixing the finite antifield contribution to the derivative calculation

This note closes a specific normalization issue in
[the derivative calculation](derivative_theorem.md). Finite antifield
counterterms can have a nonzero field output. They cannot be discarded
merely because the requested output has antifield degree zero.

## 1. The relevant coefficients

Keep the original completed field strength, its gaugino antifield, and
the original barred gauginos. At one loop and coupling degree two, let
\(b\) denote the finite coefficient multiplying the original gaugino
kinetic action. Let \(r_V\) denote the finite coefficient multiplying
the original term \(V^{\ddagger\mu}Q_-V_\mu\). Both are coefficients of
\(\hbar\); their coupling degree two is understood. They may be chosen
separately for each simple gauge factor.

In a Lorentz-covariant normalization, dimensional analysis and the
original chiral supersymmetry ghost leave only this vector-antifield
term acting on the field part of the sources in the declared two-field
channels. A change of the barred-gaugino transformation with the same
ghost is excluded by its dotted spinor index: the dimension-two field
strength and auxiliary field multiply the undotted supersymmetry ghost.
Other gaugino or auxiliary antifields have no corresponding field in
these source factors. Terms with two antifields leave at least one
antifield. The free kinetic term can act on the gaugino antifield in
the completed field strength; its coefficient is \(b\). A correction
to an interaction vertex contributes first at coupling degree three.

The surviving vector-antifield bracket is not zero. In the exact
manuscript conventions,

\[
Q_-f_{++}^{\mathrm{field}}
=-(C\gamma^\mu\partial_\mu\Lambda)_{\lambda_-}.
\tag{1}
\]

The four-component notation here is exactly that of Stage 25; the
right side is the original gaugino equation-of-motion polynomial,
which is retained, not imposed. The program checks (1) in all sixteen
momentum/spinor entries. For a pair of field strengths, a term with
coefficient \(r_V\) therefore contributes

\[
-r_V\left[
(C\gamma^\mu\partial_\mu\Lambda)^A_{\lambda_-}
 f_{++}^{B,\mathrm{field}}
+f_{++}^{A,\mathrm{field}}
 (C\gamma^\mu\partial_\mu\Lambda)^B_{\lambda_-}
\right].
\tag{2}
\]

For a field strength and a barred gaugino it contributes

\[
-r_V(C\gamma^\mu\partial_\mu\Lambda)^A_{\lambda_-}
\bar\lambda^B_{\dot a}.
\tag{3}
\]

Ordered derivatives differentiate these original polynomials. Varying
a connection supplies an additional power of \(g\), so it does not
change (2) or (3) at coupling degree two.

## 2. The simultaneous normalization is attainable

Start from any full one-loop restored action furnished by the
anomaly-free existence theorem used in Stage 22. This input concerns
the complete extended action, not only its antifield-free Ward identity.
One may add an infinitesimal canonical field change, together with
a coupling redefinition, without spoiling its order-one master equation.
Write \(\alpha\) and \(\beta\) for the two finite coefficients of that
change, again at loop degree one and coupling degree two:

\[
\begin{gathered}
V_\mu\mapsto e^{\hbar\alpha}V_\mu,
\qquad \Lambda\mapsto e^{\hbar\beta}\Lambda,
\qquad c\mapsto e^{\hbar\alpha}c,
\qquad g\mapsto e^{-\hbar\alpha}g,\\
\Phi^\ddagger\mapsto
e^{-\hbar\,\mathrm{weight}(\Phi)}\Phi^\ddagger.
\end{gathered}
\tag{4}
\]

The weight in the last line is the exponent assigned to that original
field in (4). This inverse change preserves every original
Batalin–Vilkovisky pair, including the odd fields. It does not remove a
field or restrict a propagator. The simultaneous ghost and coupling
changes preserve the original gauge transformations: \(gc\), \(gV\)
and the vector-ghost derivative source have their original relative
coefficients. All interaction terms transform along with their kinetic
terms. Keeping only the free kinetic change would not give a canonical
counterterm.

Gauge fixing can be reapplied with the same original gauge fermion
after this change. Its induced local terms are included. Equivalently,
the nonminimal pair and the gauge parameter are transformed together;
one may then impose the same Feynman-gauge normalization. None of these
terms changes the two ghost-free output channels under discussion.

The coefficients transform as

\[
b\mapsto b+2\beta,
\qquad r_V\mapsto r_V+\beta-\alpha.
\tag{5}
\]

The determinant of this two-variable transformation is two. Hence the
explicit choice

\[
\beta=-\frac b2,
\qquad \alpha=r_V-\frac b2
\tag{6}
\]

imposes simultaneously

\[
\boxed{b=0,\qquad r_V=0.}
\tag{7}
\]

These are legitimate finite normalization conditions on the full
restored theory. They are not inferred from the vanishing of an
uncomputed diagram. If \(a\) is the initial finite gauge kinetic
coefficient, it becomes \(a+2r_V-b\). This note does not fix that
coefficient to the value obtained from the earlier antifield-free Ward
calculation; that value is unnecessary for the source bracket. Other
finite antifield coefficients may remain nonzero.

The proof uses only the existence of some full restored solution and
the explicitly invertible freedom (4). At one loop a canonical
counterterm changes the classical action by a closed local functional:
the graded Jacobi identity gives
\((S_0,(S_0,F))=\tfrac12((S_0,S_0),F)=0\).
The coupling change is closed by differentiating the classical master
equation with respect to \(g\). Consequently the complete restoration
is preserved, including the identities not used to fix (7).

## 3. Consequence and scope

With (7), the finite bulk antibracket in the stated order-\(g^2\)
field-output channels is zero. The original evanescent source and
action-breaking amplitudes therefore give the full coefficient in the
source prescription specified in the derivative theorem. Their
one-site equation-of-motion outputs remain present in the result.
In a different finite normalization, (2), (3), and the corresponding
kinetic-source bracket must be added.

This argument neither constructs every finite counterterm nor fixes
every source change. The source and classical-partner finite parts
must still be specified as in the derivative theorem. It also supplies
no higher-coupling or higher-loop amplitudes.

The certificate verifies all twenty-three original pure-SYM vertex
weights, all six original canonical pairs, the exact solution (6), and
the sixteen original spinor/momentum entries of (1):

```bash
python stage28/finite_normalization.py --check
```

For the distinction between restoring a field Ward identity and
restoring the symmetry algebra, see Hollik–Stöckinger,
[hep-ph/0103009, equations (24)–(29)](https://arxiv.org/pdf/hep-ph/0103009).
Their numerical counterterms are not imported here: their
anticommuting-\(\gamma_5\) prescription and eliminated auxiliary fields
differ from the present BMHV continuation.
