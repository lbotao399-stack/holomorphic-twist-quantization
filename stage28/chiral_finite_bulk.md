# Finite bulk terms in the leading field-strength-cubic channel

For the original zero-derivative source
\(\mathfrak f^A\mathfrak f^B\mathfrak f^C\), its antifield-degree-zero
\(\Lambda,V\) output, loop degree two and coupling degree \(g^3\),
the finite **ordinary-action insertions and direct completed-source
antibrackets** have zero remaining graphs in the original massless
Feynman-gauge prescription. The proof allows independent barred and
hatted finite coefficients, including regular positive powers of
\(\epsilon\).

This is not an argument that finite antifield counterterms always have
zero brackets. The separate insertion
\((S_d,S_{\rm fin}^{(1)})\otimes\mathfrak f^3\) must also be checked;
its tensor calculation is in
[two_loop_delta_counterterms.md](two_loop_delta_counterterms.md). Finite
source and classical-partner normalization, proper source/contact
counterterms and the lower-source recovery terms remain separate.

## 1. Finite ordinary-action insertions

The ordinary minimal-subtraction result in
[two_loop_bulk_forests.md](two_loop_bulk_forests.md) used the
full-dimensional kinetic tensor. Here equality of its barred and hatted
coefficients is unnecessary.

Temporarily write the original barred and hatted slashes as
\(\bar{\slashed k}\) and \(\hat{\slashed k}\), with

\[
\bar{\slashed k}^{2}=-\bar k^2,
\qquad \hat{\slashed k}^{2}=-\hat k^2,
\qquad
\{\bar{\slashed k},\hat{\slashed k}\}=0.
\]

The exact open Clifford identities are

\[
\begin{aligned}
(\bar{\slashed k}+\hat{\slashed k})
 \bar{\slashed k}
(\bar{\slashed k}+\hat{\slashed k})
&=(\hat k^2-\bar k^2)\bar{\slashed k}
 -2\bar k^2\hat{\slashed k},\\
(\bar{\slashed k}+\hat{\slashed k})
 \hat{\slashed k}
(\bar{\slashed k}+\hat{\slashed k})
&=(\bar k^2-\hat k^2)\hat{\slashed k}
 -2\hat k^2\bar{\slashed k}.
\end{aligned}
\tag{1}
\]

Multiplying by the original evanescent source on the left and the
original field-strength vector on the right, the even-hatted terms
are scalar multiples of

\[
\left[C_d\gamma^\mu\right]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(p-k)}
     {\delta V^\mu(p-k)}=0.
\tag{2}
\]

The remaining terms have odd hatted loop momentum. Their scalar
denominators are even because the complete graph has physical external
momentum. They integrate to zero. The nonzero odd row is retained in
the calculation before this integration argument. No terminal hatted
spinor contraction is used.

The most general symmetric vector two-point kernel covariant under
the barred and hatted rotation groups has independent coefficients in
the following tensors:

| block | allowed degree-two tensors |
|---|---|
| barred–barred | \(\bar k^2\bar\delta_{\mu\nu}\), \(\hat k^2\bar\delta_{\mu\nu}\), \(\bar k_\mu\bar k_\nu\) |
| barred–hatted | \(\bar k_\mu\hat k_n\) |
| hatted–hatted | \(\bar k^2\hat\delta_{mn}\), \(\hat k^2\hat\delta_{mn}\), \(\hat k_m\hat k_n\) |

The original linear field strength is transverse in its barred
momentum. Consequently every longitudinal or mixed contribution
vanishes when attached to that source. The remaining vector insertion
only changes the scalar weight multiplying (2). This also checks the
nonlinear evanescent source: its hatted vector attaches to a mixed
two-point tensor proportional to

\[
\hat k_m\bar k_\nu
\frac{\delta\mathfrak f_{\rm lin}(k)}{\delta V_\nu(k)}=0.
\tag{3}
\]

A finite local gaugino–vector vertex has no momentum dependence. With
its vector leg attached to the original source, the barred Clifford
tensors are \(\gamma_\mu\) and, if retained, \(\gamma_\mu\gamma_5\).
The same even-hatted row vanishes for each tensor separately. Thus the
proof does not need to decide the additional Majorana restriction on
the second tensor. A hatted vector vertex cannot attach to a barred
linear field-strength leg.

The field and coupling census is exhaustive at the specified order:

| source coupling degree | one-loop finite bulk term | other ordinary vertex |
|---:|---|---|
| 0 | quadratic, degree 2 | cubic, degree 1 |
| 0 | cubic, degree 3 | none |
| 1 | quadratic, degree 2 | none |

The program matches all original field species and tests connectivity
after deleting every internal edge. A vector cubic leaves the original
evanescent source fermion external and therefore has zero external
hatted derivative. The ordinary ghost candidates have no appropriate
one-particle-irreducible graph. Pure-SYM auxiliary fields have no
interaction or source leg that could enter these graphs.

The other action-principle family starts with
\(\Delta_0\) of species \(\Lambda\Lambda\Lambda\) and coupling
degree one. A finite quadratic counterterm uses the remaining two
powers of \(g\), but cannot connect this insertion to the three
vector source legs. The explicit species census gives zero connected
one-particle-irreducible graphs for all ordinary quadratic types.

## 2. Direct brackets with the completed original source

Each original field-strength factor contains its gaugino antifield.
A finite bulk antibracket can act on that factor and must be retained
before the requested antifield degree is selected.

The complete degree-zero possibilities are as follows.

| finite bulk term | resulting source term | remaining one-loop graph at degree \(g^3\) |
|---|---|---|
| barred or hatted gaugino kinetic term | \(\partial\Lambda\,\mathfrak f\mathfrak f\) | one gaugino–vector bubble |
| \(V^\ddagger Q_-V\) | the barred kinetic row and nonlinear four-field terms | the same bubble, or a source-only tadpole |
| gaugino–vector interaction | \(\Lambda V\mathfrak f\mathfrak f\) | a source-only tadpole |
| \(\Lambda^\ddagger Q_-\Lambda\), \(D^\ddagger Q_-D\) | no matching degree-zero source bracket | none |
| ordinary gauge-BRST antifield term | a derivative-ghost term, or \(cVVV\) at its first nonzero coupling degree | zero linear term, or a bridge and tadpole |
| two or more antifields | a term with at least one remaining antifield | no degree-zero output |

For the first two rows, the one-loop bubble has respectively the
original numerator

\[
\left[C_d\bar{\slashed k}
 (\bar{\slashed k}+\hat{\slashed k})\gamma^\mu
\right]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(p-k)}{\delta V^\mu(p-k)}
\]

or the expression with the initial barred slash replaced by a hatted
slash. Its even-hatted part is again (2) times a scalar. Its odd-hatted
part integrates to zero. These identities hold before expanding in
\(\epsilon\), so positive-epsilon finite coefficients do not create
an omitted residue.

The source-only graphs have one massless propagator and polynomial
numerators. Every coefficient is scaleless, including terms with
external derivatives in the numerator. They vanish in the declared
original massless prescription.

The ordinary gauge-BRST derivative term is zero because the linear
field-strength tensor is transverse. Its first possible nonzero
source term has species \(cVVV\) and degree \(g^3\). At this coupling
degree the only conversion to an external gaugino is the original
quadratic \(\bar c\)-gaugino rigid-ghost mixing. That graph contains
a bridge and a source tadpole; it is not one-particle irreducible.
This exclusion is checked by slot matching.

The nonminimal finite rigid-ghost mixing can leave a \(\bar c\)
when a source antifield is differentiated. Ordinary ghost vertices
cannot convert it into the requested physical gaugino. A second
rigid-ghost mixing has the wrong rigid-ghost degree. A bulk term with
another antifield retains it after the single antibracket; original
propagators do not contract antifields.

These graph zeros are stronger than merely imposing \(b=r_V=0\).
The normalization lemma remains necessary for the previously stated
one-loop two-field source coefficients. It is not being replaced by a
claim that all finite antifield brackets vanish.

## 3. Higher local bulk terms and the remaining scope

In the original massless renormalizable theory, a loop-two bulk
counterterm with two, three or four fields first has coupling degree
four, five or six. The quadratic product of loop-one counterterms in
the master equation starts at degree four. None supplies a local
degree-three term here. This power count does not apply to source
counterterms, whose operator-mixing degree is different.

The finite field-strength and gaugino-antifield supersymmetry
coefficients need not vanish separately. For example, if the finite
coefficient of the original gaugino-antifield field-strength
transformation is called \(r_\lambda\), the field Ward combination
is

\[
a+r_V-b-r_\lambda.
\]

It is unchanged by the canonical change in
[finite_normalization.md](finite_normalization.md), because its four
shifts are \(2\alpha,\beta-\alpha,2\beta,\alpha-\beta\).
The conditions \(b=r_V=0\) alone therefore do not remove the separate
double insertion \((S_d,S_{\rm fin}^{(1)})\otimes\mathfrak f^3\).
Its quadratic and cubic tensors require the independent calculation
in [two_loop_delta_counterterms.md](two_loop_delta_counterterms.md).
That packet finds zero for all five quadratic and all eight cubic
allowed tensors. The separate review
[chiral_delta_review.py](chiral_delta_review.py) checks 248 additional
entries: it constructs the rank-three Clifford matrices by literal
antisymmetrization, evaluates the cubic Gaussian average with the
differential heat operator, and sews each quadratic basis element in
complete eight- and sixteen-dimensional Clifford matrices with every
output spinor left open. Its certificate is
[chiral_delta_review.json](chiral_delta_review.json).

Finite source changes, finite classical-partner changes, proper
source/contact subtractions and the lower insertion
\(R^{(1)}s_1\mathcal O\) are not ordinary bulk terms and are not set
to zero by this note. No assertion is made about other input words,
ordered derivative words, higher coupling degrees or antifield
outputs.

The 846-check certificate retains all open spinor entries in one- and
three-hat matrix realizations and every split-vector block. Its formal
dimension proof is the Clifford algebra (1), independently of those
matrix checks.

```bash
python stage28/chiral_finite_bulk.py --check
```
