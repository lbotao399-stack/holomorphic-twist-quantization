# Pure scalar-pair local Ward zeros, with their nonzero ordinary insertions

In the same gaugeless renormalizable off-shell theory and finite source
prescription,

\[
\boxed{
s_1(\bar\phi_i\bar\phi_j)=0,
\qquad s_1(\phi^i\phi^j)=0
}
\tag{1}
\]

for the complete local coefficients with no external hatted tensor.
Their ordinary one-loop insertions are nonzero, and the continued
source map has evanescent poles.  Both are retained below.

## 1. Antichiral scalar pair

The original \(+y_{\ell mn}F^\ell\phi^m\phi^n/2\)
vertex has two scalar contractions with the source.  They give

\[
R^{(1)}(\bar\phi_i\bar\phi_j)
\big|_{y,F}
=y_{\ell ij}F^\ell
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
 \left(\frac{\mu^2}{p^2}\right)^\epsilon
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}.
\tag{2}
\]

Its source counterterm is
\(-y_{\ell ij}F^\ell/(16\pi^2\epsilon)\).
Both the full nonlocal amplitude and its counterterm have zero
chosen supersymmetry variation, because \(Q_0F^\ell=0\).
The classical partner of this scalar pair is zero.

The original two-holomorphic-Yukawa ordinary source triangle has
two scalar lines and one same-chirality fermion line.  Its open
hatted one-gamma numerator is retained.  Its ultraviolet degree is
minus one, and its finite kernel carries external hatted momentum.
It is not replaced by zero as a continued spinor tensor.

For the possible local scalar/fermion output, the independent original
action-breaking census finds only the holomorphic derivative breaking
with one holomorphic Yukawa.  In all four literal matchings the
derivative is on the external barred scalar; the remaining loop has
ultraviolet degree minus one.  The mass-breaking family has no
compatible original one-particle-irreducible cycle.  Thus neither
family supplies a local coefficient in (1).

## 2. Chiral scalar pair and its classical partner

The original antiholomorphic auxiliary vertex gives

\[
R^{(1)}(\phi^i\phi^j)
\big|_{\bar y,\bar F}
=\bar y^{ij\ell}\bar F_\ell
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
 \left(\frac{\mu^2}{p^2}\right)^\epsilon
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}.
\tag{3}
\]

Its counterterm is
\(-\bar y^{ij\ell}\bar F_\ell/(16\pi^2\epsilon)\).
The classical partner is nonzero:

\[
Q_0(\phi^i\phi^j)
=-i\sqrt2(\phi^i\psi_-^j+\phi^j\psi_-^i).
\tag{4}
\]

Each original \(\phi\psi_-\) source in (4), with the original
antiholomorphic Yukawa, has two Majorana matchings.  Its exact vector
bubble is

\[
\frac{i}{2}\bar y^{ij\ell}
 (0,1,0,0)\bar{\slashed p}\frac{1-\gamma_5}{2}\Psi_\ell
\int_k\frac1{k^2(k+p)^2}.
\tag{5}
\]

The two terms in (4) therefore give the ordinary partner insertion

\[
\sqrt2\bar y^{ij\ell}
 (0,1,0,0)\bar{\slashed p}\frac{1-\gamma_5}{2}\Psi_\ell
\int_k\frac1{k^2(k+p)^2}.
\tag{6}
\]

Equation (6) equals the full barred-derivative variation of (3).
The equality is checked for every original barred momentum index and
every output spinor entry, before pole subtraction.  It cancels the
nonlocal logarithm and the pole without a field equation.

The full continued variation also retains the nonzero hatted kernel

\[
\sqrt2\bar y^{ij\ell}
 (0,1,0,0)\hat{\slashed p}\frac{1+\gamma_5}{2}\Psi_\ell
\int_k\frac1{k^2(k+p)^2}.
\tag{7}
\]

This is also the direct original antiholomorphic derivative-breaking
bubble.  Its full open source pole is subtracted.  The exact
vector-bubble coefficient has no epsilon-dependent internal trace,
so it leaves no finite local coefficient without an external hatted
tensor.  The certificate checks that the open hatted row in (7) is
nonzero in one- and three-hat realizations; it is never replaced by
a constant-spinor scalar.

## 3. All remaining local candidates

For \(\phi^i\phi^j\), the two-cubic and one-mass candidate
triangles contain one hatted derivative numerator and one barred
fermion numerator.  Their exact ultraviolet angular tensor is
\(g_{\hat M\bar N}=0\).  The four additional matchings with
the derivative on an external barred scalar have negative ultraviolet
degree.  These are recorded separately in the independent field-species
census; they are not silently discarded by an external-momentum
choice.  The two mass-breaking vertices are checked separately.

For either scalar pair, three or more output fields have dimension
at least \(7/2\), exceeding the dimension \(5/2\) of its
supersymmetry variation.  Additional mass insertions likewise exceed
the possible local ultraviolet degree.  The linear superpotential
vertices have one dynamical leg and cannot lie on a one-particle-
irreducible cycle.  The original antifield vertices also have one
dynamical leg; their loop corrections give no bulk bracket with these
field-only scalar sources.  Independent homogeneous finite source
and partner counterterms are zero by the prescribed normalization.

Every original graph used here is a primitive one-loop cycle.
Deleting any of its edges breaks its only loop, including the cycles
with bilinear mass vertices.  There is no proper loop forest to omit.
The nonzero overall source poles are precisely the auxiliary and
open-hatted poles displayed above.

```bash
python stage30/chiral_scalar_pairs_chiral.py --check
```

The thirty-six exact checks retain both ordinary auxiliary bubbles,
the nonzero classical partner, the full barred-momentum cancellation,
the nonzero open hatted source pole, the independent derivative-position
census, every local original spinor tensor, and the primitive-forest
condition.  Equation (1) concerns these local gaugeless source
coefficients; it does not assert that their entire continued
one-loop insertion maps vanish.
