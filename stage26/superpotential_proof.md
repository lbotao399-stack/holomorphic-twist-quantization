# Chiral-superpotential independence in the manuscript normalization

**Score item addressed: F1, from 2/4 to 4/4 within the repository's stated
flat perturbative, anomaly-free, massless cubic-superpotential scope.**
No write-up credit is requested.  The new mathematical ingredients are the
literal-action charge certificate and a constructive local contraction of
the positive-charge remainder.  The proof below replaces the dependence on
the historical, master-equation-fitted Stage 20/21 engine.

The antichiral superpotential is kept fixed throughout.  No claim that its
coefficients disappear is made.  The comparison and source-realization
hypotheses already retained in Stages 22–24 are also kept: the result here
does not remove the separate assumptions scored in A3, B1, or B4.

## 1. Exact statement

Let the matter fields take values in any finite-dimensional representation
of the compact semisimple gauge algebra allowed in Stage 22.  Let the
holomorphic and antiholomorphic cubic superpotential tensors be arbitrary
gauge-invariant tensors, with their couplings treated as independent formal
parameters.  Retain the auxiliary fields.  Use the source-corrected physical
action, spinor order, gauge fermion, and split propagator of
`stage23/manuscript_cubic.py` and `stage23/manuscript_free.py`.

For every finite polynomial source built from the completed physical BPS
letters

\[
c,\qquad f_{++},\qquad \bar\phi_I,\qquad
\psi_+^I+i\sqrt2\,\bar F^{\ddagger I},
\]

and any finite number of covariant derivatives \(D_{+\dot a}\), there is a
local choice of the renormalized source completion in which the induced
coefficients \(Q_n\), at every loop order, are unchanged when the chiral
superpotential \(W\) is set to zero while \(\bar W\) is kept fixed.  All
original fields and antifields are retained in proving this statement.
Any local \(W\)-dependent remainder has strictly positive charge and is
removed by the explicit contracting recursion in Section 4.

This is a statement about the completed physical operators and their
matched charge-zero density.  A raw standard-gauge component polynomial
can contain additional terms.  The standard gauge is reached by the
already constructed gauge transport, not by applying the split-gauge
selection rule to its nonneutral propagators.

## 2. Complete charge accounting in the original action

Use the Stage 20 charge \(\chi\), now on the manuscript's original
coordinates.  Each \(\phi^I\) and \(\psi_-^I\) has charge \(+1\);
their antifields \(\phi_I^\ddagger\) and
\(\psi_-^{\ddagger}{}_I\) have charge \(-1\).  Every other
coordinate, every spacetime derivative, and every coupling has charge zero.
Charges add in a field monomial.  The assignment is identical in each
matter/flavour block and is the identity on representation indices.

The complete cubic support is

| action sector | charge 0 | charge 1 | charge 2 |
|---|---:|---:|---:|
| pure gauge | 255 | 0 | 0 |
| gauge–matter | 132 | 72 | 0 |
| \(W\) | 0 | 0 | 9 |
| \(\bar W\) | 9 | 0 | 0 |

These are all 477 monomials at the three distinct symbolic momentum slots
of the direct action certificate.  Before selecting those slots, the
quadratic action has 285 charge-zero and 18 charge-one monomials.  Its
40 coordinate variations independently equal the manuscript free matrix.

These numerical counts are a reproducible census, not the argument for
arbitrary representations.  The representation-free reason is the complete
field-type list in the action:

* gauge terms have charge zero;
* scalar kinetic interactions, the \(D\bar\phi\phi\) term and the
  \(\bar\lambda\bar\psi\phi\) Yukawa term have charge one;
* the two components of the fermion kinetic and
  \(\bar\phi\lambda\psi\) Yukawa interactions have charge zero or one;
* the rigid-supersymmetry antifield couplings have charge zero or one;
* every gauge BRST coupling of a matter coordinate with its antifield has
  charge zero;
* \(F^I\partial_IW\) and
  \(\tfrac12\epsilon^{ab}\psi_a^I\psi_b^J\partial_I\partial_JW\)
  have charge two for cubic \(W\);
* every \(\bar W\) term has charge zero.

The auxiliary fields have not been eliminated.  Thus the only classical
quartic vertices are the gauge quartic and the covariant scalar-kinetic
seagull; their charges are respectively zero and one, as proved directly
in `stage22/quartic-vertex-check.tex`.  There is no omitted
\(W\bar W\) scalar quartic in this presentation.  The gauge fermion is
quadratic and its shifts do not alter these statements.

Every ordinary split contraction is neutral.  The certificate evaluates
every one of the \(40^2=1600\) ordered coordinate pairs for each of the
heat, contact, holomorphic, full split, and standard operators.  It obtains

| operator | nonzero pairs | nonneutral pairs |
|---|---:|---:|
| marked BV heat operator | 40 | 0 |
| contact \(h\) | 21 | 0 |
| holomorphic part | 44 | 0 |
| full split operator | 57 | 0 |
| standard operator, negative control | 43 | 6 |

The only charged ordinary contact pairs are
\(\psi_-^I\) with \(\phi_I^\ddagger\), in the two endpoint
orders.  Their coefficients are \(i/\sqrt2\) and \(-i/\sqrt2\),
before the scalar heat factors.  The marked heat operator pairs a field
with its own antifield, also neutrally.  These facts hold at unrestricted
four-momentum and for the actual difference-of-Gaussians contact kernel;
no delta-function replacement at finite cutoff is used.

All free operators act on matter representation indices as the identity
or its dual pairing.  Therefore the charge statement holds for every
representation without evaluating or dividing by a special colour factor.
It also holds with any number of flavours and arbitrary invariant
superpotential tensors.  Gauge invariance of those tensors is needed for
the action and its master equation, not for a cancellation between colour
samples in this argument.

In a complete Wick contraction, each internal edge removes two endpoint
charges whose sum is zero.  Consequently

\[
\chi(\text{remaining original fields})
=\sum_{\text{vertices}}\chi(\text{vertex}).
\]

Every source polynomial specified in Section 1 has charge zero, including
all connection terms in \(D_{+\dot a}\) and the nonlinear part of
\(f_{++}\).  A graph containing a \(W\) vertex therefore cannot
contribute to a charge-zero output.  This proof permits repeated edges,
self-edges, arbitrary loop number, arbitrary derivative order, disconnected
source contact graphs, and arbitrary placements of marked heat edges.

## 3. Exact physical primitive, including its gauge coupling

The full off-shell chosen supersymmetry acts on the relevant fields by

\[
Q_-\phi^I=-i\sqrt2\,\psi_-^I,
\qquad Q_-\psi_+^I=i\sqrt2\,F^I.
\]

The gauge part is added by the original BRST transformations.  Gauge
invariance of \(W\) makes \(\psi_+^I\partial_IW\) invariant, so its
gauge variation vanishes at every value of \(g\).  The graded product rule
then gives, with the manuscript's original numerical coefficients,

\[
\begin{aligned}
(Q_{\mathrm{BV}}+Q_-)
 \left(-\frac{i}{\sqrt2}\,\psi_+^I\partial_IW\right)
&=-\frac{i}{\sqrt2}
 \left(i\sqrt2 F^I\partial_IW
       +i\sqrt2\psi_+^I\psi_-^J\partial_I\partial_JW\right)\\
&=F^I\partial_IW
  +\frac12\epsilon^{ab}\psi_a^I\psi_b^J
       \partial_I\partial_JW.
\end{aligned}
\]

Here \(Q_{\mathrm{BV}}+Q_-\) denotes the full classical twisted BV
differential, including the gauge part; on a field-only polynomial its
antifield-equation terms do not contribute.  The last equality uses the
symmetry of \(\partial_I\partial_JW\) and the fermionic ordering of the
two spinors.

The primitive has no antifields.  Its BV Laplacian and its antibrackets
with both superpotential actions vanish identically.  The direct engine
checks this equality for the nonzero invariant cubic reference tensor,
with zero residual, and independently checks its full gauge variation.
Reversing the odd Leibniz signs produces 24 nonzero residual monomials;
the primitive test is therefore sensitive to the needed sign.

These identities also exhibit the terminating *classical* canonical
change that removes the chiral superpotential.  They are not used to
identify a bare local canonical bracket with a smoothed finite-scale
bracket: finite-scale renormalization is controlled by the neutral Wick
operators and the local recursion below.

## 4. The positive-charge remainder has an explicit local contraction

Write \(Q_{\rm lin}^{(0)}\) for the part of the original free
differential that preserves \(\chi\).  On the four charged coordinates
its complete action is

\[
\begin{aligned}
Q_{\rm lin}^{(0)}\phi^I&=-i\sqrt2\,\psi_-^I,&
Q_{\rm lin}^{(0)}\psi_-^I&=0,\\
Q_{\rm lin}^{(0)}\psi_-^{\ddagger}{}_I
 &=-i\sqrt2\,\phi_I^\ddagger,&
Q_{\rm lin}^{(0)}\phi_I^\ddagger&=0.
\end{aligned}
\]

The remaining free terms either preserve charge on the neutral
coordinates or increase it.  This is checked on every original coordinate
with all momentum components symbolic.

The Stage 20 doublet homotopy \(\rho\) is now fixed with its exact
manuscript normalization:

\[
\rho\psi_-^I=\frac{i}{\sqrt2}\phi^I,
\qquad
\rho\phi_I^\ddagger=\frac{i}{\sqrt2}\psi_-^{\ddagger}{}_I,
\]

and it vanishes on all other original coordinates.  It extends by the
odd Leibniz rule to polynomials and by commuting with each spacetime
derivative to arbitrary jets.  Let \(N\) count occurrences of the four
charged coordinates and all their jets.  On the *full* original algebra,

\[
Q_{\rm lin}^{(0)}\rho+\rho Q_{\rm lin}^{(0)}=N.
\]

The left-hand side is an even derivation, so verification on every
generator proves the identity at every polynomial degree.  On positive
charge, \(N\ge\chi>0\), and division by the positive integer \(N\)
is defined monomial by monomial.  It is local and commutes with total
derivatives.  Hence the identity also holds on local functionals modulo
integration by parts; no inverse spacetime derivative is introduced.

The rest of \(Q_{\rm lin}\) strictly increases charge.  Its contraction
is obtained by the finite series

\[
\frac{\rho}{N}
\sum_{j\ge0}
\left[-\bigl(Q_{\rm lin}-Q_{\rm lin}^{(0)}\bigr)
             \frac{\rho}{N}\right]^j.
\]

For a polynomial of field degree \(r\), every term retains field degree
\(r\), while each factor inside the sum increases charge.  Since
\(\chi\le r\), the series terminates.  All coefficients are finite
polynomials in momenta, so it preserves locality.  The program replays the
full free contraction identity on all **202 positive-charge chiral
polynomials through degree three**, including neutral chiral coordinates,
with every momentum component symbolic.  The proof for arbitrary degree
is the terminating-series identity, not extrapolation from those tests.

Finally include the interactions as formal power series in their
couplings.  Each interacting term has nonnegative charge.  Apply the
same contracting recursion order by order in the interaction ideal:
the remaining correction has one higher formal interaction order at
each step.  At any specified formal order only finitely many iterations
occur, and each iteration is local.  Thus the full classical local
differential has no cohomology in strictly positive charge.  This proof
does not assume that charged field number commutes with the interacting
differential; it uses the free doublet identity and the formal interaction
filtration separately.

## 5. Counterterms, quantum corrections, and the source completion

Start from the already constructed \(W=0\) quantization in the stated
admissible sector.  Every graph-built subtraction preserves charge:
Wick contractions are neutral, and Taylor subtraction, differentiation
in momenta and extraction of the local cutoff coefficient do not change
the original field types.  A subtraction involving at least one cubic
\(W\) vertex consequently has charge at least two.

At the next quantum-master-equation order, subtract the corresponding
\(W=0\) identity.  The local difference has positive charge and is closed
for the preceding classical differential by the master-equation
consistency identity.  Apply the local contraction of Section 4 to choose
the restoring counterterm with positive charge.  Induction gives a
quantization whose charge-zero part is identical to the one at \(W=0\).
The same argument applies to the local consistency equations obtained by
differentiating the finite source action.  The required locality of those
equations is precisely the source-locality input retained in Stage 22;
it is not inferred here from the bulk graph census.

For completeness, the iterative removal can be stated without suppressing
the residual terms.  At any fixed loop and formal interaction order:

1. Compute the positive-charge difference of the two completed source
   equations using all original fields.
2. Apply the finite free contraction displayed in Section 4 to that
   difference.
3. Add its negative to the corresponding local source completion.
4. The old-order difference cancels exactly.  Compute the new difference,
   which has higher formal interaction or loop order and still positive
   charge, and repeat.

At each finite order this is a finite sequence of explicit local
operators.  It produces the \(W\)-dependent contractible remainder;
there is no appeal to an unspecified inverse on cohomology.
The neutral component of the Ward differential and therefore every
matched \(Q_n\) stays fixed.  No expansion of internal colour tensors or
restriction of internal component fields is required.

This gives the needed all-loop extension of the manuscript-normalized
\(W=0\) result for arbitrary cubic invariant matter tensors.  Once the
completed operators are transported to the standard gauge using the
existing comparison, the same statement holds for their matched physical
supercharge.  It does not assert literal equality of unmatched raw
standard-gauge coefficients.

## 6. Exact replay, extensions, and retained boundaries

Run

```bash
python stage26/superpotential_charge.py
```

The output `superpotential_charge.json` records **31 passing grouped
checks**, the 477-term action census, five complete 1600-pair contraction
tables, 40 independent action variations, the 202-polynomial homotopy
replay, eight original-field marked bubbles, and nonzero standard-gauge,
homotopy-normalization and odd-Leibniz controls.  The eight marked
\(W\)-bubble outputs are zero in the reference tensor realization;
the all-loop theorem uses charge conservation and the local contraction,
not those reference zeros.  Input hashes record the exact action and free
matrix sources.

The same charge argument applies to a quadratic chiral superpotential
treated as a formal mass perturbation: its two field types
\(F\phi\) and \(\psi_+\psi_-\) both have charge one.  This is an
extension of the chiral-superpotential selection rule; it is not a claim
that the massless fan formula remains the complete formula after a
nonzero antiholomorphic mass is added.  A linear superpotential has
charge zero and requires a specified expansion vacuum; no tadpole or
nonstationary-vacuum conclusion is included.

Arbitrary source vertices containing negative-charge fields are not
covered.  Neither the unrestricted all-source cancellation in B4 nor the
removal of the relative-BRST assumptions in B1 is claimed.  The result
also adds no assertion about curved space, abelian factors,
nonperturbative physics, or the enhanced \(\mathcal N=4\) reality and
adjointness conditions.  These boundaries leave the original rubric
unchanged while completing precisely the manuscript-normalization gap
listed under F1.
