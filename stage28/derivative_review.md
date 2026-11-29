# Independent review of the ordered-derivative calculation

## Verdict and exact scope

The calculation is supported for the one-loop, antifield-degree-zero
outputs of the original completed field strength and barred-gaugino
source pairs, at coupling degrees one and two, with arbitrary finite
ordered words in the original \(D_{+\dot a}\). The finite normalization
is \(b=r_V=0\) as constructed in
[finite_normalization.md](finite_normalization.md), together with the
source and partner finite prescription stated in
[derivative_theorem.md](derivative_theorem.md). All original external
momentum, colour and physical spinor/vector coordinates are retained.

This review does not certify higher antifield degree, the complete
higher-ghost source differential, coupling degree three, or a two-loop
charge. The proof of the derivative extension is an algebraic bound;
it is not an extrapolation from a finite list of derivative samples.

After the final isolated regeneration, every one of the fourteen
raw files contains the per-branch degree metadata. I verified those
bounds and replayed all 957 support checks, comparing the generated
certificate byte for byte without rewriting it. All passed.

## Integration and the absence of missing finite terms

The independent review covered `exact_fp_engine.py`,
`derivative_q1.py`, `derivative_taylor_replay.py`,
`derivative_density.py`, `derivative_checks.py`, and their complete
arrays. The Feynman-parameter engine retains the full shifted
denominator polynomial. For a graph with \(n\) denominators and
angular rank \(2t\), its pole is

\[
\frac{1}{16\pi^2\epsilon}\,
\frac{(-1)^{t+2-n}}{2^t(t+2-n)!}
\Delta^{t+2-n},\qquad t+2-n\geq0.
\]

The angular denominator cancels the radial rising factorial exactly.
In particular the positive powers of \(\Delta\) cannot be omitted
for unrestricted external momenta. They are present in the raw
calculation, including powers one and two in the field-strength pair.

Extracting minus twice the coefficient of \(d-4\) gives the local
finite term here because the non-evanescent insertion vanishes before
integration. For the field-strength variation every contributing
term contains hatted structure. For the action breaking, the original
four-dimensional three-fermion Fierz tensor has all 64 entries zero
after its required complete slot symmetrization. Thus this use of the
pole numerator does not discard a radial finite contribution left by
an accidental cancellation of ordinary poles between ranks.

The denominator-Taylor replay uses a different integration method and
the same original action and Wick enumeration. Its certificate has
twelve comparison groups: the ordinary pole and the coefficient of
\(d-4\), separately for each insertion mechanism and each of the
three nonzero channels. The complete nonzero polynomial comparisons
number \(32+10+4+10+4=60\). This is an independent integration check,
not an independent derivation of the action vertices or Wick rules.

## Ordered derivatives and source terms

For a fixed input word, an order-\(g\) connection at position \(k\)
is differentiated by all derivatives to its left, while derivatives
to its right act only on the original source field. The position
sum in `ordered_word_moment` implements that literal rule. Its
antisymmetric two-derivative difference contains the original
linear curvature term. The test of ordered words is consequently
sensitive to replacing them incorrectly by a symmetric exponential.

The two vectors with spinor indices \(+\dot a\) have zero mutual
Euclidean contraction as an exact identity of the original sigma
matrices. No condition on an external momentum follows or is used.
Therefore a loop momentum introduced by a derivative must contract
with a barred loop momentum already in the original numerator. The
retained source and vertex field structures have at most two such
momenta in an evanescent branch. The runner checks this bound before
performing the angular integral. This justifies degree two in the
loop exponential for every finite input word, irrespective of the
word length.

The raw sums further show that every explicit connection axis and
every positive loop-exponential axis cancels as a complete tensor at
each retained routing signature. Only the shifted source momenta
remain. This stronger result explains why the compact density can
evaluate an arbitrary ordered word without reconstructing any
discarded connection contribution.

Source vertices already of coupling degree two have four field
slots. At total coupling degree two, one loop and two outputs, they
leave no bulk interaction vertex. Their graphs are self-contractions
at the local source, with one massless denominator and a polynomial
numerator for each finite derivative word. All external momenta are
attached at that same source; the loop integral is scaleless.
This covers two connections, a connection on a nonlinear source
factor, and two nonlinear field-strength factors. These omitted
terms are zero coefficient by coefficient; no finite separated-point
generating function is substituted for the local jet calculation.

The ghost-pair, quartic-vector and free-auxiliary exclusions have
also been checked against the species census. The claim concerns
the one-particle-irreducible local insertion; ordinary external trees
are not additional local charge coefficients.

## Independent output checks and a corrected sign

I integrated the compact density directly over
\(0\leq x_1\leq1\), \(0\leq x_2\leq1-x_1\), without calling
the repository's Dirichlet integration function. All 128 entries of
the displayed field-strength–barred-gaugino formula were checked:
two input dotted components, four colour structures, and all
\(4\times4\) external Majorana coordinates, including zeros.

This check caught and corrected a sign in the displayed second
cross-colour term. The tensor contains

\[
\frac13F_{ACx}F_{BDx}\epsilon_{\dot c\dot d}
 (u_{+\dot a}+2v_{+\dot a})
+\frac13F_{ADx}F_{BCx}\epsilon_{\dot c\dot d}
 (2u_{+\dot a}+v_{+\dot a}).
\]

The plus sign is required for both input dotted components and for
antisymmetry under exchange of the two external fermions. The raw
arrays already had this sign; the error was in the displayed formula.
The one-site terms in that formula match the arrays and are retained.

I also checked the later explicit field-strength-pair density table
before integration. Substituting the original sigma matrices for
\(V_{+\dot b}\) reproduces all four colour rows and all sixteen
original gaugino/vector coordinates in each row: 64 full polynomial
identities in the eight external momenta and both independent
simplex parameters. The rewriting in spinor indices retains every
original vector entry.

As a separate nonzero-jet check, I multiplied every compact-density
entry by the exact source-momentum factors for the three derivatives
with input words \((0,1)\) and \((1)\), and performed direct
polynomial integration on the simplex. Here 0 and 1 are the two
original dotted components, exactly as in the executable interface.
The results agree with `evaluate_words` on the original uncombined
raw signatures in all \(32+8+8=48\) nonzero tensor entries. Replacing
the first input word by \((1,0)\) gives the same final entries, as
predicted by the previously computed connection cancellations.
This numerical-length check is additional to the all-word proof.

## Finite antifield normalization: issue found and resolved

An earlier draft said that antifield-dependent restoring terms have
zero bracket in this output sector. That statement was incorrect.
The finite term \(V^\ddagger Q_-V\) acts nontrivially on the field
part of the completed field strength and produces the original
gaugino equation-of-motion polynomial. It must be retained even
though the requested output has antifield degree zero.

The resolution in `finite_normalization.md` is valid. Starting from
a full restored action, the original canonical field and antifield
rescalings, accompanied by the gauge-ghost and coupling rescalings,
change the relevant coefficients by

\[
b\longmapsto b+2\beta,
\qquad r_V\longmapsto r_V+\beta-\alpha.
\]

The Jacobian determinant is two; choosing
\(\beta=-b/2\), \(\alpha=r_V-b/2\) makes both coefficients zero.
Adding this canonical counterterm and the coupling variation
preserves the full order-one master equation. The independent
normalization certificate checks the complete original vertex
weights, all six canonical pairs and all sixteen original
momentum/spinor entries of the nonzero source bracket. I ran its
`--check` mode successfully.

In pure Yang–Mills, dimension and the original chiral supersymmetry
ghost exclude a field-output correction to the barred-gaugino
transformation. Other antifield terms do not act on a field occurring
in the physical source factors. The gaugino kinetic term is the
remaining bulk term acting on the completed gaugino antifield, and
its coefficient is the independently fixed \(b\). Thus the stated
normalization removes precisely the finite bulk contributions that
could alter these channels; it does not assert that all antifield
restoring terms vanish.

The gauge kinetic coefficient remains unfixed by this argument.
The field Ward identity alone also involves the finite gaugino
transformation. No value for that kinetic coefficient is needed
here because its bracket with the stated sources is zero. The
existence of the full restored action, used before imposing the two
finite conditions, remains the explicit anomaly-free theorem input.
