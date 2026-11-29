# Exact obstruction to a zero theorem for the remaining cubic inputs

The original-path chirality proof for the completed
\(ff\bar\lambda\) result does **not** imply that the leading two-loop
\(f\bar\lambda\bar\lambda\) and \(\bar\lambda^3\) inputs have zero
field outputs. Their metric contributions have the compulsory
constant-to-constant path, but an additional rank-three contraction
has a nonzero original numerator.

[two_loop_remaining_obstruction.py](two_loop_remaining_obstruction.py)
and its [certificate](two_loop_remaining_obstruction.json) verify
55,660 exact statements. They enumerate the original graphs and
Clifford branches and calculate one complete unintegrated numerator.
They evaluate no loop integral. A nonzero complete prepared sum or a
nonzero restored \(s_2\) coefficient is not asserted.

## 1. Complete bounded census

There are two loops and total coupling degree three. The original
three-factor sources have base valence three. Each additional power
of \(g\) adds one net leg, including the nonlinear field strength,
the nonlinear evanescent source, and the pinned cubic action breaking.
Consequently the connected graphs have

\[
 \text{number of external fields}=3+3-2(2)=2.
\]

The source \(f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\) is even.
Its original evanescent source is
\(E_{f^A}\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\), and its
source-first action-breaking sign is positive.
The source
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\)
is odd. Its original evanescent source is zero and its source-first
action-breaking sign is negative.

The original physical output species, ordinary action vertices,
nonlinear source terms, and exact Wick multiplicities are enumerated.
The counts below are per fixed assignment of the source dotted
indices. All dotted assignments have exactly the same graph metadata,
which is checked from the original source construction.

| Source and output | Evanescent-source contractions | Action-breaking contractions | Ordinary-action representatives | Full propagator branches after exact graph zeros |
| --- | ---: | ---: | ---: | ---: |
| \(f\bar\lambda^2\to\Lambda,V\) | 2,448 | 3,384 | 1,008 | 9,340 |
| \(f\bar\lambda^2\to\Lambda,D\) | 0 | 0 | 0 | 0 |
| \(\bar\lambda^3\to\Lambda,\Lambda\) | 0 | 11,520 | 1,440 | 23,040 |
| \(\bar\lambda^3\to V,V\) | 0 | 1,152 | 144 | 4,608 |
| \(\bar\lambda^3\to c,\bar c\) | 0 | 0 | 0 | 0 |
| \(\bar\lambda^3\to V,D\) | 0 | 0 | 0 | 0 |
| \(\bar\lambda^3\to D,D\) | 0 | 0 | 0 | 0 |

Here \(D\) is the original auxiliary field. The ordinary
antifield-free action and these sources have no interacting auxiliary
leg. The ghost pair is explicitly tested with the original c,cb
species, and has no allowed connected one-particle-irreducible graph.
The table does not enumerate separate source-antifield, partner or
finite-restoring contributions.

For \(f\bar\lambda^2\to\Lambda,V\), 79 representatives have an explicit
hatted derivative on a physical external field and 39 contain an
original massless polynomial self-edge. These are the same proved
original-dimensional-regularization graph zeros used in the completed
packets.

Every remaining original graph has a constant-to-constant fermion
path. The original local matrix chirality identities force that path
to have odd hatted word length if its four-dimensional numerator is
nonzero. Thus the scalar contribution on that path is zero.
This verifies the proposed zero argument for the scalar sector.

The argument stops at the odd antisymmetric words. Rank-one bilinears
between the same commuting hatted spinor vanish, while rank-three
bilinears need not vanish. The complete open-word census has branches
with room for two rank-three words: respectively 102, 492, and 108
branches in the three nonempty rows above. These numbers are necessary
rank-capacity counts, not counts of nonzero amplitudes. The explicit
nonzero original numerator below suffices to show why replacing all
those words by their scalar parts would be unjustified.

## 2. An original contraction with two nonzero rank-three words

Use a source with slot zero external and the two barred gauginos of
colours \(B,E\) in slots one and two. For the first source, slot zero
is the linear \(f^A\); for the second it is the first barred gaugino
of colour \(A\). The pinned vertex is the original
\(\Delta_{\rm bar}\), followed by two original hatted
gaugino-vector vertices.

The three ordinary fermion slots of the action-breaking vertex retain
their original ordering. Each gaugino-vector vertex has its original
slots \((\Lambda,V,\Lambda)\). The complete internal line list is

| Line | First endpoint | Second endpoint | Hatted momentum at the first endpoint |
| ---: | --- | --- | --- |
| 0 | source slot 1 | action-breaking slot 0 | \(\widehat k\) |
| 1 | source slot 2 | first gaugino-vector slot 0 | \(-\widehat k\) |
| 2 | action-breaking slot 1 | first gaugino-vector slot 2 | \(\widehat k-\widehat q\) |
| 3 | action-breaking slot 2 | second gaugino-vector slot 0 | \(\widehat q\) |
| 4 | first gaugino-vector slot 1 | second gaugino-vector slot 1 | \(-\widehat q\) |

The external gaugino of colour \(C\) is at the second
gaugino-vector vertex, slot two. The other external field, of colour
\(D\), is at source slot zero. The first four lines are hatted
fermion-propagator branches; the fifth is the hatted vector propagator.
This contraction has the literal colour tensor

\[
 \delta_{AD}\sum_{x,y,z}
 F_{Bxy}F_{Cxz}F_{Eyz}.
\]

The complete canonical representative has eight original Wick
contractions. Its two gaugino-vector insertions have the ordinary
factor \(1/2!\). These multiplicities are preserved rather than
absorbed into a guessed coefficient.

The two nontrivial open hatted words, in their actual traversal order,
are

\[
 \widehat{\slashed k}\,\widehat{\slashed q}\,\Gamma^m,
 \qquad
 (-\widehat{\slashed k})\,\Gamma_m\,
     (\widehat{\slashed k}-\widehat{\slashed q}).
\]

For the cubic barred-gaugino source there is also a third, length-zero
open chain: the untouched source gaugino goes directly to the second
external gaugino. Thus the complete word lengths are \((3,3)\) for the
first source and \((0,3,3)\) for the second.

The two independent loop momenta do not give an adjacent
equal-momentum slash pair in either rank-three word. Writing \(e_m\)
for the basis direction of the hatted vector index, their exterior
coefficients are

\[
 \widehat k\wedge\widehat q\wedge e_m,\qquad
 (-\widehat k)\wedge e_m\wedge(\widehat k-\widehat q)
 =-\widehat k\wedge\widehat q\wedge e_m .
\]

The complete original four-dimensional numerator is nonzero. Before
the separately recorded Wick/colour sign, hatted-word orientation
sign, and graph weight, the two source cases give

\[
 -\frac{i}{4}\epsilon_{\dot b\dot e}\,
 \lambda_-^C(p)\,f_{\rm lin}^D(v),
 \qquad
 -\frac{i}{4}\epsilon_{\dot b\dot e}\,
 \lambda_-^C(p)\,\bar\lambda_{\dot a}^D(v).
\]

The lower epsilon is the original EPS_DOWN = -EPS_UP convention.
The linear field strength in the first expression is exactly the
original source tensor,

\[
 f_{\rm lin}^D(v)=
 -\frac12
 \left(
 \sigma^\rho_{+\dot+}\sigma^\nu_{+\dot-}
 -\sigma^\rho_{+\dot-}\sigma^\nu_{+\dot+}
 \right)v_\rho V_\nu^D(v).
\]

These formulae are checked in every original source and output spinor
entry. For the first expression the four independent coefficients of
the physical external vector momentum are checked separately, so the
statement is linear-polynomial equality for arbitrary momentum.
For the second expression there is no physical momentum in this
numerator. The certificate records the full tensors, including their
zero entries.

In particular, source dotted indices \((\dot b,\dot e)=(\dot+,\dot-)\)
give a nonzero original undotted output gaugino. In the second case,
\((\dot a,\dot b,\dot e)=(\dot+,\dot+,\dot-)\) gives original numerator
entry \(i/4\) for \((\lambda_-^C,\bar\lambda_{\dot+}^D)\).
No external equation of motion is used.

The hatted-word orientation sign is \(-1\) in both cases.
The Wick/literal-colour signs are \(+1\) and \(-1\) respectively,
and the source-first action-breaking signs are \(+1\) and \(-1\).
These signs remain separate from the following word-product identity.

## 3. The complete hatted Gaussian does not remove this word pair

Let \(s_0\) be the same commuting hatted spinor used by the original
continuation. Its rank-one bilinear vanishes, so each displayed
length-three word equals its rank-three antisymmetric part between
these states. Their product is

\[
 -\sum_m
 \left[
 (s_0^T\widehat C\Gamma^{[abm]}s_0)\,
 \widehat k_a\widehat q_b
 \right]^2.
\]

Assign Schwinger parameters \(\alpha_0,\ldots,\alpha_4\) to the five
original internal lines. Their full hatted quadratic form is

\[
 (\alpha_0+\alpha_1)\widehat k^2
 +\alpha_2(\widehat k-\widehat q)^2
 +(\alpha_3+\alpha_4)\widehat q^2.
\]

The normalized hatted Gaussian expectation of the word product is
exactly

\[
 -\frac{
 \displaystyle\sum_{a,b,m}
 (s_0^T\widehat C\Gamma^{[abm]}s_0)^2
 }{
 4\left[
 (\alpha_0+\alpha_1+\alpha_2)
 (\alpha_2+\alpha_3+\alpha_4)-\alpha_2^2
 \right]}.
\]

The contraction within each antisymmetric pair is zero. The remaining
crossed contraction subtracts from the product of the separate
covariances; their difference is the nonzero determinant of the
covariance matrix. The exact program checks this determinant and both
exterior-product signs.

No value or epsilon expansion is assigned to the rank-three
constant-state invariant. The
[independent Clifford certificate](chiral_hat_state.md) proves that
its value is not fixed by the original scalar normalization alone.
The displayed nonzero coefficient of that invariant is sufficient to
obstruct the proposed scalar-path zero proof. It does not prove that
the invariant remains after summing all original graphs and forests.

The required remaining calculation must keep the open rank-three
tensor in the proper source counterterms and in the cographs. Open
ordinary \(\bar\lambda^2\) source poles must also be checked before
their variation and reinsertion. The subsequent
[ordinary pair-source calculation](two_loop_barlambda_pair_source.md)
excludes the particular rank-three two-hatted-vector pole using the
complete ordinary gauge identity. Its two-fermion and
rigid-degree-one source poles remain uncomputed. The full
source/partner identity and finite restoring terms could still cancel
the displayed higher-rank contribution. Their complete cancellation
has not been calculated for these inputs.

## 4. Boundary with the completed one-loop result

The published leading-\(g^2\) one-loop
\(\bar\lambda^2\to\Lambda,V\) zero is covered by a stricter count.
Without a covariant-derivative connection, the only possible original
family has \(\Delta_0\) and one gaugino-vector vertex. Its external
physical vector forces that vertex to be barred. Three fermion
propagators and the two letters of \(\Delta_{\rm hat}\) give at most
five hatted letters, fewer than the six needed for a rank-three pair.

One order-\(g\) connection leaves only \(\Delta_0\), two fermion
propagators and at most four hatted letters. Two connections exceed
the available coupling degree. The \(D_{+\dot a}\) words add barred
momenta and their original evanescent variation on \(\bar\lambda\)
is zero. Rank-one and rank-two constant-state bilinears vanish by the
original transpose identity. The arbitrary-derivative one-loop result
therefore remains within its proved hatted-rank bound.

The completed two-loop \(fff\) and \(ff\bar\lambda\) packets also retain
their separate, graph-specific hatted-word proofs. The present
obstruction belongs to the additional source families enumerated here.

The exact replay command is

    python stage28/two_loop_remaining_obstruction.py --check
