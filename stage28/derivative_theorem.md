# Pure Yang–Mills: the first nonzero dimensional-regularization coefficient on every derivative word

## 1. Statement and prescription

The action, constant supersymmetry spinor, charge conjugation matrix,
four-dimensional spinor order and Feynman gauge are those of
[Stage 25](../stage25/model.py). The source letters are the original
completed field strength `f` and the two original barred gauginos.
The antifield in `f` is retained when its evanescent variation is derived.
The output of the present calculation has antifield degree zero; every
physical external vector/spinor component, every colour tensor, and all
eight external momentum coordinates are retained.

The finite bulk normalization is imposed on a **fully restored
extended action**. The gaugino kinetic coefficient \(b\), and the
coefficient \(r_V\) of the original vector-antifield supersymmetry
term \(V^{\ddagger\mu}Q_-V_\mu\), are both zero. These conditions
are attainable from any fully restored one-loop solution by the
explicit canonical field and coupling change proved in
[finite_normalization.md](finite_normalization.md). The finite gauge
kinetic coefficient is not assigned its value from an antifield-free
Ward identity; its value is unnecessary for the present source bracket.
Other finite antifield coefficients need not vanish.

In these normalized original fields, the finite changes of the source
and of its classical Ward partner are fixed to zero. These are
independent source normalization conditions. They are imposed after
the field coordinates have been fixed. A classically zero partner is
renormalized as the zero polynomial by linearity; it is not defined by
the quantum breaking one is trying to calculate.

For comparison with another finite scheme, the complete identity is
\[
\hbar s_1\mathcal O
=\mathrm{LIM}\left\{[E_{\mathcal O}]\cdot\Gamma^{(1)}
       +[\Delta_0\otimes\mathcal O]\cdot\Gamma^{(1)}\right\}
 +(\delta S_{\rm fin},\mathcal O)
 +s_4\delta\mathcal O_{\rm fin}-\delta P_{\rm fin}.
\]
The two terms in braces are computed as exact original-action graph
tensors. At the declared field-output and coupling degrees, the only
finite bulk terms that can act on these sources are the gaugino
kinetic term and the vector-antifield term just specified.
Consequently the remaining three terms vanish in the stated
normalization. In a general finite scheme they must instead be retained.

In particular, the vector-antifield term acts on the field strength by
\[
-r_V(C\gamma^\mu\partial_\mu\Lambda)_{\lambda_-}.
\]
It acts by the ordinary graded product rule on either source pair,
including every ordered derivative. Varying a connection costs an
additional power of \(g\), so it cannot change this order-\(g^2\)
formula. The finite gaugino kinetic term acts through the original
gaugino antifield in the completed field strength. The full residual
is therefore neither discarded by an equation of motion nor inferred
to vanish from a kinetic prescription alone.

**Result.** For every pair of finite ordered words in
\(D_{+\dot a}\), the one-loop \(Q_1\) field-output
coefficient at orders \(g\) and \(g^2\) is given by the complete tensors in
[derivative_density.json](derivative_density.json), multiplied by the
corresponding source momenta and integrated over the stated simplex.
The moment rule below evaluates each coefficient as a finite exact sum.
No null-plane condition, equation of motion, polarization restriction,
large-colour limit, or colour-trace restriction enters this statement.

The order-\(g\) one-field insertion answers are zero. At order \(g^2\), the
only nonzero two-field channels are
\[
\mathfrak f\mathfrak f\longrightarrow\bar\lambda V,
\qquad
\mathfrak f\bar\lambda_{\dot a}
   \longrightarrow\bar\lambda\bar\lambda.
\]
Both input dotted components are calculated. The reversed source order
is obtained by the actual graded interchange of the original source
components and their free colour labels. This does not reorder the
colour matrices of a surrounding trace.

The remaining physical two-field blocks, including the other components
of the four-component gaugino, are zero in the recorded full arrays.
The original ghost/antighost and auxiliary-field exclusions are proved
in Section 6. General antifield outputs and the terms of order \(g^3\)
and above are not supplied by this theorem.

## 2. Original amplitudes and the dimensional integral

Every term in the raw files has its source slots, colour tensor,
external indices, Feynman lines and momentum routing recorded. For a
line recorded as `(loop_sign, external_coefficients)`, its momentum is
that sign times \(\ell\), plus the indicated linear combination of the
complete external four-momenta. The denominators are the squares of
these line momenta. The scalar propagator numerator is one; the
fermion numerator is
\[
-i\left(\bar\gamma^\mu p_\mu+\gamma_5\Gamma^m\hat p_m\right)C_d^{-1}.
\]
The exact action vertices and both source variations are rebuilt from
the manuscript matrices in
[exact_fp_engine.py](exact_fp_engine.py), using
[the original exact vertices](../stage26/dr_g3_f_vertices.py). The
orientation factor is exactly \(1/2\); all Wick and colour signs are
those of the original slot enumeration. For the odd
\(\mathfrak f\bar\lambda\) source, changing source-first order to
breaking-first order supplies the separate minus sign already present
in Stage 25.

Write \(n\) for the number of scalar denominators of the particular
one-loop graph, \(x_i\) for its Feynman parameters, and \(P_i\) for
the recorded external part of line \(i\). If the recorded loop sign
is \(s_i\), the shift and denominator polynomial are
\[
\ell_{\rm old}=\ell-\sum_i x_i s_iP_i,
\qquad
\Delta(x)=\sum_i x_iP_i^2-\left(\sum_i x_i s_iP_i\right)^2,
\qquad \sum_i x_i=1.
\]
Every original external momentum remains unrestricted; in particular
\(\Delta(x)\) is not set to zero.

For an angular numerator of rank \(2t\), the product of the angular
denominator and radial rising factor cancels exactly:
\[
\frac{\Gamma(t+2-\epsilon)}{\Gamma(2-\epsilon)}
\frac1{\prod_{j=0}^{t-1}(4-2\epsilon+2j)}
=\frac1{2^t}.
\]
Including the Feynman-parameter normalization, the radial integral is
therefore
\[
\frac{\mu^{2\epsilon}}{(4\pi)^{2-\epsilon}}
\frac1{2^t}\,
\Gamma(n-t-2+\epsilon)
\Delta(x)^{t+2-n-\epsilon}
\]
times its complete metric-pairing numerator. With
\(k=t+2-n\geq0\), the ultraviolet pole is exactly
\[
\boxed{\frac1{16\pi^2\epsilon}
       \frac{(-1)^k}{2^t k!}\Delta(x)^k.}
\]
Terms with \(k<0\) have no ultraviolet pole. This formula includes
the higher-rank terms lost by imposing holomorphic external momenta
before integration. The independent denominator-Taylor calculation
checks the complete original zero-derivative tensors against this
Feynman-parameter calculation; it does not use a heat-kernel answer.

The local finite coefficient of an evanescent insertion is \(-2\)
times the coefficient of \(d-4\) in this pole numerator. The reason
that no non-evanescent finite term has been missed is stronger than
cancellation of integrated poles:

- Every nonzero term from the field-strength evanescent variation
  has at least one closed hatted-index cycle, and hence a positive
  power of \(d-4\).
- In the action-breaking insertion, the constant term in \(d-4\)
  is the original four-dimensional Fierz tensor. Because the colour
  and Grassmann interchanges have the same sign, its relevant
  spinor tensor is the complete three-slot symmetrization. Every
  one of its \(4^3=64\) entries is exactly zero. This is a local
  identity before any propagator, source derivative or integral is
  attached.

Consequently a rank-dependent radial finite part cannot survive by
an accidental cancellation of different pole residues. The whole
four-dimensional insertion vanishes before integration.

## 3. All ordered covariant derivatives

The source construction keeps a separate generating variable for
every source field slot. A two-connection source term is discussed
separately below; at first order in \(g\), the ordered derivative word
has the literal expansion
\[
\begin{aligned}
D_{+\dot a_1}\cdots D_{+\dot a_r}\mathcal X(p)
={}&\left(\prod_{j=1}^{r}ip_{+\dot a_j}\right)\mathcal X(p)\\
&+g\sum_{k=1}^{r}
 \left(\prod_{j<k}i(p+q)_{+\dot a_j}\right)
 \left(\prod_{j>k}ip_{+\dot a_j}\right)
 [V_{+\dot a_k}(q),\mathcal X(p)]
 +\text{terms of order }g^2.
\end{aligned}
\]
This formula follows by applying the covariant derivatives in their
displayed order. Derivatives to the left of the connection differentiate
both fields; derivatives to its right differentiate only the original
field. Its antisymmetric two-derivative difference is
\[
g\,[\partial_{+\dot a}V_{+\dot b}
       -\partial_{+\dot b}V_{+\dot a},\mathcal X]
\]
at first order, with the original curvature coefficient. Thus the
calculation includes the difference between ordered derivatives.

The function `ordered_word_moment` implements this position sum on
the original slot signatures. For a numerator slot variable, it
enumerates which derivative hits that variable; every remaining
derivative hits the exact shifted momentum exponential. Repeated
indices retain their factorial multiplicities. There is no bound on
the length of the input word.

Why can its loop exponential be finite? The two holomorphic spinor
vectors obey
\[
\sum_{\mu=0}^{3}
\sigma^\mu_{+\dot a}\sigma^\mu_{+\dot b}=0
\quad\text{for every }\dot a,\dot b.
\]
Two momenta introduced by these source derivatives therefore cannot
pair with one another. Each must pair with a barred loop momentum
already present in the original numerator. In every nonzero
evanescent branch of these order-\(g\) and order-\(g^2\) channels,
there are at most two such momenta. The original field/hat structure
gives this bound, and the runner checks it separately on every branch
before integration. Terms with no hatted structure are covered by the
local Fierz identity above. Therefore the loop-exponential expansion
through degree two is exact for an arbitrary finite derivative word.

There is a stronger exact result after summing the original graphs:
**all coefficients of the explicit connection axes and all positive
loop-exponential degrees are zero as full tensors, signature by
signature.** This cancellation is checked in
[derivative_density.py](derivative_density.py). Hence the final answer
for every ordered input is obtained simply by multiplying each
remaining full tensor by its shifted source momenta. The source
position terms were computed before this cancellation was established.

## 4. Complete densities and exact moments

The triangle records in
[derivative_density.json](derivative_density.json) retain all three
source-momentum corners and every original output index. A permutation
of Feynman parameters puts each graph on the same simplex; this changes
only its integration variables.

For a triangle whose displayed source corners are
\((u,v),(0,u+v),(u+v,0)\), the source momenta at barycentric coordinates
\(x_0,x_1,x_2\) are
\[
q_{\mathcal X}=x_0u+x_2(u+v),\qquad
q_{\mathcal Y}=x_0v+x_1(u+v),\qquad x_0+x_1+x_2=1.
\]
The original dotted derivative indices multiply the density by
\[
\prod_{j=1}^{r}i(q_{\mathcal X})_{+\dot a_j}
\prod_{j=1}^{s}i(q_{\mathcal Y})_{+\dot b_j}.
\]
For every monomial the complete integral is
\[
\boxed{
\int_{x_i\geq0,\,x_0+x_1+x_2=1}
x_0^{a_0}x_1^{a_1}x_2^{a_2}\,dx_1dx_2
=\frac{a_0!a_1!a_2!}{(a_0+a_1+a_2+2)!}.}
\]
This evaluates all derivative coefficients exactly, including
coincident generating parameters. It introduces no singular divided
difference when two source parameters coincide.

The fixed-source-momentum records are the complete one-site terms.
Their source momenta do not vary on their original bubble simplex;
they have already been integrated. In particular their equations-of-
motion contributions remain in the result.

Here are the complete nonzero densities in spinor indices. The
coefficient unit in both tables is \(g^2/(16\pi^2)\). Each triangle
row is integrated over the simplex after multiplying by all its
source-derivative momenta; each fixed row is already integrated.
The tuple of three source-momentum corners in a triangle row is
ordered by \(x_0,x_1,x_2\).

For \(\mathfrak f^A\mathfrak f^B\), every row multiplies
\[
\epsilon_{\dot c\dot e}\epsilon_{\dot b\dot f}\,
\bar\lambda_{\dot c}^C(u)V_{+\dot b}^D(v).
\]
The repeated dotted indices are summed. Expressing
\(V_{+\dot b}=\sigma^\mu_{+\dot b}V_\mu\) in this formula reproduces
every one of the four original vector entries, including their zeros.
This is an equality of the unrestricted original tensor.

| Colour tensor | Source momenta or three corners | Polynomial multiplying the displayed spinor tensor |
| --- | --- | --- |
| \(F_{Axy}F_{Cxy}\delta_{BD}\) | fixed \((u,v)\) | \(-u_{+\dot e}v_{+\dot f}/2\) |
| \(F_{Bxy}F_{Cxy}\delta_{AD}\) | fixed \((v,u)\) | \(-u_{+\dot e}v_{+\dot f}/2\) |
| \(F_{ACx}F_{BDx}\) | \((u,v),(0,u+v),(u+v,0)\) | \(\big[x_1u_{+\dot e}u_{+\dot f}+(3-x_2)u_{+\dot e}v_{+\dot f}+2v_{+\dot e}v_{+\dot f}\big]/2\) |
| \(F_{ADx}F_{BCx}\) | \((v,u),(0,u+v),(u+v,0)\) | \(\big[x_2u_{+\dot e}u_{+\dot f}+(3-x_1)u_{+\dot e}v_{+\dot f}+2v_{+\dot e}v_{+\dot f}\big]/2\) |

At zero input derivatives, both triangle polynomials integrate to
\[
\frac1{12}u_{+\dot e}u_{+\dot f}
+\frac23u_{+\dot e}v_{+\dot f}
+\frac12v_{+\dot e}v_{+\dot f}.
\]
All external undotted-gaugino entries are zero.

For \(\mathfrak f^A\bar\lambda_{\dot a}^B\), the following entries
are amputated coefficients with ordered external gauginos
\(\bar\lambda_{\dot c}^C(u),\bar\lambda_{\dot d}^D(v)\):

| Colour tensor | Source momenta or three corners | Complete external-spinor coefficient |
| --- | --- | --- |
| \(F_{Axy}F_{Dxy}\delta_{BC}\) | fixed \((v,u)\) | \(\delta_{\dot c\dot a}\epsilon_{\dot d\dot b}v_{+\dot b}\) |
| \(F_{Axy}F_{Cxy}\delta_{BD}\) | fixed \((u,v)\) | \(-\delta_{\dot d\dot a}\epsilon_{\dot c\dot b}u_{+\dot b}\) |
| \(F_{ACx}F_{BDx}\) | \((u,v),(0,u+v),(u+v,0)\) | \(2\epsilon_{\dot c\dot d}[x_1u_{+\dot a}+(1-x_2)v_{+\dot a}]\) |
| \(F_{ADx}F_{BCx}\) | \((v,u),(0,u+v),(u+v,0)\) | \(2\epsilon_{\dot c\dot d}[(1-x_2)u_{+\dot a}+x_1v_{+\dot a}]\) |

Both dotted input components and every original external component of
these densities are checked directly against the exact graph tensors.
At zero input derivatives, the complete
\(\mathfrak f^A\bar\lambda_{\dot a}^{B}\) coefficient, with ordered
external gauginos
\(\bar\lambda_{\dot c}^{C}(u),\bar\lambda_{\dot d}^{D}(v)\),
in units \(g^2/(16\pi^2)\), is
\[
\begin{aligned}
&F_{Axy}F_{Dxy}\delta_{BC}\,
  \delta_{\dot c\dot a}\epsilon_{\dot d\dot b}v_{+\dot b}
-F_{Axy}F_{Cxy}\delta_{BD}\,
  \delta_{\dot d\dot a}\epsilon_{\dot c\dot b}u_{+\dot b}\\
&\qquad
+\frac13F_{ACx}F_{BDx}\epsilon_{\dot c\dot d}
   (u_{+\dot a}+2v_{+\dot a})
+\frac13F_{ADx}F_{BCx}\epsilon_{\dot c\dot d}
   (2u_{+\dot a}+v_{+\dot a}).
\end{aligned}
\]
Here the colour normalization and \(\epsilon_{\dot+\dot-}=1\)
are the original engine conventions. This is the amputated coefficient
with its ordered external legs. The two-gaugino local density has the
usual factor \(1/2\) when contracted with both external fields and
summed over their indices. The first line is retained; setting the
gauginos on shell would erase it.

Both input dotted indices, all four-component external entries and
the entire \(\mathfrak f\mathfrak f\) tensor are in the machine-
readable density. The displayed formula is checked against both
nonzero gaugino-source files, not inferred from one component.

## 5. Higher source vertices and tadpoles

At source coupling degree \(r\), the two-letter source has
\(2+r\) field slots: each nonlinear field-strength term or covariant
connection adds one field and one factor of \(g\). For a one-loop
connected graph, the number of internal lines equals the number of
vertices. A cubic or quartic ordinary vertex has field valence two
plus its coupling degree. Thus the number of external fields equals
the total coupling degree for this source.

At order \(g^2\) with two outputs, a source term already of coupling
degree two leaves no ordinary interaction vertex. The only graph is
a self-contraction at the source. This covers two connection
insertions, a connection multiplying a nonlinear source term, and a
product of nonlinear source terms. All external momenta remain at
the same source vertex. Its denominator can be routed as
\(\ell^2\); each fixed finite derivative word gives a polynomial
numerator. Every coefficient is therefore a scaleless massless
dimensional-regularization tadpole and is zero. Equivalently the
single-line Feynman simplex has \(\Delta=0\), while its possible
pole term has a strictly positive power of \(\Delta\).

This is a coefficientwise statement for local jets. It does not
resum a finite spacetime separation before performing the integral.
No contribution from these higher source terms is silently replaced
by a covariant-completion ansatz.

## 6. Output census and scope boundary

The one-particle-irreducible one-loop graph with local insertions is
a ring. Its source has two internal slots; all other legs are the
recorded external outputs. The runner enumerates every compatible
attachment and both orientations, with the original orientation
factor.

For the present sources and coupling orders:

- A quartic gauge vertex cannot join the fermionic evanescent source
  to a ring. With an action-breaking insertion it would exceed
  order \(g^2\).
- A ghost/antighost pair would require the single gauge leg of its
  ghost vertex to attach by a bridge to the fermionic source loop;
  it is not a one-particle-irreducible insertion vertex. No such
  output occurs in the exhaustive ring census. Connected correlators
  can still attach ordinary trees to the recorded local insertion.
- The pure-theory auxiliary \(D\) has only its Gaussian quadratic
  action and has no vertex in these insertion graphs, so all outputs
  containing \(D\) vanish.
- The supersymmetry part of the gauge-fixing ghost mixing would add
  a second supersymmetry ghost here. It belongs to the higher-ghost
  source complex, not the coefficient linear in the chosen physical
  supercharge calculated here.

This packet proves and computes the stated \(Q_1\) field-output
component through the first nonzero coupling order, for every ordered
holomorphic derivative word, in the explicitly attainable full-action
normalization of Section 1. Its one-site equation-of-motion outputs
are retained. This packet does not claim the remaining
antifield output, the full higher-ghost source differential, or an
all-orders-in-\(g\) fixed standard-gauge representative. Those require
their actual additional source and graph calculations.

## 7. Reproduction

Run the channel scripts from the repository root. Every raw output
is an exact array; unlisted coordinates are explicitly defined to be
zero. The checked integer contraction kernel rejects overflow before
any machine-integer operation. No rational reconstruction or
floating-point physical coefficient occurs.

```bash
python stage28/derivative_reproduce.py --check
```

The driver regenerates all fourteen raw source/channel files, all
three complete word-fixture files, the density, the independent Taylor
replay, and the algebra certificate in an isolated temporary directory.
It then compares every output byte and its manifest with the checked-in
files. No private cache or mutable pickle is read. It uses three workers
by default; `--jobs 1` gives a sequential replay. Omitting `--check`
regenerates the checked-in certificates.

The full-action normalization has its separate exact certificate:

```bash
python stage28/finite_normalization.py --check
```
