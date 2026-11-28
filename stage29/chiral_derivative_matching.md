# One antiscalar derivative: the ordinary source and classical partner

**Subsequent result.** The [subsequent arbitrary-word calculation](chiral_derivative_higher_density.md) now closes the independently distributed higher-derivative matching for the same pure-g-squared, two-gaugino source coefficient. The calculation below remains the independent one-derivative proof.

This calculation supplements the arbitrary-word triangle result in
[chiral_derivative.md](chiral_derivative.md). It evaluates the ordinary
source pole and the nonzero derivative-connection partner at coupling
degree two. Both original dotted components and all external spinor and
vector entries are retained, with independent external four-momenta.

The source is the original gauge-singlet bilinear

\[
(D_{+\dot a}\bar\phi_i)
(\psi_+^i+i\sqrt2\,\bar F^{\ddagger i}).
\tag{1}
\]

The original scalar derivative is
\(D\bar\phi=\partial\bar\phi-g\bar\phi\rho_A V^A\).
Its explicit connection source and its corresponding classical partner
are, in their original field order,

\[
-gV^A_{+\dot a}\bar\phi_i(\rho_A)^i{}_j\psi_+^j,
\qquad
+2g\bar\lambda^A_{\dot a}\bar\phi_i
 (\rho_A)^i{}_j\psi_+^j.
\tag{2}
\]

The second expression is nonzero even at \(W=\bar W=0\). It must
remain in the ordinary partner insertion.

## 1. Complete original ordinary graphs in the requested field channel

The one-loop source output \(V^A(p),\bar\lambda^B(q)\) receives
three families at order \(g^2\):

1. The ordinary original matter-fermion gauge vertex and the
   antichiral gauge Yukawa, in both cyclic orders.
2. The ordinary original scalar gauge vertex and the same Yukawa,
   in both cyclic orders.
3. The explicit connection source in (2) and one ordinary Yukawa.

The fermion vertex is reconstructed from the original BMHV action,
with barred vector and axial terms, the hatted vector term, the
Majorana factor \(1/2\), and both matter-slot matchings. The
scalar vertex is the literal variation of
\(-D_\mu\bar\phi D^\mu\phi\); its momentum factor is
\(-ig(p_{\bar\phi}-p_\phi)_\mu\rho_A\).
No twist propagator or precomputed anomaly coefficient enters.

A connected one-loop one-particle-irreducible graph has one cycle.
Both source matter factors lie on it. At this coupling and output
degree the above three families exhaust the original field vertices:
the remaining source connection is external in the bubble, while a
pure-gauge insertion on an external gaugino line would be a bridge.
There is no original quartic vertex with the required matter,
vector and gaugino species. A cubic \(W\) or \(\bar W\) vertex
cannot give this field output.

The result for the complete ordinary ultraviolet pole is

\[
\boxed{
\left.\Gamma^{(1)}_{\mathcal O\to V\bar\lambda}
\right|_{\epsilon^{-1}}
=-\frac{\sqrt2g^2}{16\pi^2\epsilon}
\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)
\mathfrak f_{\mathrm{lin}}^A(p)
\bar\lambda^B_{\dot a}(q).}
\tag{3}
\]

Here \(\mathfrak f_{\mathrm{lin}}\) is exactly the original
linear field-strength tensor used in Stage 28,

\[
\mathfrak f_{\mathrm{lin}}^A(p)
=-\frac12
\left(\sigma^\rho_{+\dot+}\sigma^\mu_{+\dot-}
     -\sigma^\rho_{+\dot-}\sigma^\mu_{+\dot+}\right)
p_\rho V_\mu^A(p).
\tag{4}
\]

Equation (3) is its actual field component. It is not a declaration
of an uncomputed antifield completion. The minimal source counterterm
has the opposite sign. The transpose-dependent pole is zero.

The separate tensors of all three families are stored in
[chiral_derivative_matching.json](chiral_derivative_matching.json).
Their sum was calculated before identifying (4).

## 2. The nonzero classical-partner bubble, including its full radial factor

The original undifferentiated matter-source bubble with one external
gaugino has numerator
\(\tfrac{i\sqrt2g}{2}\rho_B\gamma^\mu q_\mu\), multiplying
the scalar massless bubble. This follows directly by the Feynman
parameter substitution and

\[
\int_0^1x\,[x(1-x)]^{-\epsilon}\,dx
=\frac12\frac{\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}.
\tag{5}
\]

For nonexceptional Euclidean momentum the complete scalar factor is
written in the repository's normalized loop measure. Here
\(\gamma_E\) is the Euler--Mascheroni constant:

\[
\left(\frac{e^{\gamma_E}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac1{k^2(k+q)^2}
=\frac{e^{\gamma_E\epsilon}(\mu^2)^\epsilon}{16\pi^2}
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}(q^2)^{-\epsilon}.
\tag{6}
\]

In this convention the coefficient of \(\epsilon^0\), after
subtracting \(1/(16\pi^2\epsilon)\), is exactly
\((2-\log(q^2/\mu^2))/(16\pi^2)\). The finite constant two
is retained in the partner amplitude; it is not absorbed into an
unspecified source normalization.

The hatted slash in this bubble is a rank-one constant-state
bilinear and vanishes exactly. There is no internal-dimension
coefficient multiplying (6).

For external ordered gauginos
\(\bar\lambda^A_{\dot c}(p),\bar\lambda^B_{\dot d}(q)\),
the complete original partner bubble from (2) is therefore

\[
\begin{aligned}
&\sqrt2g^2\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)
\frac{e^{\gamma_E\epsilon}(\mu^2)^\epsilon}{16\pi^2}
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}
\\
&\quad\times
\left[
-\delta_{\dot c\dot a}\epsilon^{\dot d\dot b}
q_{+\dot b}(q^2)^{-\epsilon}
+\delta_{\dot d\dot a}\epsilon^{\dot c\dot b}
p_{+\dot b}(p^2)^{-\epsilon}
\right].
\end{aligned}
\tag{7}
\]

The second term is the actual external-fermion interchange. Its
relative sign is also independently generated by the original Wick
enumerator. Every term involving the divergence of a gaugino is
kept; no equation of motion is imposed. Equation (7) retains the
nonlocal finite scalar bubble, including its momentum logarithms.

The ultraviolet pole of (7) agrees exactly with the original
\(Q_-V_\mu\) variation of the complete source pole (3), including
all original spinor and momentum entries. The explicit connection
source bubble alone has this same variation; the fermion- and
scalar-triangle poles together have zero two-gaugino variation.
Removing the connection bubble gives a nonzero pole-Ward residual
for both dotted source components.

This establishes the source/partner pole matching. It does not set
the ordinary partner amplitude (7) to zero. In the quantum action
principle the same full ordinary insertion appears on both sides
and is subtracted as \(R^{(1)}Q_0\mathcal O\).

## 3. The ordinary finite hatted residue is nonzero and retained

The fermion-gauge triangle has a finite contribution generated by
its hatted numerator multiplying the ultraviolet pole. In the
same original output channel it is

\[
\begin{aligned}
-\frac{i\sqrt2g^2}{96\pi^2}
\operatorname{tr}_{\mathcal R}(\rho_A^T\rho_B)
\Big[&
(\partial_{+\dot a}V^A_{+\dot c})\bar\lambda^{B\dot c}
\\
&+2V^A_{+\dot c}\partial_{+\dot a}\bar\lambda^{B\dot c}
\Big].
\end{aligned}
\tag{8}
\]

The scalar triangle, source-connection bubble, and classical-partner
bubble have zero finite hatted residue. Their ordinary finite
nonlocal parts are not asserted to vanish.

The finite gauge-restoring source calculated by the separate
ordinary-BRST triangle is

\[
\begin{aligned}
\frac{i\sqrt2g^2}{96\pi^2}
\left[\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)
     +\operatorname{tr}_{\mathcal R}(\rho_A^T\rho_B)\right]
\Big[&
(\partial_{+\dot a}V^A_{+\dot c})\bar\lambda^{B\dot c}
\\
&+2V^A_{+\dot c}\partial_{+\dot a}\bar\lambda^{B\dot c}
\Big].
\end{aligned}
\tag{9}
\]

Thus the transpose part of (9) cancels (8) as a complete original
\(V\bar\lambda\) source tensor. The certificate checks this
identity before the original vector is varied into a second
gaugino. Equation (8) must not be silently discarded.

## 4. Relevant counterterm freedom and remaining identification

The calculation uses minimal pole subtraction, includes (9), and
sets independent homogeneous finite source and classical-partner
terms to zero. A finite multiple of the field-strength source in
(3) is a possible different prescription. Its supersymmetry
variation changes the off-shell representative, so the prescription
is essential.

For the two-barred-gaugino field output, the ordinary barred-vector
source pole has exactly its original four-dimensional vector
transformation. Pole extraction therefore commutes with that
variation. An external hatted-vector counterterm can contain a
single open hatted word; varying the vector gives a second
rank-one original constant-state bilinear, whose product is zero.
Possible barred-vector/hatted-derivative poles also retain their
terminal rank-one hatted word, which vanishes between the original
constant hatted endpoints. This is an exact tensor identity, before
any momentum is specialized. At one loop, a candidate rank-three
word with the two internal hatted loop vectors antisymmetrizes two
copies of the same vector and is zero. No finite physical value is
assigned by deleting an open word before its required sewing.

The possible antifield source terms require a separate species
check, since dimensional counting permits a gaugino-antifield
times a gaugino and the rigid supersymmetry ghost. The original
gaugino-antifield supersymmetry vertex has either one propagating
leg, making it a bridge, or two vector legs in its order-\(g\)
part. The latter cannot close the original antiscalar/matter-fermion
cycle with the one allowed order-\(g\) Yukawa. The original
matter-fermion-antifield supersymmetry vertex is either the
one-leg auxiliary vertex or the vector-antiscalar vertex. Its
one-loop attachment with this source and Yukawa has incompatible
scalar species. Source auxiliary-antifield terms remain external
or give matter/bosonic output. Finite bulk antibrackets leave an
original matter factor and cannot give the specified two-gaugino
coefficient at tree order. These statements concern this source,
coupling degree, and output only.

Together with the direct source-defect zero and the calculated
triangles, the resulting local coefficient in this prescription is

\[
\boxed{
s_1\!\left[(D_{+\dot a}\bar\phi_i)
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
\Big|_{g^2,\,\bar\lambda\bar\lambda}
=\frac{i\sqrt2g^2}{32\pi^2}
\operatorname{tr}_{\mathcal R}(t_A t_B)
\partial_{+\dot a}
\bigl(\bar\lambda^A_{\dot c}\bar\lambda^{B\dot c}\bigr).}
\tag{10}
\]

The bars on the right are the original antichiral gauginos. The
partial derivative acts on their gauge-invariant traced product;
it is also the ordinary covariant derivative of that singlet.
The notation on the left labels the stated coefficient without
discarding other operator outputs from the underlying complex.

Choose the same translation-covariant source normalization for the
second placement: the sum of its normal product and that of (1) is
the total derivative of the normalized undifferentiated source.
Independent homogeneous finite source and partner terms in both
placements are zero. The total-derivative source then gives twice
(10), as required by the translation Ward identity and the
undifferentiated coefficient. Consequently

\[
s_1\!\left[\bar\phi_iD_{+\dot a}
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
\Big|_{g^2,\,\bar\lambda\bar\lambda}
=\frac{i\sqrt2g^2}{32\pi^2}
\operatorname{tr}_{\mathcal R}(t_A t_B)
\partial_{+\dot a}
\bigl(\bar\lambda^A_{\dot c}\bar\lambda^{B\dot c}\bigr).
\]

Subtracting the two derivative placements gives zero in this
particular two-gaugino coefficient. This corollary does not infer
the first placement from translation: that placement was calculated
with the ordinary source, partner, and finite-restoration graphs above.

Higher independently distributed derivative words still require
their source/partner matching. The all-word triangle formula alone
does not complete them. The independent joint Noether-current
normalization needed to identify every total-source coefficient
with the full physical \(Q_1\) remains the repository's separate
condition.

### Arbitrary total derivatives in the translated source prescription

There is nevertheless a complete arbitrary-length derivative family.
Define the normal product of a total derivative by differentiating the
already normalized original gauge-singlet source, including its source
and partner counterterms. Translation invariance then gives the exact
local coefficient

\[
\begin{aligned}
s_1\Bigl[\partial_{+\dot a_1}\cdots\partial_{+\dot a_r}
\{\bar\phi_i(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\}\Bigr]
\Big|_{g^2,\,\bar\lambda\bar\lambda}
={}&\frac{i\sqrt2g^2}{16\pi^2}
\operatorname{tr}_{\mathcal R}(t_A t_B)
\\[-2pt]
&\times\partial_{+\dot a_1}\cdots\partial_{+\dot a_r}
\bigl(\bar\lambda^A_{\dot c}\bar\lambda^{B\dot c}\bigr).
\end{aligned}
\tag{11}
\]

Every total covariant derivative here is the ordinary derivative of
the same gauge singlet. At graph level the two original source
momenta in (3) of the triangle note add identically to \(p+q\),
before either loop or parameter integration. Summing the actual
Leibniz placements of each derivative therefore multiplies every
original graph and counterterm by
\(\prod_{u=1}^r i(p+q)_{+\dot a_u}\). This proves (11) for every
finite word. It does not fix an independently normalized source
with an arbitrary distribution of those derivatives between factors.

The same convention also fixes arbitrary total derivatives of the
nontrivial one-derivative source (1). Their local coefficient is

\[
\begin{aligned}
&s_1\Bigl[\partial_{+\dot b_1}\cdots\partial_{+\dot b_s}
\{(D_{+\dot a}\bar\phi_i)
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\}\Bigr]
\Big|_{g^2,\,\bar\lambda\bar\lambda}
\\
&\qquad=\frac{i\sqrt2g^2}{32\pi^2}
\operatorname{tr}_{\mathcal R}(t_A t_B)
\partial_{+\dot b_1}\cdots\partial_{+\dot b_s}
\partial_{+\dot a}
\bigl(\bar\lambda^A_{\dot c}\bar\lambda^{B\dot c}\bigr).
\end{aligned}
\tag{12}
\]

Every source pole, finite restoring term, and classical-partner
insertion in (3), (7), and (9) is differentiated in (12). No new
independent normalization is assigned to each descendant.

## 5. Verification

```bash
python stage29/chiral_derivative_matching.py --check
```

The calculation checks both original dotted source entries, the
complete source and partner pole tensors, the explicit connection
source's radial coefficient, the nonzero hatted finite residue,
and a negative control that removes the required source connection.
All 204 exact comparisons pass. The complete family tensors and
their original vertex census are stored with the certificate.
