# Two original closed-triangle ordinary source zeros

This packet evaluates two additional classes in the original massless,
zero-gauge-coupling, Yukawa-degree-four source census. The input is
\(\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\), and the
outputs are \(\phi^k(0),\Psi^\ell(p)\), with full continued
\(p^2>0\). Both original output spinor components and external
hatted momenta remain unrestricted.

The two ordinary source amplitudes, including their actual proper
counterterm forests, are exactly zero at every \(\epsilon\):

| Original open-flavour tensor | Labelled original contractions | Ordinary source amplitude | Actual proper counterterm |
|---|---:|---:|---:|
| \(\sum_{a,b,c,d}\bar y^{abc}y_{\ell aj}y_{ibd}y_{kcd}\) | 96 | 0 | 0 |
| \(\sum_{a,b,c,d}\bar y^{\ell aj}y_{ibc}y_{abd}y_{kcd}\) | 96 | 0 | 0 |

These are the two closed-fermion-triangle classes in the four-Yukawa
pool. The complete source census finds one topology/flavour class
for each tensor. Every matching has one open fermion propagator
from the original source to the external-fermion Yukawa vertex and
one closed triangle of three original fermion propagators. Its only
proper ultraviolet candidate is that complete bulk triangle.

## Full original numerator and denominator

At zero scalar-output momentum, the two fermion lines adjacent to
that scalar have the same inner momentum \(\ell\). The other
inner line has momentum \(\ell+k+p\), after a choice of loop
orientation. The full two-loop denominator is

\[
k^2[(k+p)^2]^2(\ell^2)^2(\ell+k+p)^2.
\tag{1}
\]

The open factor is the original source row followed by its original
propagator \(-i\slashed k C_d^{-1}\) and the original external
Yukawa matrix. That matrix is \(C_d(1+\gamma_5)/4\) in the
first class and \(-C_d(1-\gamma_5)/4\) in the second.
The closed triangle retains its three actual Yukawa halves and
three propagator numerators. All \(1/3!\) interaction factors,
Majorana permutation signs, and both closed-loop orientations are
retained in the labelled matching certificate.

For the first class, the closed loop has two holomorphic and one
antiholomorphic Yukawa vertices. The two chirality changes give two
barred slashes; the one equal-chirality edge gives one hatted slash.
Its hatted trace is linear in a single hatted generator and vanishes
exactly. This statement holds for arbitrary three routed loop
momenta, before either integral is performed. It does not require
the zero scalar-output momentum.

For the second class, all three closed-loop vertices are holomorphic.
At the stated zero scalar-output momentum its hatted word contains
two adjacent equal slashes:

\[
\hat{\slashed\ell}\hat{\slashed\ell}
 \widehat{\slashed{\ell+k+p}}
=-\hat\ell^2\widehat{\slashed{\ell+k+p}}.
\tag{2}
\]

Its closed trace is again zero. The original outer open row is not
contracted, and no zero identity of a fixed external spinor is used.

Both trace identities are checked with the complete barred/hatted
Clifford representation, one and three hatted directions, all cyclic
placements, and the original chiral matrices. The factor converting
an integer hatted realization to \(\operatorname{Tr}1=4\) affects
neither exact zero.

## The proper triangle is evaluated before subtraction

A superficially degree-one triangle is not automatically omitted.
Here its full continued amplitude is evaluated at general subgraph
momenta before its pole counterterm is taken.

The mixed triangle vanishes pointwise by its single-hatted-generator
trace, for arbitrary subgraph momenta. Its pole and finite part are
therefore both zero.

For the all-holomorphic triangle, one must not assume that every odd
hatted trace vanishes. In some odd integer Clifford realizations a
three-generator trace is nonzero. The exact Clifford relation and
the zero one-generator trace instead show that

\[
\operatorname{Tr}
(\widehat\Gamma_M\widehat\Gamma_N\widehat\Gamma_R)
\]

is fully antisymmetric in \(M,N,R\). For generic external subgraph
momenta \(u,v\), its numerator is consequently the contraction of
that antisymmetric tensor with

\[
\hat\ell\wedge\widehat{(\ell+u)}\wedge\widehat{(\ell+v)}
=\hat\ell\wedge\hat u\wedge\hat v.
\tag{3}
\]

Feynman parametrization shifts the Gaussian mean of \(\ell\)
into the linear span of \(u,v\). Its mean contribution to (3)
is zero, and each Gaussian covariance is symmetric and contracts
to zero with the antisymmetric trace tensor. Thus the complete
general-momentum triangle is zero at every \(\epsilon\).

For nonexceptional Euclidean subgraph momenta, the original rank-three
triangle admits the common ultraviolet and infrared convergence strip
\(1/2<\operatorname{Re}\epsilon<1\). The zero then continues
meromorphically. At the zero scalar-output momentum of (1), the
stronger pointwise identity (2) holds as well. No exceptional
infrared pole is used to define a proper ultraviolet counterterm.

Both permitted proper forests are retained for each original source
class:

\[
\begin{array}{c|c}
\text{forest}&\text{complete contribution}\\ \hline
\text{empty}&0\\
\text{the original closed fermion triangle}&0.
\end{array}
\tag{4}
\]

The second line follows from its **calculated zero counterterm**,
not from deleting a superficially divergent subgraph. The complete
triangle also has zero finite part, so it produces no missing finite
scalar-cubic restoring insertion in the inherited normalization.
No independent homogeneous finite scalar-cubic term is added.

## Scope and exact replay

```bash
python stage31/chiral_triangle_zero_sources.py --check
```

The executable re-enumerates all 192 original matchings, retains their
actual proper triangle candidates, proves the three-hatted trace
argument without discarding it, and regenerates the complete JSON
certificate byte for byte.

These are complete **ordinary source** zeros for the two displayed
flavour classes. Their actual classical partners and composed lower
source operations are not set to zero by this result. No zero for
the full source Ward operation or the physical \(Q_2\) is inferred.
