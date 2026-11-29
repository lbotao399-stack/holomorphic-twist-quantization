# Independent complete ordinary-census and actual-partner review

This review reconstructs the original graphs from their field species.
It imports no primary graph, source, census, aggregate or integral
module. Pairings are independently enumerated, one-particle
irreducibility is tested by a multigraph low-link algorithm, and all
flavour products are rebuilt from edge incidence and the original source
slots. The actual partner integral reuses only the previously independent
calculation in `chiral_primitive_review.py`.

The source, coupling degree and kinematics are those of the calculation:
\(\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\star j})\), zero gauge
coupling, zero masses, \(y^3\bar y\), and outputs
\(\phi^k(0),\Psi^\ell(p)\) with fully continued \(p^2>0\).
The actual cubic-antiscalar partner is checked with outputs
\(\Psi^k_\alpha(0),\Psi^\ell_\beta(p)\).

## 1. Independent eighteen-class ordinary census

The code considers all 35 multisets of four original cubic interaction
vertices. Auxiliary balance requires equal numbers of holomorphic and
antiholomorphic auxiliary vertices. Scalar balance requires two more
holomorphic than antiholomorphic Yukawa vertices. These constraints
leave exactly the two original pools:

| Original action vertices | Independently enumerated irreducible contractions | Topology classes |
|---|---:|---:|
| Three holomorphic Yukawa, one antiholomorphic Yukawa | 1440 | 16 |
| Two holomorphic Yukawa, one auxiliary vertex of each chirality | 64 | 2 |

Every individual contraction is assigned its full flavour tensor by
following the original propagator identifications. Only dummy indices
are renamed when comparing tensors. The fixed source indices
\(i,j\) and output indices \(k,\ell\) remain distinct. Every
original proper cyclic edge subset is independently enumerated and
power-counted; its role, vertex species and boundary fields match the
published census.

The resulting 18 class indices, graph incidences, multiplicities, flavour
tensors, output spinor structures and proper subgraphs agree with
`chiral_ordinary_complete.json`. There are 17 distinct flavour tensors.
The mixed scalar self-energy and the exact auxiliary-scalar tadpole have
the same flavour tensor and different original topologies; the tadpole
is kept as its own zero row.

The numerical kernel attached to every independently reconstructed row
is checked against the separately calculated family formula. The review
does not multiply the original matching multiplicities into those
already summed coefficients a second time. In particular, the canonical
four-Yukawa class 1 is the open primitive, and class 12 is the scalar
primitive.

## 2. Exact one-multiplet aggregate

With one chiral multiplet, all flavour products equal \(\bar y y^3\).
The coefficient of the original scalar-output plus-fermion word is

\[
\boxed{
\frac{137}{216}
 +\frac1{36}\left(53\frac{\hat p^2}{p^2}
                  -13\frac{(\hat p^2)^2}{(p^2)^2}\right)
       \log\frac{p^2}{\mu^2}
 -\left(\frac{29}{8}+2\zeta(3)\right)\frac{\hat p^2}{p^2}
 +\frac{77}{72}\frac{(\hat p^2)^2}{(p^2)^2}.
}
\tag{1}
\]

The coefficient of the separate full spinor word
\(s_+\hat{\slashed p}\bar{\slashed p}\Psi(p)/p^2\) is

\[
\boxed{
\frac{\zeta(3)}2-\frac59
 +\frac7{24}\frac{\hat p^2}{p^2}
 +\frac1{36}\left(1-\frac{\hat p^2}{p^2}\right)
        \log\frac{p^2}{\mu^2}.
}
\tag{2}
\]

Both multiply \(\bar y y^3\phi(0)/(16\pi^2)^2\). The original
source row \(s_+\) remains in (2), and its full continued output is
not identified with the plus-fermion word multiplying (1).

Independent coefficient sums include

\[
\begin{aligned}
\frac1{27}+\frac4{72}+\frac2{12}-\frac1{12}
 +\frac16+\frac1{24}+\frac14&=\frac{137}{216},\\
\frac{11}{36}+\frac46+\frac12&=\frac{53}{36},\\
-\frac1{36}-\frac4{12}&=-\frac{13}{36},\\
-\frac{29}{60}-\frac3{40}+\frac1{60}-\frac1{72}&=-\frac59,\\
\frac15+\frac1{10}+\frac15&=\frac12,\\
-\frac3{20}+\frac{11}{20}-\frac3{20}+\frac1{24}&=\frac7{24}.
\end{aligned}
\tag{3}
\]

The summed strict source counterterm is

\[
\boxed{
\frac{\bar y y^3}{\epsilon(16\pi^2)^2}
\left(\frac19+\frac4{12}+\frac14\right)\phi\psi_+
=\frac{25\bar y y^3}{36\epsilon(16\pi^2)^2}\phi\psi_+.
}
\tag{4}
\]

The logarithmic and finite hatted coefficients in (1),(2) are compared
as exact symbolic polynomials, including their distinct full output
tensors. These checks confirm the aggregate; they do not identify it
with a physical charge.

## 3. Complete cubic-antiscalar partner

The actual original partner is

\[
-\frac{i\sqrt2}{2}
\sum_{m,n}\bar y^{jmn}\bar\phi_i\bar\phi_m\bar\phi_n.
\tag{5}
\]

Among all 20 multisets of three original cubic vertices, field balance
for two Majorana outputs permits only three holomorphic Yukawa vertices.
Independent pairing enumeration gives exactly 288 irreducible graphs.
Every graph consists of the three scalar edges from the source to the
three Yukawa vertices and a two-edge open fermion path through those
vertices.

The spectator scalar \(\bar\phi_i\) attaches at three distinct
positions, producing the following complete tensors:

\[
\begin{aligned}
&\sum_{a,b,c,d}\bar y^{jab}y_{icd}y_{kac}y_{\ell bd},
&&\text{spectator at the middle},\\
&\sum_{a,b,c,d}\bar y^{jab}y_{ikc}y_{acd}y_{b d\ell},
&&\text{spectator at the zero-momentum endpoint},\\
&\sum_{a,b,c,d}\bar y^{jab}y_{i\ell c}y_{acd}y_{bdk},
&&\text{spectator at the }p\text{ endpoint}.
\end{aligned}
\tag{6}
\]

For each position, the multiplicity is

\[
\underbrace{3!}_{\text{ordered endpoint/middle vertices}}
\underbrace{2^3}_{\text{original fermion-slot choices}}
\underbrace{2}_{\text{remaining source scalar assignments}}
=96.
\tag{7}
\]

Keeping the two source coupling slots ordered produces six raw classes
of 48 contractions. Applying the original symmetry of \(\bar y\)
gives precisely the three canonical classes in (6), each of 96
contractions. The independent enumeration verifies both groupings.
Exchanging the two output labels fixes the middle class and exchanges
the two endpoint classes.

The original source factor, vertex halves, expansion factor and fermion
propagator factors give, after factoring out \(i\sqrt2\),

\[
96\,\frac1{3!}\left(-\frac12\right)
\left(\frac12\right)^3(-i)^2=1.
\tag{8}
\]

The full vertex for each flavour tensor in (6) is therefore

\[
\boxed{
\frac{i\sqrt2}{(16\pi^2)^2}
\left(\frac14-\frac{\hat p^2}{2p^2}\right)
\left[C_d\frac{1+\gamma_5}{2}\right]_{\alpha\beta}.
}
\tag{9}
\]

Its exact all-\(\epsilon\) Gamma quotient agrees with the previously
independent direct integration. The full nondegenerate charge tensor
stays open. A Majorana density carries half the complete vertex
coefficient. Thus in the one-multiplet specialization the vertex scalar
coefficient is \(3/4-3\hat p^2/(2p^2)\), and the density coefficient
is \(3/8-3\hat p^2/(4p^2)\), after factoring out
\(i\sqrt2\bar y y^3/(16\pi^2)^2\).

### Actual proper subgraphs and the \(\phi,F\) channel

The proper cyclic edge subsets of every partner graph consist of two
triangles and one four-edge cycle. Their superficial degrees are exactly

\[
-1,\qquad-1,\qquad-2.
\tag{10}
\]

Consequently there is no proper ultraviolet counterterm. The independent
Gamma integral also has zero overall pole. These statements follow from
the complete proper-edge census and full tensor integral.

For a \(\phi,F\) output, species balance leaves only two holomorphic
Yukawa vertices and one holomorphic auxiliary vertex. The review checks
all 20 original vertex pools and finds no irreducible \(\phi,F\)
partner graph. No auxiliary field is eliminated.

The primary partner file provides its literal full spinor-entry Wick
replays. This review independently reconstructs all graph and slot
multiplicities, all flavour products, source normalization, proper
regions and the full integrated partner coefficient; it does not label
the primary Wick replay as an independent matrix calculation.

## 4. Verification and scope

```bash
python stage31/chiral_complete_census_review.py --check
```

The corrected generated ordinary table was also checked by compiling
all 51 inline/display mathematical expressions with LaTeX. The rendered
one-multiplet expression and a flavour product containing \(\ell\)
were inspected; powers, index boundaries and counterterm fractions are
well formed.

This closes the independent census and aggregate checks for the stated
ordinary source and actual classical partner. General output momenta,
composed lower-source operations, bulk brackets, physical-current
normalization and complete physical \(Q_2,Q_3\) retain their separate
scope.
