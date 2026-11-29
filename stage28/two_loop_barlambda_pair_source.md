# A complete ordinary one-loop barred-gaugino pair source gate

For the original source
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\), its ordinary
one-loop, order-\(g\), one-vector insertion is **zero with arbitrary
external barred and hatted momentum**. The corresponding gauge-antifield
source insertion is also zero. Under the repository's exact ordinary
gauge BRST identity, these results exclude the possible order-\(g^2\)
rank-three two-hatted-vector source pole.

This is one necessary source-renormalization calculation for the remaining
two-loop inputs. It does not assert that their full action-breaking graph
sums vanish. In particular, it does not remove the original rank-three
two-loop numerator in
[two_loop_remaining_obstruction.md](two_loop_remaining_obstruction.md).

The exact program and certificate are
[two_loop_barlambda_pair_source.py](two_loop_barlambda_pair_source.py)
and [two_loop_barlambda_pair_source.json](two_loop_barlambda_pair_source.json).
All 165 checks pass. The proof below is in the formal Clifford algebra;
the matrix checks retain every source dotted index and every original
barred/hatted vector index, with unrestricted hatted external momentum.

## 1. The complete open bubble

The two original Majorana attachments join the two source gauginos to
the original gaugino-vector vertex. Apart from their original overall
action, colour and Wick coefficients, the spinor numerator is

\[
 \slashed k\,\gamma_M\,(\slashed k-\slashed p)C_d^{-1}.
\]

Both slashes contain the full barred and hatted momenta. No hatted
external component is set to zero. The complete two-denominator
Feynman shift is

\[
 k=\ell+xp,\qquad
 k-p=\ell-(1-x)p,\qquad 0\leq x\leq1.
\]

Define the scalar covariance by
\(\langle\ell_M\ell_N\rangle=
\delta_{MN}\langle\ell^2\rangle/d\); the brackets here are the
isotropic Gaussian average at fixed parameters. The exact averaged
Clifford numerator is

\[
\begin{aligned}
\left\langle
\slashed k\gamma_M(\slashed k-\slashed p)
\right\rangle
&=\frac{\langle\ell^2\rangle}{d}
  \sum_N\gamma_N\gamma_M\gamma_N
 -x(1-x)\slashed p\gamma_M\slashed p\\
&=\frac{d-2}{d}\langle\ell^2\rangle\gamma_M
 -x(1-x)\bigl(p^2\gamma_M-2p_M\slashed p\bigr).
\end{aligned}
\tag{1}
\]

The two Clifford identities in (1) follow directly from
\(\{\gamma_M,\gamma_N\}=-2\delta_{MN}\).
The antisymmetric three-gamma part has vanished by its actual
contractions: the mean contains two identical vectors \(p\), and the
covariance identifies two of its antisymmetric indices. Thus (1)
contains only one-gamma matrices.

For a barred gamma matrix, its original block between two barred
source spinors, with \(C_d^{-1}\) on the right, is zero. For a hatted
gamma matrix, the surviving hatted factor is

\[
 s_0^T\widehat C\Gamma^m s_0=0,
 \qquad (\widehat C\Gamma^m)^T=-\widehat C\Gamma^m,
\tag{2}
\]

because \(s_0\) is commuting. Every term of (1) therefore vanishes
for both source dotted indices and every vector index. This is the
entire meromorphic bubble, before the remaining parameter or radial
integral; its pole and finite part are both zero. Each original Majorana
attachment obeys the same zero, independently of its colour coefficient.

The certificate deliberately retains a nonzero unintegrated rank-three
word in a three-hatted-direction realization. The zero in (1) therefore
does not come from treating odd words as traces.

## 2. Complete source and partner species

The ordinary source has two propagating fermion legs and no antifield.
At one loop and order \(g\), the exhaustive original cubic-vertex
and rigid gauge-fixing-mixing census gives precisely:

| Source insertion | Original attachments | Output |
|---|---:|---|
| Original gaugino-vector vertex | 2 | One vector |
| Gauge gaugino-antifield vertex plus rigid antighost-gaugino mixing | 2 | One gaugino antifield, with one rigid ghost |

All original gauge, ghost, auxiliary and supersymmetry-antifield
vertices are included in the census. No additional connected
one-particle-irreducible family has the required fields. A free
action-antifield vertex has at most one propagating leg; with its
antifield external, its sole internal edge is a bridge. The independent
enumeration verifies this exclusion for every original free antifield
field species. The nonminimal free pair cannot create an additional
one-particle-irreducible ring.

In the second surviving row, the rigid mixing has its full original
\(\Xi^TC_d\slashed k\). Its adjacent fermion propagator cancels it
using

\[
 (\bar{\slashed k}+\hat{\slashed k})^2=-k^2.
\tag{3}
\]

The original dotted source row then meets \(\Xi\), whose dotted
entries are zero. The complete external antifield spinor remains open;
the zero occurs at the source endpoint, before integration.

At rigid degree zero the classical coloured gauge partner is retained:
the ordinary gauge ghost acts on colour \(A\) and on colour \(B\).
Its order-\(g^2\) one-loop ghost/vector insertion has exactly two
attachments. They are the first row above with the source ghost
external. The full partner insertion therefore vanishes by (1).
This conclusion uses neither a colour trace nor a quotient of the
coloured source identity.

## 3. The possible two-vector pole and its Ward identity

Consider the ordinary one-loop source pole at order \(g^2\), at
rigid degree zero. The source has dimension three, left spin zero,
and dotted spin zero or one. With two output fields its vector terms
have one derivative. The full original field, ghost, nonminimal and
antifield census gives the following necessary superset:

| Fields | Derivatives | Hatted-index consequence |
|---|---|---|
| Two barred vectors | One hatted | One free hatted index |
| One barred and one hatted vector | One barred | One free hatted index |
| Two hatted vectors | One hatted | Three free hatted indices |
| One hatted vector and \(D\), \(B\), or \(\bar c^\ddagger\) | None | One free hatted index |
| \(c\bar c\), \(cD^\ddagger\), or \(cB^\ddagger\) | One hatted | One free hatted index |
| \(cV_{\rm hat}^\ddagger\) | None | One free hatted index |
| Two undotted or two dotted gauginos | None | Their ordinary gauge variation still has two fermions |

There are twelve families for source dotted spin zero and three for
source dotted spin one. The latter are the first two rows and the
two-dotted-gaugino row. All are recorded in the certificate.

In the bosonic, ghost and nonminimal families, the one-loop source
has exactly one original fermion path joining its two commuting
constant-spinor endpoints. After the local pole is extracted, only
the displayed free hatted indices remain. Internal metrics cannot
contract two slots of one antisymmetric blade without giving zero.
Thus every one-hatted-index family contains exactly the vanishing
factor (2), possibly multiplied by scalar dimension polynomials.
The two-fermion source poles cannot contribute to the gauge
ghost/vector Ward coefficient.

The only unresolved bosonic tensor before imposing that Ward identity
is therefore the genuine rank-three possibility

\[
 \epsilon_{\dot a\dot b}
 (s_0^T\widehat C\Gamma^{[mnr]}s_0)
 \widehat V_m^C\,\partial_{\hat r}\widehat V_n^D.
\tag{4}
\]

It is explicitly retained. At independent incoming vector momenta
\(p,q\), its most general local one-derivative vertex is an
arbitrary colour coefficient of each of

\[
 \epsilon_{\dot a\dot b}
 (s_0^T\widehat C\Gamma^{[mnr]}s_0)p_r,
 \qquad
 \epsilon_{\dot a\dot b}
 (s_0^T\widehat C\Gamma^{[mnr]}s_0)q_r.
\tag{5}
\]

Ordinary gauge BRST is exact in the original pure-SYM BMHV
prescription. In its complete coloured-source Ward identity, the
lower one-vector pole and its ghost/vector partner pole vanish by
Sections 1 and 2. Every source-antifield or nonminimal alternative
that could contribute to this Ward coefficient vanishes by the full
table above. The coupling and field accounting at order \(g^2\),
with external fields \(c,V\), is explicit: the nonlinear gauge
variation of a possible order-\(g\) one-vector source pole is zero
with that pole; the renormalized coloured partner contains exactly
the zero bubble already enumerated. A bulk gauge-antifield bracket
acting on the original two-gaugino source retains two fermion
fields, or begins at a higher coupling degree. The free
vector-antifield gauge term cannot act on this source. Thus none of
these bulk brackets supplies an additional \(c,V\) term. What
remains is precisely the linear gauge variation of (5), which must
be transverse in both independent momenta.

Contracting its first vector index with \(p_m\) kills the first
tensor in (5), while the second gives
\(p_mq_r(s_0^T\widehat C\Gamma^{[mnr]}s_0)\).
Contracting its second vector index with \(q_n\) kills the second
tensor while testing the first. These two polynomials are nonzero
for a general three-form and independent momenta. Both colour
coefficients must therefore vanish, separately. The exact symbolic
certificate checks the two Ward equations without any colour relation.

This proves that (4) is absent from the complete ordinary source pole.
It does not set the original rank-three state bilinear to zero.

## 4. Boundary

The ordinary order-\(g^2\) two-fermion source poles, the
rigid-degree-one source-antifield terms at that order, their finite
continuations, and the full two-loop action-breaking sums are not
computed in this packet. They remain part of the source/partner
matching for \(f\bar\lambda^2\) and \(\bar\lambda^3\).
The higher-rank constant-state invariant in the separate original
two-loop numerator is still retained.

```bash
python stage28/two_loop_barlambda_pair_source.py --check
```
