# The open coloured partner and the nonzero source-pole variation

The source is the ordered original polynomial
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e}\).
The original massless pure gauge-multiplet BMHV action, Majorana
conventions and Feynman gauge are those of Stage 25.
Every final hatted spinor index remains open. External momenta are
arbitrary barred momenta.

The ordinary coloured partner vanishes at two loops and coupling
degree three, including its proper poles and the ordinary one-loop
bulk and split-mixing remainders. The newly computed ordinary source
pole nevertheless has a **nonzero** supersymmetry variation.
These are different insertions.

## 1. The original classical partner

The complete gauge part, with the ghost moved to the front and the
three source fermions kept in their original order, is

\[
\begin{aligned}
s_0(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
                         \bar\lambda^E_{\dot e})
=-gc^x\bigl(&
F_{Axy}\bar\lambda^y_{\dot a}\bar\lambda^B_{\dot b}
                             \bar\lambda^E_{\dot e}\\
&+F_{Bxy}\bar\lambda^A_{\dot a}\bar\lambda^y_{\dot b}
                             \bar\lambda^E_{\dot e}\\
&+F_{Exy}\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
                             \bar\lambda^y_{\dot e}\bigr).
\end{aligned}
\tag{1}
\]

Its direct supersymmetry variation vanishes at the actual constant
source endpoints, with no equation of motion imposed. The auxiliary
term and the barred-barred and hatted-hatted curvature terms preserve
the undotted chirality of the rigid spinor and cannot reach the
dotted source row. The mixed curvature has the remaining factor
\(s_0^T\widehat C\Gamma_m s_0=0\).
The certificate checks every original curvature pair and the
auxiliary term for both dotted source entries.
Consequently there is no direct source defect in this channel.

The field-output partner in (1) obtains its rigid ghost from the
original mixing

\[
i\bar c\,\partial_M(\Xi^TC_d\gamma^M\Lambda).
\tag{2}
\]

The full slash in (2) cancels the adjacent full propagator through
\((\bar{\slashed k}+\hat{\slashed k})^2=-k^2\).
No barred-slash replacement is made.

## 2. All original paths and proper boundaries

The complete two-loop one-particle-irreducible census is

| Remaining original action vertices | Graphs |
|---|---:|
| Two gaugino-vector vertices | 144 |
| One gaugino-vector and one ghost-vector vertex | 18 |
| Two ghost-vector vertices | 6 |
| Total | **168** |

There are 456 proper one-loop cycles. In 288 cycles the two edges
adjacent to (2) lie inside; in 168 they both lie outside. None splits
the original inverse-propagator cancellation across a subtraction
boundary. Every original source-colour rotation in (1) is retained
separately. The proof does not require a colour or Wick-sign
cancellation.

After the cancellation in (2), the graph has four constant endpoints:
three dotted source endpoints and the undotted rigid endpoint. Its
two other endpoints are the unrestricted final fermions. At least
one actual path therefore has two constant endpoints.

For a source-to-source path with \(j\) original gaugino-vector
vertices, the Clifford word contains \(2j+1\) matrices. Its barred
chirality requires an even number of barred matrices, so its hatted
rank is odd.
For a rigid-to-source path with \(j\) such vertices, cancellation
of the adjacent propagator leaves \(2j\) matrices. The opposite
barred endpoint chiralities require an odd number of barred
matrices, so its hatted rank is again odd.

The rank-one constant bilinear vanishes by transpose. The first
remaining constant-path rank is three. The open paths retain
**every** chirality-compatible rank; rank-one and rank-two open rows
are not discarded.

The entire graph contains at most four matrices after (2). A
rank-three antisymmetric constant blade cannot contract two of its
own indices. With no external hatted momenta or vectors, the
remaining isotropic integrations supply only metrics. They would
therefore need at least three blade indices outside that rank-three
path. At most one is available. The complete integrated tensor is
zero.

This is an integrated meromorphic identity. It does not assert that
every unintegrated loop-momentum numerator is zero. The certificate
retains the nonzero pre-integration rank possibilities and verifies
their metric contractions explicitly. In particular,

\[
\begin{array}{c|c}
\text{Antisymmetric blade ranks}&
\text{Admissible cross-blade metric pairings}\\ \hline
(3,1,0)&0\\
(3,0,1)&0\\
(3,2,1)&6
\end{array}
\tag{3}
\]

The last line is an essential nonzero control; it requires six
matrices and is absent from the coloured-partner graph census.

Taylor expansion and pole extraction retain the original open
matrices and endpoint chiralities. They cannot increase this matrix
budget. The ledger records the inside and outside matrix count on
every actual path for each of the 456 proper cycles. The same
isotropic argument therefore applies after sewing each complete
open pole tensor, including source-containing cycles.

The one-loop bulk and mixing remainders are independently included:

| Original counterterm | Remaining graphs |
|---|---:|
| Gaugino kinetic tensor | 6 |
| Ghost kinetic tensor | 3 |
| Split barred/hatted rigid mixing | 3 |
| Vector or auxiliary quadratic tensor | 0 |

Their matrix budget is at most two, and the compulsory
constant-to-constant path has odd hatted rank. Its entire tensor is
zero. Split mixing is counted with its actual extra matrix; the
full-slash cancellation is not incorrectly applied to it.
The result holds for arbitrary Laurent and finite scalar
coefficients multiplying the stated original tensor class.

## 3. The ordinary source counterterm has a nonzero variation

Equation (11) of
[q2_outer_source_pole.md](q2_outer_source_pole.md) is the prepared
ordinary source amplitude. Its overall source counterterm is its
negative. The hatted vector variation is fixed by the original
four-component convention:

\[
s_d\widehat V_M^D
=i\Xi^TC_d\hat\gamma_M\Lambda^D,
\qquad
\Xi_4^TC_4\gamma_5=(0,-1,0,0).
\tag{4}
\]

Thus the rigid term in (4) is
\(-i(s_0^T\widehat C\Gamma_M)_v\lambda_-^{D,v}\).
The counterterm is the negative of the prepared ordinary source
pole. With the corrected original vector-propagator sign, it gives the following
contribution, with final fields ordered as
\(\lambda_-^{D,v}(p)\bar\lambda^C_{\dot c,u}(r)\):

\[
\boxed{
\begin{aligned}
&-\frac{ig^3(p\cdot r)}{48(16\pi^2)^2\epsilon}
\sum_{x,y}\Big[
\epsilon_{\dot a\dot b}\delta_{\dot e\dot c}
(F_{ADx}F_{Byx}+F_{Ayx}F_{BDx})F_{ECy}\\
&\qquad
-\epsilon_{\dot a\dot e}\delta_{\dot b\dot c}
(F_{ADx}F_{Eyx}+F_{Ayx}F_{EDx})F_{BCy}\\
&\qquad
+\epsilon_{\dot b\dot e}\delta_{\dot a\dot c}
(F_{BDx}F_{Eyx}+F_{Byx}F_{EDx})F_{ACy}
\Big]\\
&\quad\times\sum_{m,n,r'}
(s_0^T\widehat C\Gamma^{[mnr']}s_0)
(s_0^T\widehat C\Gamma_{[nr']})_u
(s_0^T\widehat C\Gamma_m)_v .
\end{aligned}}
\tag{5}
\]

The symbol \(r'\) is a summed hatted index; \(r\) is the
independent external momentum. Reversing the two final Grassmann
fields reverses the displayed coefficient's sign.
No source colour or dotted index is contracted away.
The original \(\widehat V,\bar\lambda\) source pole has zero
rigid degree; equation (4) supplies its one rigid ghost.

The variation in (4) appends an open hatted row. It introduces no
closed metric cycle or epsilon-dependent scalar factor. Equation
(5) is therefore a pole contribution; it is not a finite
pole-extraction commutator or a restored \(Q_2\) coefficient.

The tensor in (5) is nonzero. Its complete array is verified for an
arbitrary symbolic commuting spinor in the three-direction
negative-Clifford algebra. Closing either output with the original
constant spinor gives zero, because it then becomes a rank-two or
rank-one constant bilinear. This explicitly explains why the Stage
29 terminal contraction does not determine (5); the implementation
audit is [q2_open_output_scope.md](q2_open_output_scope.md).

## 4. Exact scope of the remaining calculation

Equation (5) is the contribution from the calculated ordinary
\(\widehat V,\bar\lambda\) source pole. The complete open
source/partner recovery identity additionally requires the
action-breaking insertion with the rank-three, open-rank-two,
open-rank-one tensor, and every ordinary source-antifield and local
contact term that can reach the same outputs.
The coloured-partner zero proved here does not replace those terms.
The required Laurent coefficient and its finite part have not been
calculated by Stage 29's final constant-state contraction.

They are subsequently treated with the actual open endpoints in
[q2_open_breaking_tensor.md](q2_open_breaking_tensor.md): the direct
mixed-momentum simple pole cancels (5), and the finite massive
Taylor moment is calculated. That rearranged finite moment is not
identified with the physical massless recovery coefficient.

Independent homogeneous finite source/partner changes remain zero
in the preceding prescription. This does not set loop-generated
finite kernels to zero: the finite triangle is kept throughout.
No physical current-normalization conclusion is drawn.

## 5. Reproduction

[q2_open_partner_recovery.py](q2_open_partner_recovery.py) performs
2,992 exact checks. The certificate is
[q2_open_partner_recovery.json.gz](q2_open_partner_recovery.json.gz),
and the complete original graph and proper-boundary records are
[q2_open_partner_recovery_graphs.json.gz](q2_open_partner_recovery_graphs.json.gz).
Both gzip files are deterministic.

```
python stage30/q2_open_partner_recovery.py --check
```

The replay compares the complete decompressed ledger and includes
nonzero open-rank-one, open-rank-two and rank-three/two/one controls.
