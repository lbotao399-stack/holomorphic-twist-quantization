# The ordinary two-loop coloured partner of the completed cubic sources

**Output-scope qualification.** The original terminal constant-spinor
checks in this packet are not alone a proof with every hatted output
row open. The [new open three-gaugino partner calculation](q2_open_partner_recovery.md)
provides that proof separately for the three-gaugino source, using the
actual path and isotropic-pairing census while retaining all open rows.
The [implementation audit](q2_open_output_scope.md) explains the
distinction. In particular neither partner zero removes the nonzero
ordinary source-counterterm variation computed in the new packet.

The original completed sources are
\(\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\)
and
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e}\).
This calculation concerns their ordinary classical-partner insertions
at \(g^3\), with one selected rigid ghost, into the respective original
field outputs \((\Lambda^C_c,V^D_\nu)\) and
\((\Lambda^C_c,\Lambda^D_d)\).
All external momenta are arbitrary barred momenta; every internal
hatted momentum, original Majorana orientation, and vector index remains.
The original massless pure gauge-multiplet action and Feynman gauge are
those of [Stage 25](../stage25/model.py).

The ordinary coloured partner contributes zero to these specified
field-output coefficients. This is a calculation of the partner
insertion itself, including its proper counterterms; it does not infer
that result from the evanescent-breaking graph sum.
Independent homogeneous finite source and partner changes are zero,
as in the preceding source prescription. The separate overall
ordinary source/partner pole difference and Noether-current matching
are not identified by this result.

## 1. The actual completed source and its antibracket

With the fixed selected rigid spinor of the original conventions, the
completed field strength is

\[
\mathfrak f^A
=\frac{i}{2}\left(
\partial_{+\dot0}V^A_{+\dot1}
-\partial_{+\dot1}V^A_{+\dot0}
+gF_{Axy}V^x_{+\dot0}V^y_{+\dot1}
\right)+\lambda_-^{A,\ddagger}.
\tag{1}
\]

The coefficient of the antifield is exactly \(+1\), as fixed in
[the original construction](../stage25/report/dr_composite.tex).
Restoring the rigid ghost as a spurion restores its original factor
on the antifield term. No new continuation is chosen here.

The original vector variation is
\(sV_M=\nabla_Mc+i\Xi^TC_d\gamma_M\Lambda\).
Its rigid part acts on the field-strength polynomial in (1) as

\[
\begin{aligned}
s\!\left[
\frac{i}{2}
(\partial_{+\dot0}V^A_{+\dot1}
-\partial_{+\dot1}V^A_{+\dot0})
\right]_{\rm rigid}
&=-[C_d\bar\gamma^\mu\partial_\mu\Lambda^A]_{\lambda_-},
\\
s\!\left[
\frac{ig}{2}F_{Axy}V^x_{+\dot0}V^y_{+\dot1}
\right]_{\rm rigid}
&=-gF_{Axy}
[C_d\bar\gamma^\mu V^x_\mu\Lambda^y]_{\lambda_-}.
\end{aligned}
\tag{2}
\]

The original antifield antibracket contributes the nonzero opposite
barred polynomial and its hatted continuation:

\[
\begin{aligned}
(S_d,\lambda_-^{A,\ddagger})\big|_{\rm fields}
={}&[C_d\bar\gamma^\mu\partial_\mu\Lambda^A]_{\lambda_-}
+gF_{Axy}[C_d\bar\gamma^\mu V^x_\mu\Lambda^y]_{\lambda_-}
\\
&+[C_d\hat\gamma^m\hat\partial_m\Lambda^A]_{\lambda_-}
+gF_{Axy}[C_d\hat\gamma^m\hat V^x_m\Lambda^y]_{\lambda_-}.
\end{aligned}
\tag{3}
\]

Equations (2) and (3) cancel their barred terms, including the
interaction term, as an off-shell antibracket identity.
Neither polynomial is set to zero by a field equation. The remaining
hatted polynomial is precisely the original source defect
\(E_{\mathfrak f}\). It belongs to the breaking calculation, not to a
replacement of the four-dimensional classical partner.

The fixed-spinor gauge-fixing term in the antifield bracket either
contains a second rigid ghost or the original zero hatted
rank-one spinor bilinear; it supplies no additional term at the
selected rigid degree. The original barred-gaugino supersymmetry
variation is zero after all barred, mixed and hatted curvature and
auxiliary terms have been retained. Its hatted terms use the exact
rank-one and antisymmetric rank-two identities in (7) below.

Consequently the complete four-dimensional classical partners at
this rigid degree are their ordinary gauge rotations:

\[
\begin{aligned}
s_0(\mathfrak f^A\bar\lambda^B_{\dot b}
                  \bar\lambda^E_{\dot e})
={}&-g c^x\left(
 F_{Axy}\mathfrak f^y\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}
+F_{Bxy}\mathfrak f^A\bar\lambda^y_{\dot b}\bar\lambda^E_{\dot e}
+F_{Exy}\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^y_{\dot e}
\right),
\\
s_0(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
                          \bar\lambda^E_{\dot e})
={}&-g c^x\left(
 F_{Axy}\bar\lambda^y_{\dot a}\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}
+F_{Bxy}\bar\lambda^A_{\dot a}\bar\lambda^y_{\dot b}\bar\lambda^E_{\dot e}
+F_{Exy}\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\bar\lambda^y_{\dot e}
\right).
\end{aligned}
\tag{4}
\]

The ghost is moved to the front with its actual graded signs.
The source fields retain their original order.
Every colour rotation in (4) is kept independently. None is removed
by taking a colour trace.
The antifield part of \(\mathfrak f\) in (4) has an external
antifield and cannot contribute to the stated field-output block:
an original antifield has no propagator.

## 2. Complete original graph census

The rigid ghost in an ordinary field-output graph of (4) comes from
the original quadratic gauge-fixing mixing

\[
i\bar c\,\partial_M(\Xi^TC_d\gamma^M\Lambda).
\tag{5}
\]

The remaining original vertices at the required coupling degree are
the gaugino-vector, three-vector, ghost-vector and four-vector
vertices. Pure gauge auxiliary fields have only their original
quadratic action and no missing interacting vertex in this census.
There is no action-antifield graph with field-only outputs.

The complete two-loop one-particle-irreducible attachments are:

| Original partner source fields | Source coupling degree | Attachments | All proper one-loop cycles |
|---|---:|---:|---:|
| \(cV\bar\lambda\bar\lambda\) | 1 | 226 | 588 |
| \(cVV\bar\lambda\bar\lambda\) | 2 | 42 | 96 |
| \(c\bar\lambda\bar\lambda\bar\lambda\) | 1 | 168 | 456 |
| Total | | **436** | **1,140** |

The counts label the original field slots and pair every propagator.
They precede a choice of external colour assignment; all three
independent source-colour rotations in (4) obey the same individual
graph zeros. No cancellation between Wick signs or symmetry factors
is needed. The linear and nonlinear vector tensors of the source
are independent barred tensors throughout the proof.

## 3. Exact original endpoint tensors

The mixing slash cancels its adjacent full fermion propagator by

\[
(\bar{\slashed k}+\hat{\slashed k})^2=-k^2.
\tag{6}
\]

This uses both BMHV momentum parts. Keeping just its barred part
would leave a different insertion.

The original commuting hatted spinor satisfies

\[
s_0^T\widehat C\Gamma^m s_0=0,
\qquad
s_0^T\widehat C\Gamma^{[m}\Gamma^{n]}s_0=0.
\tag{7}
\]

These follow from the original charge-conjugation transpose
identities. A rank-three word is not set to zero.

Follow the actual remaining fermion path from the rigid spinor after
(6). There are at most two gaugino-vector vertices on this path.
The full graph census falls into the following seven exact classes:

| Actual original path | Attachments |
|---|---:|
| Mixing reaches an original dotted source directly | 140 |
| One vector vertex and one propagator reach a dotted source | 134 |
| Two vector vertices reach a dotted source; their vector indices are paired | 40 |
| Two vector vertices reach a dotted source; both vector indices are barred | 32 |
| Path ends on an external fermion; a direct dotted-source propagator remains | 50 |
| Path ends on an external fermion; the remaining pair uses the same internal vector | 32 |
| Path ends on an external fermion; the remaining pair uses a barred vector | 8 |

For a direct dotted endpoint, the remaining original tensor is the
dotted entry of \(\Xi\), which is zero. For one vector vertex the
complete tensor is

\[
\left[\Xi^TC_d\gamma_M\slashed k C_d^{-1}
\right]_{\bar\lambda_{\dot a}}=0
\quad\text{for every barred or hatted }M.
\tag{8}
\]

For barred \(M\), the barred-slash term has the wrong barred chirality,
and the hatted-slash term contains the first bilinear in (7).
For hatted \(M\), the roles interchange. Thus (8) holds at arbitrary
barred and hatted \(k\), before integration.

For two vertices with both indices barred, the actual tensor is

\[
\left[\Xi^TC_d\gamma_\mu\slashed k
\gamma_\nu\slashed q C_d^{-1}\right]_{\bar\lambda_{\dot a}}=0.
\tag{9}
\]

Here \(k\) and \(q\) have independent arbitrary barred and hatted
parts. Zero or two hatted slashes give the wrong barred chirality;
one hatted slash gives (7).

If the vector indices of these two vertices are paired, the barred
part is again (9). In the hatted part the only possible odd hatted
words have one or three matrices. The three-matrix words have the
actual repeated vector index and reduce exactly:

\[
\begin{aligned}
\sum_m\Gamma^m\Gamma^r\Gamma_m&=(d-6)\Gamma^r,
\\
\sum_m\Gamma^m\Gamma_m\Gamma^r
&=-(d-4)\Gamma^r,
\\
\sum_m\Gamma^r\Gamma^m\Gamma_m
&=-(d-4)\Gamma^r.
\end{aligned}
\tag{10}
\]

Thus every such endpoint is rank one and zero by (7). This argument
does not invoke a value for a rank-three constant-spinor invariant.

If the rigid path ends at an external fermion, the remaining
source-source contraction supplies one of

\[
\left[\slashed k C_d^{-1}
\right]_{\bar\lambda_{\dot a},\bar\lambda_{\dot b}}=0,
\qquad
\left[\slashed k\gamma_\mu\slashed q C_d^{-1}
\right]_{\bar\lambda_{\dot a},\bar\lambda_{\dot b}}=0.
\tag{11}
\]

The first identity uses barred chirality or the rank-one bilinear;
the second uses barred chirality for zero/two hatted slashes and
the rank-one bilinear for one. If the vector in the second
contraction is hatted and joins the rigid path, that path instead
contains
\(\Xi^TC_d\hat\gamma^m\Lambda_{\rm external}\), whose complete
original constant-spinor tensor is zero by (7). Thus both parts of
the internal vector contraction are handled separately.

Equations (6)–(11) prove that every original bare partner numerator
is zero. No loop integral, Taylor truncation, chosen external
polarization or colour identity enters this step.

## 4. Proper-pole boundaries and counterterm remainders

Every proper one-loop one-particle-irreducible cycle of the 436
graphs is enumerated, including cycles that are superficially
convergent. The quadratic mixing vertex has exactly two incident
propagator edges. Any one-particle-irreducible cycle contains either
both or neither. Hence (6) is performed wholly inside or wholly
outside every proper pole extraction; it never cancels an
unsubtracted outside propagator against an inside counterterm.

The remaining zeros in (8), (9) and (11) are original chirality
identities or rank-one transpose identities, preserved by linear
Taylor expansion and scalar pole extraction with the spinor indices
left open. For (10), the certificate separately expands every
possible contiguous inner segment of each of the three repeated-index
words into the original antisymmetric hatted Clifford basis and then
sews the outside words. Each term separately has rank one.
A disconnected choice in a three-letter word consists only of
single-letter segments and leaves that same repeated-index word.
Thus the proper subtraction cannot expose an uncomputed rank-three
coefficient behind the complete-tensor zero.

This check separates closed inner hatted metrics from dimensions
created by the outside sewing. No cancellation between their Laurent
coefficients is used. Source-containing cycles are included.
Since the complete graph is one-particle irreducible and has two
loops, a proper ultraviolet subgraph has at most one loop; this
cycle census exhausts the proper ultraviolet subgraphs.

At total \(g^3\), a one-loop ordinary bulk counterterm inserted in a
remaining one-loop partner graph can only be quadratic. The nonlinear
field-strength source already costs \(g^2\) and has no such
remainder. The full remaining-graph census is:

| One-loop counterterm | Linear \(\mathfrak f\bar\lambda^2\) partner | \(\bar\lambda^3\) partner |
|---|---:|---:|
| Gaugino kinetic | 4 | 6 |
| Ghost kinetic | 2 | 3 |
| Vector kinetic | 0 | 0 |
| Auxiliary kinetic | 0 | 0 |
| Rigid gauge-fixing mixing | 2 | 3 |
| Total | **8** | **12** |

Independent barred, hatted and hatted axial gaugino kinetic
coefficients are retained. After (6), their exact endpoint tensors
are

\[
\begin{aligned}
\left[\Xi^TC_d\bar{\slashed k}\slashed kC_d^{-1}
\right]_{\bar\lambda_{\dot a}}&=0,
\\
\left[\Xi^TC_d\hat{\slashed k}\slashed kC_d^{-1}
\right]_{\bar\lambda_{\dot a}}&=0,
\\
\left[\Xi^TC_d\hat{\slashed k}\gamma_5\slashed kC_d^{-1}
\right]_{\bar\lambda_{\dot a}}&=0.
\end{aligned}
\tag{12}
\]

The ghost counterterm retains the direct zero dotted endpoint.
Independent barred and hatted corrections to the mixing itself are
the same identities (12). All twenty remainders therefore vanish
for arbitrary scalar Laurent coefficients, including positive
powers of \(\epsilon\) in a regular finite coefficient.

In the declared minimal source/partner prescription, the result is

\[
\boxed{
\left.R^{(2)}s_0
(\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e})
\right|_{g^3;\,\Lambda^C_c,V^D_\nu}=0,
\qquad
\left.R^{(2)}s_0
(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
 \bar\lambda^E_{\dot e})
\right|_{g^3;\,\Lambda^C_c,\Lambda^D_d}=0.
}
\tag{13}
\]

This is the entire ordinary meromorphic insertion in these blocks,
with its proper pole subtractions and bulk/mixing counterterms.
An independent finite redefinition of a partner is excluded by the
stated normalization, not by (13). The ordinary overall partner
counterterm in these field-output blocks is zero because the
prepared partner amplitude is identically zero.

## 5. Verification and boundary

[q2_coloured_partner.py](q2_coloured_partner.py) records all 436
original graphs, all 1,140 proper cycles and all twenty counterterm
remainders. Its 4,215 exact checks include the two nonzero tree
polynomials in (2) and their exact cancellation by (3), independent
symbolic barred/hatted loop momenta, arbitrary commuting hatted
spinor coordinates, all original spinor/vector entries, and separate
one- and three-direction hatted Clifford realizations.
The formal continuation is established by (7)–(12) and the open
inner-segment calculation, rather than inferred from those matrix
dimensions.

The script accepts the reproducibility command
\(\texttt{python stage30/q2_coloured_partner.py --check}\).

The additional result (13) closes the ordinary classical-partner
field-output block left separate in
[q2_matching.md](q2_matching.md).
It does not supply the complete ordinary source-pole tensor
\(\delta\mathcal O^{(2)}\), the difference
\((S_d,\delta\mathcal O^{(2)})-\delta P^{(2)}\), or the joint
lower-source/contact normalization. Those terms must be matched
before identifying the remaining full \(s_2\) coefficients.
The physical current normalization and full general \(Q_2\) are
separate requirements.
