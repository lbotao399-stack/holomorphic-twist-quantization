# Direct original two-loop breaking with both hatted spinor outputs open

The original source is
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e}\).
This calculation evaluates the original action-breaking insertion at
coupling degree three in the tensor sector

\[
\sum_{m,n,r'}
(s_0^T\widehat C\Gamma^{[mnr']}s_0)
(s_0^T\widehat C\Gamma_{[nr']})_u
(s_0^T\widehat C\Gamma_m)_v.
\tag{1}
\]

Both final hatted indices \(u,v\) remain free. Every source colour,
source dotted index, original barred output spinor entry and barred
momentum component is retained. The result is obtained from the
original Majorana diagrams, independently of the source Ward
consistency prediction.

The prepared mixed-momentum pole is nonzero and cancels the
**corrected** ordinary source-counterterm contribution. The finite
massive Taylor moment is also computed, but it is not the physical
finite recovery coefficient.

## 1. Original insertion and complete census

The original field part of the BMHV action defect is

\[
\Delta^{(0)}
=-\frac g2F_{xyz}
(C_d\gamma^M)_{ij}\Lambda_i^x
(i\Xi^TC_d\gamma_M\Lambda^y)\Lambda_j^z.
\tag{2}
\]

Its barred and hatted terms are both kept. Its source-first
Grassmann sign is \(-1\), because the source contains three
original gauginos. Original action slots, Majorana reversals,
repeated-vertex factorials and unreduced colour tensors are those
of the frozen original graph engine.

For each of the eight source dotted assignments, the census is

| Original data | Count |
|---|---:|
| Literal action-breaking contractions | 11,520 |
| Original vertex jobs | 96 |
| Canonical graphs | 1,440 |
| Full original propagator branches | 23,040 |
| Graphs that can contain (1) | 102 |
| Original branches that can contain (1) | 168 |
| Retained original proper cycles | 204 |
| Additional cycles with scaleless remaining bridge | 102 |

The tensor-capacity test follows the actual endpoints of every
fermion path. The required ranks are three on the genuine
constant-to-constant path, one on the row ending at output zero,
and two on the row ending at output one. Every branch capable of
these ranks is retained before evaluating its original numerator.
Other hatted tensor sectors are not identified with (1).

Output zero carries colour \(D\) and momentum \(p\), output one
colour \(C\) and momentum \(r\). The complete four-component
barred matrix is calculated. Its nonzero mixed-momentum entry is
the ordered output
\(\lambda_-^{D,v}(p)\bar\lambda^C_{\dot c,u}(r)\).
No external spinor equation or polarization is imposed.

## 2. Open proper-pole preparation

Each original path is split at every inner/outer edge, including an
outer edge whose hatted matrix is the identity. Every inner segment
is expanded in the full antisymmetric Clifford algebra. Its pole is
selected while its ends remain open, and the original outer words
are sewn afterwards.

A metric cycle contributes an internal power of \(4-2\epsilon-4\)
only if it is already closed in that open inner tensor. An outer
hatted-vector connection cannot be reclassified as an inner
metric, even if both endpoint vertices lie inside.
Two explicit controls distinguish an internally adjacent repeated
gamma pair from the same pair separated by an outer identity.

For the actual 102-graph set, the independent boundary enumeration
finds no interrupted inner path and no outer hatted vector whose
two endpoints lie inside. Both retained cycles are nevertheless
treated with the complete open rules above. The third theta cycle
leaves one massless bridge with both ends on the contracted vertex
and no external momentum shift. Its remaining integral is a
scaleless polynomial tadpole, verified graph by graph.

The original barred tensor integration keeps all eight independent
external momentum components. In the mixed-momentum sector the
two strict proper-forest sums vanish separately for every colour,
every output entry and every coefficient \(p_\mu r_\nu\).
This is a calculated forest result, not a terminal constant-spinor
zero.

## 3. The complete mixed-momentum pole

Restoring the original coupling and one factor
\(1/(16\pi^2)\) per loop, the pole term multiplying
\(p\cdot r\) is

\[
\boxed{
\begin{aligned}
&\frac{ig^3(p\cdot r)}{48(16\pi^2)^2\epsilon}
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
\tag{3}
\]

Here \(r\) is an external momentum and \(r'\) is a summed
hatted vector index. The original dotted convention is
\(\epsilon_{\dot+\dot-}=-1\).
Every off-diagonal coefficient \(p_\mu r_\nu\),
\(\mu\ne\nu\), is zero, and all four diagonal coefficients
are equal. The double pole and the logarithmic simple-pole
coefficient vanish in this sector.

The colour equality in (3) is universal. The verification retains
each three-\(F\) tree and applies only antisymmetry and dummy-index
renaming. For example,

\[
\begin{aligned}
F_{ADx}F_{Eyx}F_{BCy}
&=-F_{ADx_0}F_{BCx_1}F_{Ex_0x_1},\\
F_{Ayx}F_{EDx}F_{BCy}
&=-F_{Ax_0x_1}F_{BCx_0}F_{DEx_1}.
\end{aligned}
\tag{4}
\]

The certificate records the complete corresponding map for all
three source pairs and all dotted assignments. No special gauge
algebra or Jacobi quotient is needed. A separate full
\(\mathfrak{su}(2)\) colour-array calculation checks the same
identity independently.

Equation (3) cancels the negative source-counterterm contribution
in equation (5) of
[q2_open_partner_recovery.md](q2_open_partner_recovery.md).
The relative sign follows from the literal original vector
propagator \(+g_{MN}/q^2\); its correction is documented in
[q2_vector_propagator_correction.md](q2_vector_propagator_correction.md).
The ordinary coloured partner and the relevant antifield/lower
contacts have been calculated separately in that note and
[q2_open_antifield_contacts.md](q2_open_antifield_contacts.md).
Thus the cancellation of this open pole is now established by two
independent original calculations.

## 4. Exact finite massive Taylor coefficient and its scope

The original two-loop engine introduces the same positive auxiliary
mass \(m\) on the two outer theta paths and retains the massless
bridge. Its complete Gaussian-rational Gamma-function integrals
are expanded through the finite coefficient, including all
internal and outer hatted dimension factors.

For the same colour and spinor bracket in (3), replace its scalar
\(i/[48\epsilon]\) by

\[
\boxed{-\frac{13i}{288}
       -\frac{i}{24}\log\frac{m^2}{\mu^2}}
\tag{5}
\]

to obtain the exact finite coefficient of the mixed-momentum
**massive Taylor integral**. Both strict proper-forest finite sums
are zero in this mixed sector. No \(\zeta(2)\) or squared
mass-logarithm term remains there. The full quadratic polynomial,
including its unmixed momentum terms, is retained in the eight
original graph ledgers.

The logarithm in (5) is the auxiliary infrared mass logarithm.
The finite coefficient of the physical massless amplitude is not
fixed by this rearranged Taylor integral. In particular, (5) is
not a finite source-restoring polynomial, a physical charge
coefficient, or a normalization of \(Q_2\).
The corresponding massless open finite amplitude, any remaining
finite contacts, the other open hatted tensor sectors, and
physical current normalization remain separate calculations.

The auxiliary-mass prescription here differs from the isolated
outer-radial rearrangement in the ordinary-source review. Their
simple poles agree after the original attachment and variation
signs; their individual finite rearranged constants need not
agree. Neither finite constant is substituted for the missing
massless source/recovery amplitude.

## 5. Reproduction

[q2_open_breaking_tensor.py](q2_open_breaking_tensor.py) writes one
complete original ledger for each source dotted assignment:

- [q2_open_breaking_tensor_000.json.gz](q2_open_breaking_tensor_000.json.gz)
- [q2_open_breaking_tensor_001.json.gz](q2_open_breaking_tensor_001.json.gz)
- [q2_open_breaking_tensor_010.json.gz](q2_open_breaking_tensor_010.json.gz)
- [q2_open_breaking_tensor_011.json.gz](q2_open_breaking_tensor_011.json.gz)
- [q2_open_breaking_tensor_100.json.gz](q2_open_breaking_tensor_100.json.gz)
- [q2_open_breaking_tensor_101.json.gz](q2_open_breaking_tensor_101.json.gz)
- [q2_open_breaking_tensor_110.json.gz](q2_open_breaking_tensor_110.json.gz)
- [q2_open_breaking_tensor_111.json.gz](q2_open_breaking_tensor_111.json.gz)

The complete sum and boundary verification is
[q2_open_breaking_checks.py](q2_open_breaking_checks.py), with
9,594 exact checks in
[q2_open_breaking_checks.json.gz](q2_open_breaking_checks.json.gz).
All archives are deterministic.

```
python stage30/q2_open_breaking_tensor.py --dots 001 --check
python stage30/q2_open_breaking_checks.py --check
```

The first command recomputes the original integrals. Replacing
`001` by any of the other seven displayed assignments replays its
complete original graph ledger. The second checks all eight full
outputs, the universal colour identity, the complete mixed
momentum polynomial, every relevant proper boundary and the
independent source-counterterm pole cancellation.
