# Ordinary open antifield and lower contacts at the mixed momentum coefficient

This calculation keeps the original source
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e}\), all colour and dotted indices, and both
final hatted spinor indices. It concerns coupling degree three and
the coefficient of \(p\cdot r\), where \(p,r\) are independent
barred momenta. The original pure gauge-multiplet action and source
prescription are those used in the preceding two notes.

The source-antifield and lower counterterm contacts do **not** cancel
the nonzero open source-pole variation in equation (5) of
[q2_open_partner_recovery.md](q2_open_partner_recovery.md).
The direct calculation of the corresponding open action-breaking
pole and massive Taylor finite coefficient is subsequently supplied
in [q2_open_breaking_tensor.md](q2_open_breaking_tensor.md).

## 1. The antifield outputs that can reach two fermions

The original free antibracket of a gaugino antifield produces the
gaugino kinetic polynomial. Thus a two-output ordinary source term
\(\Lambda^{\ddagger}(p)\Lambda(r)\) can contribute.
The original nonlinear vector-antifield bracket contains the
two-gaugino interaction; thus the one-output ordinary source term
\(V^{\ddagger}(p+r)\), at coupling degree two, must also be kept.
Neither bracket is replaced by an equation of motion.

The pure gauge auxiliary has its original quadratic action, so its
antifield bracket does not produce two gauginos. A free action
antifield vertex with only one propagating leg cannot occur in a
one-particle-irreducible source graph. The nonminimal free
antifield vertices are excluded for this same graph reason.

The complete ordinary censuses are:

| Original source output and action antifield | Graphs | Proper cycles |
|---|---:|---:|
| \(\Lambda^{\ddagger},\Lambda\), gauge antifield plus rigid mixing, \(g^3\) | 336 | 1,008 |
| \(\Lambda^{\ddagger},\Lambda\), supersymmetry antifield, \(g^3\) | 96 | 288 |
| \(V^{\ddagger}\), gauge antifield plus rigid mixing, \(g^2\) | 6 | 18 |

### Gauge gaugino antifield

The original gauge-antifield matrix is the identity on the open
gaugino path. After the complete rigid-mixing cancellation, at most
five Clifford matrices remain in the graph. There are three source
constant endpoints, one rigid constant endpoint and two open
spinor endpoints. At least one true constant-to-constant path has
odd hatted rank. Its rank-one term vanishes by transpose; its first
possible term has rank three.

The remaining matrices cannot furnish three other blade indices.
Every isotropic metric contraction of the integrated full tensor is
therefore zero. All chirality-compatible open ranks are retained.
For each of the 1,008 proper cycles, the two mixing edges lie on the
same side and the original matrix counts on every path are
preserved. The same zero holds after every proper-pole subtraction.

### Supersymmetry gaugino antifield

The full original open \(\Sigma^{MN}\Xi\) tensor is retained.
Its hatted rank-two row is not set to zero.

Of the 96 original graphs, 48 have the external gaugino at the
original source. Every internal momentum is independent of that
gaugino's momentum \(r\). Their local antifield pole, and its free
kinetic antibracket, depend on \(p\) alone. Their \(p\cdot r\)
coefficient is zero before and after proper-pole subtraction.

The other 48 graphs contain the complete ordinary
\(\bar\lambda\bar\lambda\to V_M\) one-loop bubble. That
entire meromorphic open-vector amplitude is zero, including
arbitrary hatted momentum, as calculated in
[q2_derivative_pair_gate.py](q2_derivative_pair_gate.py).
Its proper cycle has ultraviolet degree two. The other cycles in
these 48 graphs contain two fermion and two vector propagators,
have ultraviolet degree \(4-2-4=-2\), and have no pole.
Thus these graphs remain zero in the prepared amplitude.

### Vector antifield

The six original \(g^2\) two-loop graphs have two genuine
constant-to-constant fermion paths, each of odd hatted rank, but
only three remaining Clifford matrices in total. They cannot
provide two rank-three constant bilinears; a rank-one constant
bilinear vanishes in every term. The full vector-antifield tensor
is zero even when its vector index is hatted and open. Its
nonlinear antibracket consequently supplies no two-gaugino term.

## 2. Lower source and bulk contacts

At one loop and coupling degree one, the ordinary source has six
\(V,\Lambda\) graphs. Each is the complete zero pair bubble
with an untouched third source factor. It also has six
gauge-antifield/mixing \(\Lambda^{\ddagger},\Lambda\) graphs;
their true constant path has at most rank one and vanishes. There
is no supersymmetry-antifield graph at this degree.
Their complete amplitudes and ordinary poles therefore vanish.
The one-loop bulk/source mixed antibracket at total degree three
has no nonzero lower source coefficient in these outputs.

The ordinary \(\Lambda^{\ddagger},\Lambda\) counterterm
remainders are separately enumerated:

| Counterterm | Graphs |
|---|---:|
| Gaugino kinetic tensor | 24 |
| Ghost kinetic tensor | 6 |
| Split rigid mixing | 6 |
| Gauge-antifield vertex | 6 |
| Vector or auxiliary quadratic tensor | 0 |

Their full open tensors vanish by the same original constant-path
and metric proof. This holds for arbitrary scalar Laurent and
finite coefficients in the displayed original tensor class.

The action-breaking counterterm has two relevant original field
structures. All twelve one-loop remaining graphs with its
quadratic \(V,\Lambda\) structure and one original
gaugino-vector vertex have exactly one untouched external source
gaugino. The same is true of all eighteen remaining graphs with
its three-gaugino structure. Neither family depends on that
source output momentum, so both have zero \(p\cdot r\)
coefficient with their open hatted spinor matrices retained.
This statement includes finite restoring coefficients; it does not
set their other momentum coefficients to zero.

## 3. The remaining original integral

Combining these explicit contacts with the corrected coloured
partner leaves the nonzero local source-counterterm contribution
already displayed in equation (5) of the preceding note. No
independent finite source or partner term is assigned here.

The unresolved term is the \(p\cdot r\) coefficient in

\[
\left[
\Delta^{(0)}\otimes
\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e}
\right]\cdot\Gamma^{(2)},
\tag{1}
\]

with the two final hatted spinor indices open, particularly the
tensor

\[
\sum_{m,n,r'}
(s_0^T\widehat C\Gamma^{[mnr']}s_0)
(s_0^T\widehat C\Gamma_{[nr']})_u
(s_0^T\widehat C\Gamma_m)_v.
\tag{2}
\]

Its full open proper-pole preparation and pole coefficient are
subsequently calculated in the direct original graph packet linked
above. The ordinary source Ward prediction agrees with that
independent calculation; the identity itself is not counted as an
evaluation of (1). The direct packet also retains the finite massive
Taylor coefficient, while leaving the physical massless finite
amplitude unresolved. Stage 29's final fixed-state contraction
annihilates (2) and does not determine either open calculation.

## 4. Reproduction

[q2_open_antifield_contacts.py](q2_open_antifield_contacts.py)
passes 6,418 exact checks. The deterministic certificate and
complete original graph ledger are
[q2_open_antifield_contacts.json.gz](q2_open_antifield_contacts.json.gz)
and
[q2_open_antifield_contacts_graphs.json.gz](q2_open_antifield_contacts_graphs.json.gz).

```
python stage30/q2_open_antifield_contacts.py --check
```
