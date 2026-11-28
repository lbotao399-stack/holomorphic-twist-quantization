# Independent graph and dimensional audit of the one-loop order-g³ channel

This checks the scope of the separate exact tensor calculation for
\(\bar\lambda_{\dot a}^A\bar\lambda_{\dot b}^B\longrightarrow
\Lambda^C V_\mu^D V_\nu^E\), with all external indices free, at order
\(g^3\) and first order in the selected supersymmetry ghost.
It does not replace the tensor calculation.

## Complete graph list

The source has two fermion slots. The antifield-independent BMHV action
breaking \(\Delta_0\) has three fermion slots and order \(g\). A one-particle-irreducible
one-loop graph uses two internal slots at every vertex. Consequently
\(\Delta_0\) has exactly one external fermion. The other two external fields
are gauge fields. The remaining interaction order is \(g^2\).

The ordinary renormalizable pure-SYM vertices have field contents
\[
(\Lambda,V,\Lambda),\qquad(V,V,V),\qquad(\bar c,V,c),\qquad(V,V,V,V),
\]
with orders \(g,g,g,g^2\), respectively. There are no interacting pure-SYM
auxiliary-field vertices. The two remaining cubic vertices must each have
internal fermion slots and one external gauge field, so both are
\((\Lambda,V,\Lambda)\). A quartic gauge vertex has two internal vector slots
and cannot connect the two fermionic source vertices. The same species
mismatch excludes three-gluon and ghost vertices.

Thus there are exactly three ordered vertex sequences around the ring:
\[
(\Delta_0,\Lambda V\Lambda,\Lambda V\Lambda),\quad
(\Lambda V\Lambda,\Delta_0,\Lambda V\Lambda),\quad
(\Lambda V\Lambda,\Lambda V\Lambda,\Delta_0).
\]
The independent enumeration in `dr_g3_scope.py` starts with every ordered
renormalizable vertex sequence of the required coupling order, every pair of
internal slots, and every assignment of the labelled external fields. Each
allowed sequence has 96 attachments before the factor \(1/2\) for ring
orientation; 48 have each Grassmann sign. These sign counts do not imply tensor
cancellation, because the attached matrices and colour tensors differ.

The ghost-dependent quadratic mixing \(\bar c\Lambda\) cannot contribute.
Each such insertion adds one excess antighost. Every ordinary ghost vertex
has equal numbers of ghosts and antighosts; the source, \(\Delta_0\), and the
external fields have neither. The imbalance cannot be removed by contractions.
This excludes every number of mixing insertions in the specified channel,
including the higher powers of the supersymmetry ghost.

## Angular pole factors and the complete radial integral

Every internal line is a fermion propagator. There are four lines and four
loop-momentum numerator factors. No external Taylor term is required in this
channel. Thus every angular average has the same denominator
\[
(4+n)(6+n),\qquad n=d-4=-2\varepsilon.
\]
For the unaveraged hatted-Clifford numerator, write its constant and linear
coefficients as \(R_0\) and \(R_1\). Then
\[
\left.\frac1{(4+n)(6+n)}\right|_{n=0}=\frac1{24},\qquad
\left.\frac{\partial}{\partial n}\frac1{(4+n)(6+n)}\right|_{n=0}
=-\frac5{288}.
\]
The contribution obtained by multiplying this angular factor by the scalar
pole \(1/\varepsilon\) is
\[
\boxed{\frac5{144}R_0-\frac1{12}R_1}.
\]
This is an **angular pole-factor contribution**, not the full finite massive
integral when \(R_0\ne0\). To see the distinction exactly, the radial integral
has the additional factor
\[
\frac{(2+n/2)(3+n/2)}{6}
=1+\frac5{12}n+\frac1{24}n^2,
\qquad
\frac{(2+n/2)(3+n/2)}{6(4+n)(6+n)}=\frac1{24}.
\]
Its rank-dependent finite contribution is \(-5R_0/144\), cancelling the angular
\(+5R_0/144\). With a positive infrared mass \(m\), the complete rank-four
moment is
\[
\mu^{2\varepsilon}\int\frac{d^{4-2\varepsilon}\ell}{(2\pi)^{4-2\varepsilon}}
\frac{\ell_\mu\ell_\nu\ell_\rho\ell_\sigma}
     {(\ell^2+m^2)^4}
=
\frac{(4\pi\mu^2/m^2)^\varepsilon\Gamma(\varepsilon)}{16\pi^2\,24}
\left(\delta_{\mu\nu}\delta_{\rho\sigma}
+\delta_{\mu\rho}\delta_{\nu\sigma}
+\delta_{\mu\sigma}\delta_{\nu\rho}\right).
\]
The ordinary common finite part from the displayed gamma and scale factors
also multiplies \(R_0\). It is absent from an evanescent residue only after
\(R_0=0\) has been established.

**Required check:** the assembled constant numerator must vanish separately at
fixed tensor rank and fixed source/vertex-sequence sector. In this channel all
sectors have rank four, and the amplitude packet checks every such pole. Once
\(R_0=0\), the complete physical evanescent contribution is exactly
\(-R_1/(12\cdot16\pi^2)\). No cancellation between unequal radial ranks is
invoked. The \(R_0=1,R_1=0\) control now checks that the angular contribution
\(5/144\) is cancelled by the radial contribution \(-5/144\); it does not label
the angular number as a missing physical finite amplitude.

The audit also checks the four-dimensional Fierz cancellation before any
loop integral. With the original manuscript matrices, the breaking tensor is
\( -\frac i2\sum_\mu(C\gamma^\mu)_{ik}
(\xi^T C\gamma_\mu)_j\). Antisymmetry of the colour structure constant and
the Grassmann interchange imply that its surviving coefficient is the complete
symmetrization over the three spinor slots. All 64 coefficients of that
symmetrization vanish exactly. A missing tensor term is a nonzero negative
control. Since every contribution with at least one closed hatted-index cycle
has a positive power of \(n\), the constant coefficient of the assembled loop
numerator must vanish. The tensor runner still verifies this for every output
coefficient; the Fierz identity is an independent analytic reason.

## Source prescription and physical interpretation

The operator's direct evanescent closure insertion vanishes in the Stage 25
continuation: the selected supersymmetry has no physical transformation of
\(\bar\lambda_{\dot a}\), and its BRST term is continued unchanged. Therefore
the new amplitude is the complete \(\Delta_0\)-double-insertion contribution
in the specified field channel.

The scalar restoring action counterterms of Stage 25 are antifield independent,
so their BV bracket with this antifield-independent source is zero. A new
physical, ghost-free, supersymmetry-linear transformation of
\(\bar\lambda_{\dot a}\) would require a dimension-two bosonic Lorentz vector
in pure SYM to contract with the opposite-chirality supersymmetry parameter;
there is no gauge-covariant such local field. This statement does not exclude
unphysical ghost/antifield sectors, which are outside the displayed channel.

Finite composite-source counterterms remain a prescription choice. The tensor
packet must state its values of the finite source terms and distinguish the
computed Ward residue from a regulator-independent physical-supercharge
coefficient. No result for other operator pairs, higher loops, or general
antifield sources follows from this one channel.

Run the independent scope audit with

```bash
python stage26/dr_g3_scope.py
```

It writes 109 exact checks. All 109 pass.
