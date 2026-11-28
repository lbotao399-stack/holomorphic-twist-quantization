# Original BRST-antifield triangles and a particular field-source restoration

This is the one-loop, pure-gauge, zero-derivative **antifield-free**
`c barphi psi_+` source channel. The original BMHV action, Majorana
propagator, open spinor indices, and the transpose on the dual
representation are retained. The auxiliary-antifield part of the
completed source is a separate calculation; it is not assigned zero.

The conventions, including the original order of odd fields, are those
of [q1_gauge_matter_source.md](q1_gauge_matter_source.md) and
[q1_gauge_matter_brst.md](q1_gauge_matter_brst.md). In the formulas below
`G_A` denotes the already-used full Majorana generator
`rho_A^V + gamma5 rho_A^A`, where
`rho_A^V=(rho_A-rho_A^T)/2` and `rho_A^A=(rho_A+rho_A^T)/2`.
The original hatted gauge vertex contains `rho_A^V` only.

## Original graph census and open kernels

The `Psi-antifield c Psi` vertex, the original ghost/vector vertex, and
the original matter/vector vertex give two Majorana matchings. The
`barphi-antifield c barphi` vertex with ghost/vector and scalar/vector
gives one matching. Each antifield vertex was checked against all 64
ordered pairs of original cubic interactions and both original quartic
vertices. Only these cycles survive. Antifields are external; none is
assigned a propagator.

With external ghost momentum `p` and external matter momentum `q`, the
full original open kernels are

\[
g^3 F_{CBA}
\frac{G_C\slashed{k+p+q}\,\gamma^N G_{B,N}k_N}
{k^2(k+p)^2(k+p+q)^2},
\]

\[
-g^3 F_{CBA}\rho_B\rho_C
\frac{k\cdot(k+p+2q)}{k^2(k+p)^2(k+p+q)^2}.
\]

Here `G_{B,N}=G_B` for a barred gauge index and `rho_B^V` for a hatted
one. The Lie-algebra convention is
`[rho_B,rho_A]=F_{CBA}rho_C`. Every denominator and numerator momentum
is continued; the zero-order ultraviolet Taylor numerator extracts the
local term from these kernels. No equality between their separate full
nonlocal vertex functions is asserted.

Writing the number of hatted directions as `n` only in the executable
Clifford replay, the literal open ultraviolet numerators are

\[
-(4+n)G_CG_B+nG_C\gamma_5\rho_B^{\rm A},
\qquad -(4+n)\rho_B\rho_C.
\]

The first formula includes both original Majorana attachments, each
with its original factor `1/2`; the scalar formula has one contraction.
The scalar and fermion covariant local contributions cancel in the
source bracket after antisymmetrizing the contracted `B,C` indices.
The axial hatted term is distinct. Its radial coefficient is

\[
\lim_{\epsilon\to0}
\frac{(-2\epsilon)\Gamma(\epsilon)}4=-\frac12.
\]

Consequently the actual ordinary axial finite generator remainder is

\[
-\frac{g^3}{32\pi^2}F_{CBA}G_C\gamma_5\rho_B^{\rm A}.
\]

The scalar generator has no corresponding axial hatted remainder.

## Particular finite generator and field-source terms

Cancel the calculated axial generator remainder by the finite bulk
term, in the displayed original field order,

\[
\boxed{
\frac{g^3}{32\pi^2}
c^A F_{CBA}
(G_C\gamma_5\rho_B^{\rm A}\Psi)^I\Psi_I^\ddagger .}
\]

The ordinary field-source triangle has the exact zero-order numerator

\[
-\bar k^2\rho_B^2-\hat k^2\rho_B\rho_B^{\rm V}
=-k^2\rho_B^2+\hat k^2\rho_B\rho_B^{\rm A}.
\]

Its axial finite local term is therefore cancelled by

\[
\boxed{
\frac{g^2}{32\pi^2}
\bar\phi_i\sum_B(\rho_B\rho_B^{\rm A})^i{}_j\psi_+^j .}
\]

This prescription cancels the calculated axial hatted finite terms and
adds no independent homogeneous finite source polynomial. It vanishes
when the representation matrices are antisymmetric. A specialization
of this universal coefficient can become gauge invariant in a specific
representation; the gauge Ward identity alone does not fix arbitrary
additional invariant finite source terms.

Combining the three original breaking families previously calculated
in `q1_gauge_matter_brst.py`, the new bulk generator term, and the new
field-source term gives, in units of
`g^3 c^A barphi_i psi_+^j/(32 pi^2)`,

\[
\boxed{
\sum_B\rho_B[\rho_B^{\rm A},\rho_A]
+\sum_B[\rho_B,\rho_A]\rho_B^{\rm A}
+[\rho_A,\sum_B\rho_B\rho_B^{\rm A}]=0 .}
\]

This matrix identity is exact for noncommuting generators. It supplies
a particular restored solution of the stated antifield-free source
channel, rather than a condition with an unspecified generator term.

## Noncommuting control and compatibility

For `rho_a=-i sigma_a/2`,

\[
\sum_B\rho_B\rho_B^{\rm A}=-\frac12\mathbf1,
\qquad
\sum_B[\rho_B,\rho_a]\rho_B^{\rm A}
=\begin{cases}
\rho_a/2,&a=1,3,\\
\rho_a,&a=2.
\end{cases}
\]

The isolated finite generator term is anisotropic. It is not required
to satisfy the classical representation equation by itself. The
**ordinary finite axial remainder plus this counterterm vanishes on
every open spinor and flavour entry**. The remaining common covariant
local generator satisfies

\[
\sum_{B,C}\epsilon_{CBA}\rho_C\rho_B=\rho_A
\]

for all three directions. The executable also checks a complex change
of basis of the real three-dimensional adjoint representation, where
the source matrix need not commute with every generator.

## Completed-source boundary

The positive field-source finite term has the same `Q_0` auxiliary
variation as the raw ordinary `barphi F` Ward term. Those two terms give

\[
\frac{i\sqrt2 g^2}{16\pi^2}
\bar\phi_i\sum_B(\rho_B\rho_B^{\rm A})^i{}_jF^j
\]

before the direct finite bulk bracket and any required auxiliary-
antifield source term. In particular, this packet does **not** declare
that coefficient to be the restored charge.

The original source-generated `barphi barF-antifield` triangle has a
finite axial local remainder twice the relative field-source remainder.
The `c rigid-ghost barphi barF-antifield` Ward channel can also receive
the original bulk triangle with external `Psi-antifield` and
`barF-antifield`, formed from `Psi-antifield c Psi`,
`barF-antifield V Psi`, and the ghost/vector interaction. Both pieces
must be evaluated in the completed-source condition. Neither is an
independent homogeneous freedom and neither is set to zero here.

## Replay

`python stage30/q1_gauge_matter_generator.py --check`

The certificate checks 128 ordered cubic pools, four quartic pools,
the three literal surviving matchings, the full open Clifford matrices
with one and three hatted directions, the finite radial residue, and
the exact noncommuting source identity. It compares a fresh calculation
byte-for-byte with `q1_gauge_matter_generator.json`.
