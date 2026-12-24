# Direct BMHV restoration of the plus-gaugino-antifield bulk bridge

This is an integrated bulk calculation in the physical exterior
Lorenz–Feynman convention, on the fixed chiral rigid-ghost ray
\(\xi=t(-1,0,0,0)^T\). The antifield in the result is
\(\lambda^{\ddagger+}\), not the \(\lambda^{\ddagger-}\) in the
two-\(b\) insertion. The transfer of the two-\(b\) insertion
is not set to zero when the bulk result is sewn onto it.

## Insertion and graph families

Use the Stage 25 convention \(e^{S/\hbar}\),
\(\{\gamma^M,\gamma^N\}=-2\delta^{MN}\), with \(C_4\) the
four-dimensional charge conjugation matrix and
\(C_{\rm adj}\) fixed by
\(\operatorname{tr}_{\rm adj}(T_A T_B)=-C_{\rm adj}\kappa_{AB}\).
As in the [minus-row selection](bmhv-bb-xi2-minus-antifield-selection.md),
write the rigid degree two explicitly and amputate the exterior antifield.
The bars and hats on Lorentz tensors distinguish the physical four
directions from the evanescent directions.

The projected direct plus defect vertex is
\[
-t^2\lambda^{\ddagger+,A}(\gamma_5\xi_0)_+
       \xi_0^T C_d\gamma_5\widehat{\slashed\nabla}\lambda_A,
\qquad \xi_0=(-1,0,0,0)^T .
\]
In the Stage 25 convention, \(s_D|_{\xi}=-\bar\xi\gamma_5\slashed\nabla\lambda\):
its \(D\)-linear contribution to \(s(D^2/2)\) cancels
the one from the \(+\bar\lambda\slashed\nabla\lambda/2\) kinetic term.
The variation of the curvature supplies
\(2\Sigma^{MN}=\gamma^M\gamma^N+\delta^{MN}\) in this
Clifford convention. With both indices barred its projected
spin row cancels the auxiliary contribution exactly (each of the
four derivative coefficients is checked). One hat index in the
commutator flips physical chirality. Two hat indices leave an
antisymmetric Clifford word evaluated on the same exterior hat
spinor at both ends; that matrix element vanishes by charge
conjugation. The translation bilinear vanishes on this ray.
The linear hat derivative vertex has only one dynamical leg,
so cannot enter a primitive cycle. In its integrated reducible
attachment at this order the hat derivative takes the momentum
opposite to that of the physical exterior antifield and vanishes.

| Amputated bulk exterior | Graph family | Nonzero ordered records | Coefficient relative to covariant gaugino kinetic row |
|---|---|---:|---:|
| \(\lambda^{\ddagger+},\lambda\) | Nonlinear hat defect and ordinary hatted gaugino–vector vertex | 1 | \(1\) |
| \(\lambda^{\ddagger+},\lambda\) | Cubic three-gaugino defect, shifted antighost–gaugino mixing, and \(\lambda^\ddagger[c,\lambda]\) | 8 | \(0\) after summation |
| \(\lambda^{\ddagger+},\lambda,V\) | Nonlinear hat defect, ordinary hatted and barred gaugino–vector vertices | 2 | \(1/2\) |
| \(\lambda^{\ddagger+},\lambda,V\) | Nonlinear hat defect, gaugino–vector vertex, and Yang–Mills cubic vector vertex, both possible internal hat routings | 4 | \(3/4\) |
| \(\lambda^{\ddagger+},\lambda,V\) | Cubic three-gaugino defect, shifted antighost–gaugino mixing, \(\lambda^\ddagger[c,\lambda]\), and an ordinary gaugino–vector vertex | 16 | \(-1/4\) |
| \(\lambda^{\ddagger+},\lambda,V\) | Same mixed insertion with an ordinary ghost–vector vertex | 8 | \(0\) after summation |

The common integrated factor is \(t^2g^2 C_{\rm adj}/(4\pi)^2\)
and the reference row is
\(\lambda^{\ddagger+,A}\xi_0^T C_4
 \bar\gamma^\mu(\nabla_\mu\lambda)_A\);
the connection in this row carries another \(g\).
The color contractions for ordered exterior antifield, gaugino,
vector colors \(A,B,C\) are \(F_{Aij}F_{Bij}=-C_{\rm adj}\kappa_{AB}\) and
\(F_{Aij}F_{Bik}F_{Cjk}=-C_{\rm adj}F_{ABC}/2\), by the two-
and three-adjoint trace identities. The connection has \(F_{ACB}\),
not \(F_{ABC}\). Taylor and shifted-simplex residues agree on every
record before color reduction; all surviving finite terms come
from the coefficient of \(d-4\) times the UV pole.
The rigid-linear antifield vertex proportional to \(D\) cannot
take part because \(D\) is decoupled from the fields on the cycle.
The rigid-linear curvature antifield vertex is either a
one-leg attachment to the already restored rigid-linear bulk
core or requires two dynamical vector legs at its vertex.
The latter cannot lie in a primitive loop with the indicated
exterior content: the cubic three-gaugino defect has no vector
slot, so two further gaugino–vector vertices would be needed,
leaving at least three exterior gauginos.

## Restoration and the source bridge

The direct connection coefficient \(5/4\) is *not* the
renormalized coefficient. The shifted ghost–gaugino mixing
changes it to \(1\), equal to the independently integrated
kinetic coefficient. The kinetic and connection terms together
are minus the rigid-degree-two \(s_0\) variation of
\[
  \frac{t^2g^2 C_{\rm adj}}{2(4\pi)^2}
  \int \lambda^{\ddagger+,A}\lambda^{\ddagger+}_A .
\]
Indeed \(s_0\lambda^{\ddagger+}|_{t^0}\) has kinetic
row \((C_4\bar\gamma^\mu\nabla_\mu\lambda)_+\);
\(\xi_0^T C_4\) is minus its row selection before the
gamma matrix. The ordinary gauge variations cancel in the
invariant half-square. The tree bracket therefore cancels
the two bulk tensors separately.

There is also a useful test before adding the restoring term:
if the cubic bridge is sewn to the ordinary vector line of
the source, the companion kinetic bridge goes through one
gaugino propagator and an ordinary interaction with the
opposite sign. The replay verifies the inverse identity on
both sides of the full four-component off-shell propagator
before selecting the plus row. Thus the difference of cubic
and kinetic coefficients vanishes upstream of attaching the
source, at independent source transfer. Dropping the mixing
graphs leaves a nonzero \(1/4\) of the covariant tensor in this
test. This does not evaluate the finite primitive two-\(b\)
source partner, the auxiliary-antifield bulk core or the full
one-loop differential.

## Independent local-output constraint

In the homogeneous chiral spurion grading, a local output
with an exterior \(\lambda^{\ddagger+}\) is forbidden, even
for open input color and symmetrized holomorphic covariant
derivatives along the plus direction. Let the number of these
derivatives be \(r\). The input dimension and highest left
weight are \(4+r\) and \(2+r/2\). With \(t^n\) factored out,
the output must have dimension \(4+r+n/2\), weight
\(2+r/2-n/2\), and ordinary ghost number \(1-n\).
Its total half-dimension minus weight is \(3n/4\).
Every physical field or derivative has nonnegative
half-dimension minus weight. The plus antifield costs \(7/4\)
and carries ghost number \(-1\). Thus the budget is exceeded
already for \(n\leq 2\). For \(n\geq 3\), the remaining
negative ghost units each cost at least \(3/4\): the opposite
gaugino antifield attains \(3/4\), while vector and auxiliary
antifields and the antighost cost at least \(1\), and the
gauge-ghost antifield costs \(2\) for two units. The lower
bound \(7/4+3(n-2)/4\) exceeds the available \(3n/4\).
This statement concerns the final local polynomial with
physical exterior fields and translation ghost set to zero.
It does not license discarding the individual bulk bridge
graphs, nor does it imply that the minus-antifield source row
vanishes.

[Replay](replay-bmhv-xi2-plus-antifield.py) and
[graph receipt](bmhv-xi2-plus-antifield-receipt.json).
