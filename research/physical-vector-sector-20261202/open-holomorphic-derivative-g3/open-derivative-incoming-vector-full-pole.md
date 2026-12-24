# Full incoming three-vector source pole and two Ward checks

This calculation completes the \(g^3/[(4\pi)^2\epsilon]\) ordinary
incoming three-vector source residue for the first relative
holomorphic derivative in the physical-projected Majorana BMHV
prescription. The source convention is
\[
 -\tfrac14\big((\nabla_{+\dot1}\widehat f)_A\widehat f_B
                         -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\big).
\]
This is at rigid degree zero, before taking the BV variation.
All three vector momenta and physical polarizations are independent;
the source insertion carries the remaining transfer. The
plain derivative is kept separate from the [connection
part](open-derivative-incoming-vector-connection.md).
The pole extraction drops terms with an explicit \(d-4\) factor;
they must be treated separately for the finite matching.

Cartesian propagator Taylor expansion and shifted-simplex integration
agree exactly on the 33 nonzero ordered plain-derivative records
and 204 graph/color polynomials. They share the Wick census, not
the loop-momentum integration. The plain term reduces to 48 trace
words. The two integrations, source antisymmetry, all six exterior
permutations, polynomial degree and five distinct-Cartan root-charge
profiles pass. The three-cubic box is assembled from disjoint Wick
shards with no integration of exceptional kinematics.

## Neutral projection at arbitrary exterior kinematics

Choose \(C_{123}=1\) in \(SU(2)\), input colors \((1,2)\), and all
three exterior colors \(3\). Write \(p_i,V^{(i)}\), \(i=0,1,2\), for
the momenta and polarizations. Define
\[
 F_i=(p_i)_{+\dot2}V^{(i)}_{+\dot1}-(p_i)_{+\dot1}V^{(i)}_{+\dot2}.
\]
The plain and connection parts are respectively \(-1/2\) and \(7/4\)
times \(\sum_iV^{(i)}_{+\dot1}F_{i+1}F_{i+2}\), with cyclic indices.
The following plain-derivative coefficients have a common
polarization product \(\prod_i V^{(i)}_{+\dot1}\):

| Ordinary vertices | \((p_0)_{+\dot2}(p_1)_{+\dot2}\) | \(((p_0)_{+\dot2})^2\) |
| --- | ---: | ---: |
| Two cubics | \(5/4\) | \(3/2\) |
| Cubic then quartic | \(1/3\) | \(1/8\) |
| Quartic then cubic | \(1/3\) | \(1/8\) |
| Three cubics | \(-29/12\) | \(-7/4\) |
| Sum | \(-1/2\) | \(0\) |

The field term after the rigid variation and the independently
integrated antifield term add to the two independently integrated
outgoing residues. Writing \(q=p_0\) and
\(E=q_{+\dot2}\bar\lambda_{\dot1}-q_{+\dot1}\bar\lambda_{\dot2}\),
the equality is
\[
 -\tfrac52\bar\lambda_{\dot1}F_1F_2
 +\big(-\tfrac52+\tfrac74\big)
    E\big(V^{(1)}_{+\dot1} F_2+V^{(2)}_{+\dot1} F_1\big)
 =
 -\tfrac52\bar\lambda_{\dot1}F_1F_2
 -\tfrac34 E\big(V^{(1)}_{+\dot1} F_2+V^{(2)}_{+\dot1} F_1\big).
\]
This checks a full neutral exterior polynomial, not just the earlier
single longitudinal coefficient. The tree bracket of the bulk
counterterm separately vanishes on the neutral Cartesian probe for the
reason in the [earlier check](open-derivative-neutral-longitudinal-pole-match.md).

## Noncommuting double-longitudinal source residues

Keep inputs \((1,2)\), but set exterior colors to \((1,1,3)\) in
gluino/vector/vector order. Replace both vector polarizations by their
respective momenta. Put
\[
 \Delta=(p_1)_{+\dot1}(p_2)_{+\dot2}-(p_1)_{+\dot2}(p_2)_{+\dot1},
 \qquad U=(p_1)_{+\dot1}+(p_2)_{+\dot1}.
\]
Stripping \(t g^3/[(4\pi)^2\epsilon]\), the independently computed
source-sector entries are:

| Entry | Coefficient of \(E\Delta\) |
| --- | --- |
| Incoming three-vector, rigid variation | \((89q_{+\dot1}-88U)/24\) |
| Incoming three-exterior antifield, linear Euler variation | \((-105q_{+\dot1}+94U)/24\) |
| Incoming sum | \(-2q_{+\dot1}/3+U/4\) |
| Outgoing rigid | \(-q_{+\dot1}/2\) |
| Outgoing shifted gauge partner | \((3U-2q_{+\dot1})/12\) |
| Outgoing sum | \(-2q_{+\dot1}/3+U/4\) |

The [lower antifield pole](open-derivative-incoming-antifield-quadratic.md)
cannot contribute on this projection through its nonlinear Euler
variation: its retained vector carries a linear curvature and either
possible retained vector is longitudinal. This is a check of the
source residues. It is not a generic noncommuting Slavnov–Taylor
identity or a finite \(s_1\) coefficient.

## Data and replay

The plain tensor is stored as [sequence tables](out/open-relative-vvv/plain-poles).
Concatenating their dictionaries in order
`3g`, `4g`, `3g_3g`, `3g_4g`, `4g_3g`, `3g_3g_3g`,
with JSON indentation zero and a final line feed, gives SHA-256
`7234e81ebf9fda9876f5d23f0f2e2cdee6384646175385ffd66bdd703488d2c1`.
Use the pinned engine and the
[three-vector driver](replay-open-derivative-incoming-vector.py)
for each of `taylor` and `simplex`. Run the zero- and one-vertex
sequences without flags for exterior reduction; for two or three
ordinary vertices use `--bose-representative`. The box may be
divided into 16 disjoint `--wick-shard INDEX 16` runs and merged
with [the shard merger](merge-open-derivative-wick-shards.py)
before [assembly](assemble-open-derivative-incoming-vector.py).
The [checker](check-open-derivative-incoming-vector.py) takes the
common output directory containing both methods' assembled plain and
connection tables, and performs the two independent Ward comparisons.
