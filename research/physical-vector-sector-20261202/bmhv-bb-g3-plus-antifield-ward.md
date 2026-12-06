# Ordinary cubic Ward check with the plus gaugino antifield

Use the same pure Majorana BMHV action, physical external projection,
signed weight $e^S$, shifted Feynman gauge, and $d=4-2\epsilon$ as in
the [minus row](bmhv-bb-g3-minus-antifield-ward.md). The insertion is
$bb=\kappa(f_{++}+2it\lambda^{\ddagger-},
f_{++}+2it\lambda^{\ddagger-})/16$.
This time the exterior antifield is $\lambda^{\ddagger+}$, not the
minus slot in the source. Continue to retain the off-shell auxiliary
field. The shell replays keep the source transfer $-p-q-r$ independent.
Exterior colors are $(1,2,3)$ in the real $SU(2)$ basis and the three
momenta label gluino, plus antifield, and vector respectively.

## Ordinary partners

The ordinary three-field source partner has an additional term not
present for the exterior minus antifield. In
$\Gamma_{bb}(\lambda,D^\ddagger,V)$ the auxiliary antifield is replaced
by $\lambda^{\ddagger+}$ via $s_0D^\ddagger$. The rigid coefficient
is $-1$ in the ordered source sewing, since the derivative of the
action and the passage past the first odd gluino cancel their signs
and the plus component of the rigid spinor is $-1$. It is not a
linear auxiliary vertex on a loop. The latter is terminal;
the primitive loop instead contains the cubic rigid
$D^\ddagger V\lambda$ vertex. For this partner and for the bulk sewing
the linear auxiliary half-identity from the bilinear calculation
is not assumed.

The source sum also retains the vector and its antifield variations,
the antighost partner, the variation of the exterior gluino, and
both spin rows of the varied gaugino antifield, including the original
minus slot when it is the *varied* field. The lower two-slot sewings
use the quadratic rigid curvature and the Majorana Euler connection.
The tree insertion contains no plus antifield; the only cubic bulk
sewing has the vector as tree spectator. Within that sewing both the
ordinary Euler and the rigid vector-antifield channels are live.
Each spin row retains its gauge and rigid antifield realizations.
Leaving out either this ordinary bulk bracket or the primitive
auxiliary source family does not give the local result.

Two shifted antighost–gluino mixings on these cycles can leave two
doubled inverse denominators or a tripled line. The scalar reduction
therefore includes those powers; it does not replace them with a
single doubled propagator. For clarity, if $D_i=(\ell+r_i)^2$ are the
full-dimensional denominators, use the total derivative of
$(\ell+r_j)\prod_i D_i^{-a_i}$. If $I(a)$ denotes the scalar integral
with powers $a_i$, this gives the linear system
$$
 \sum_i (r_i-r_j)^2 a_i I(a+e_i)
 =
 \left(\sum_i a_i+a_j-d\right)I(a)
 +\sum_{i\ne j} a_i I(a+e_i-e_j).
$$
The unit vector $e_i$ raises the $i$th power. Power zero on the right
pinches the corresponding line, and scaleless one-route terms are
zero in dimensional regularization. The repeated-pole reduction
agrees with the existing one-doubled-line master formula exactly
and gives the same higher-power coefficients in either raising
order. The $2\epsilon$ part is retained before multiplying the
Laurent pole; no dimension is changed on the external states.

## Independent marked calculation

The three-field marked tensor is identically zero in all four
physical gluino slots and all four physical vector components.
The replay compares shifted-simplex and Taylor integrations before
the color and spin sums, for 512 ordinary gauge-antifield cut
attachments, 400 rigid-curvature cut attachments, and 32 candidate
attachments of the direct plus bulk defect on the same cycle as
the source. Their physical finite residue is zero. The integrated
degree-two plus bulk restoration is not assumed zero: it is a
separate bulk channel, and its quadratic plus restoring functional
has zero direct bracket with this source by polarization. No bulk
ordinary finite bracket is discarded on that account.

## Two ordinary finite integrations

Choose the same two independent three-leg probes as for the minus row:

| Probe | Momenta $(p,q,r)$ | Vector polarization | Dotted gluino | Box / triangle / logarithm coefficients canceled separately |
|---|---|---|---|---|
| First | $((1,0,2,0),(0,1,0,1),(1,-1,1,0))$ | $(0,1,1,-1)$ | first | 3 / 5 / 5 |
| Second | $((1,0,2,0),(0,1,0,1),(2,-1,1,2))$ | $(1,1,1,1)$ | second | 3 / 6 / 7 |

The UV pole, rational finite remainder, and explicit finite hat
part are all zero at both probes. The antighost partner is nonzero
at the second probe, where the vector momentum contracted with its
polarization is 4. At the first probe, omitting the auxiliary
family leaves, for example, the coefficient
$-(153199+68388i)/343$ of the box whose squared-distance canonical
key is $(2,3,14,3,14,5)$ in the signed normalization.
Omitting just the vector-spectator bulk bracket leaves
$$
 2(1-i)\log 5 + \frac{8}{5}(1+i)\log 2
           + \frac{-18+2i}{5}\log 7 .
$$
Both are nonlocal and cannot be corrected by changing a local
counterterm. The independent marked result agrees with the ordinary
sum. The ordinary result is a fixed-probe check, not a proof at
general $g^3$ kinematics or for all of $s_1$.

## Replay

    python bmhv-raised-three-route-masters.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g3-marked-plus-antifield-tensor.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g3-ordinary-plus-antifield.py --section upper
    OPENBLAS_NUM_THREADS=1 python check-bb-g3-ordinary-plus-antifield.py --section lower
    OPENBLAS_NUM_THREADS=1 python check-bb-g3-ordinary-plus-antifield.py --section bulk
    python combine-bb-g3-ordinary-plus-antifield.py

For the second probe, pass `--sample 1 --spin 3` on the last
four commands. The marked tensor is not specialized to either probe.

[First comparison](out/bb-g3-plus-antifield-comparison-2.json) ·
[Second comparison](out/bb-g3-plus-antifield-comparison-3-sample1.json) ·
[Marked tensor](out/bb-g3-marked-plus-antifield-tensor.json) ·
[First upper](out/bb-g3-ordinary-plus-antifield-upper-2.json) ·
[First lower](out/bb-g3-ordinary-plus-antifield-lower-2.json) ·
[First bulk](out/bb-g3-ordinary-plus-antifield-bulk-2.json) ·
[Second upper](out/bb-g3-ordinary-plus-antifield-upper-3-sample1.json) ·
[Second lower](out/bb-g3-ordinary-plus-antifield-lower-3-sample1.json) ·
[Second bulk](out/bb-g3-ordinary-plus-antifield-bulk-3-sample1.json)
