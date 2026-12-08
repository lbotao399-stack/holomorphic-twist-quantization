# Projected one-loop s₁ at the noncommuting relative-derivative probe

Use the [same open source and finite bare calculation](open-derivative-g3-bare-ordinary-marked.md).
Fix the [pinned physical four-dimensional subtraction](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec3_dr_oneloop.tex):
uniform MS-bar, all pole residues lifted as strictly barred local
tensors, the particular bulk supersymmetry-restoring counterterm,
and no optional finite action, input or outgoing source change.

## Separate pole subtractions

Evaluate the tree bracket of the incoming counterterm with the
classical action using the independently computed incoming source
poles, including the nonlinear tree sewings. Use the independent
outgoing pole table for the subtraction of the renormalized
classical variation. Do not infer an outgoing pole from incoming
and action data.

For the action contribution, start from the [pinned local
action counterterm](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex).
In units of its common pole coefficient, it rescales the coupling
by -3/2, the vector by +1/2, the shifted vector antifield by
-1/2, and the Majorana spinor by -1/2. These give -1 on the
ordered rigid two-point vertex, -1 on the Majorana two-point
kinetic term, and -2 on the cubic Majorana interaction. The
auxiliary-antifield mixing has no tree attachment in this packet.
For the cubic rigid amplitude there is no physical dimension-four
local vertex with a vector antifield, a Majorana spinor, one
vector and the rigid ghost. Differentiating the cubic Majorana
vertex in the source antifield channel, with the graded signs
and actual colors, gives the tree number (11-3i)/2. Its action
counterterm is -22+6i (the adjoint Casimir is 2).

| Tree term in the counterterm bracket | Signed coefficient of the common MS-bar factor |
|---|---:|
| Variation of incoming counterterm | 205/24 + 35i/8 |
| Action: rigid two-point | 29+i |
| Action: Euler two-point | -14-6i |
| Action: Euler three-point | -22+6i |
| Action: rigid three-point | 0 |
| Minus counterterm of the classical outgoing variation | -37/24-43i/8 |
| **Sum** | **0** |

These are all in signed-curvature units of g³/(4 pi)² and
unit rigid coefficient. Each pole insertion is a strictly barred
local tensor. A tree antibracket pairs only the physical
conjugate slots of that tensor; differentiating with respect to
any omitted hatted coordinate gives zero. The explicit tree
maps otherwise use four-dimensional matrices and fixed color
sums. There is thus no d-dimensional trace hidden in these
sewings to leave a finite term after multiplication by 1/epsilon.
The same MS-bar factor, including its constant part, multiplies
the whole table and cancels.

## Finite restoration and representative

The particular action restoration is the sum of a functional of
the vector alone and one quadratic in the Majorana antifield.
The source also depends only on vector and Majorana antifield
jets. The direct bracket is zero term by term: neither
functional depends on a conjugate variable of the other.
This does not discard the restoring action from bulk Ward
identities; its breaking bracket cancels the reducible bulk
defect bridges in the pinned extraction. The 1PI ordinary
calculation already matches the primitive marked result
independently at this probe.

Therefore the field-projected, first-rigid-degree g³ coefficient
of s₁ in this representative agrees with the bare Ward
difference. For the literal two-b relative derivative it is
**(77/48 + 3i/2) g³/(4 pi)²** on this one projection. This is not
an equality of complete off-shell tensors, a general-color
renormalization theorem, or a cohomology statement for the
uncontracted color source.

As a bookkeeping test, multiplying the incoming, action and
outgoing *pole residues* by independent factors of the form
1+(d-4) times a scalar yields a finite term given by twice the
incoming bare pole times its scalar, minus twice the action
counterterm pole times its scalar, minus twice the outgoing
bare pole times its scalar. A common scalar gives zero. This
test quantifies lift dependence at the probe; arbitrary
independent multipliers are not claimed to preserve the bulk
master equation. The exact response polynomial and separately
read pole families are in the
[receipt](out/open-relative-g3-projected-counterterms.json).

```sh
OPENBLAS_NUM_THREADS=1 python check-open-derivative-g3-projected-counterterms.py
```
