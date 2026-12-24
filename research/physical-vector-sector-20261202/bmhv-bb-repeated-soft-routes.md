# Repeated soft routes in the fixed-ray one-loop BMHV Ward identity

This checks the infrared step for the **bare primitive one-loop 1PI**
Ward terms at every rigid-ghost degree, including the two-rigid source
and bulk marks. It uses the [fixed source and differentiated BV identity](bmhv-bv-one-loop-source-hessian.md)
and the [pinned physical action and master defect](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex).
Work in massless Lorenz–Feynman gauge on the chiral ray with the
translation ghost set to zero. Keep the auxiliary field \(D\) as
an algebraic field with its contact propagator. Antifields, rigid
ghosts and the local \(bb\) source are not Legendre variables.

## Exact bivalent inventory

Expand the loop Hessian about zero fields with the ordinary diagonal
propagators, treating the constant rigid-ghost-dependent quadratic
entry as an insertion. A vertex on the cycle has two line endpoints.
Every ordinary cubic or quartic monomial, including its BV or
gauge-fixing completion, has a nonconstant exterior field or
antifield when it has two dynamical loop endpoints. The antighost
antifield terms have at most one dynamical slot. The terms linear
in \(\lambda^\ddagger\) or \(D^\ddagger\) with just one dynamical
slot are also not loop Hessian entries. Free quadratic vector,
gaugino, ghost and auxiliary terms are already included in the
propagators.

The integrated one-rigid bulk defect has three gauginos and
therefore an exterior gaugino. The integrated two-rigid defect
contains \(\lambda^\ddagger\nabla\lambda\) and
\(D^\ddagger\lambda\lambda\). The derivative part of the first
monomial has only one dynamical slot; its connection part can
lie on the cycle only with exterior \(\lambda^\ddagger\).
Likewise the second monomial lies on a cycle only with exterior
\(D^\ddagger\). Neither term is a bivalent zero-transfer
insertion. A composite marked or unmarked vertex always carries
its independent source momentum together with any exterior jets.

The only remaining zero-transfer bivalent vertex is
\[
-\mathrm i\,\bar\xi\gamma_M\lambda\,\partial^M c',
\]
where \(c'\) is the Faddeev–Popov antighost and \(\xi\) is the
constant commuting supersymmetry ghost. Both its barred and
hatted parts contribute one soft momentum. In particular
\(\partial^M c'\) here differentiates an **internal** line, not
the source or a fixed nonzero exterior momentum.

## Soft bound

Treat all momenta entering from nonconstant exterior slots, including
the source when present, as nonexceptional Euclidean momenta: no
nonempty proper subset sums to zero. Edges with the same propagator
momentum have a consecutive common route across zero-transfer
vertices, possibly across the choice of where to start reading the
cycle. All other routes remain nonzero at a soft point of this
route. An auxiliary contact line does not introduce a soft
denominator; keeping it in the cycle or collapsing it gives
the same bound.

Along the common route only the two-slot mixing above can connect
successive edges. Its \(\lambda\) endpoint must pair with
\(\lambda\); its \(c'\) endpoint must pair with \(c\), not \(c'\).
Thus if two adjacent mixing vertices share a line it must be a
gaugino. A third mixing vertex would require the middle vertex
to have two gaugino endpoints, so the corresponding ordered
Hessian product is zero. The possible single-route scalings are:

| Number of mixing insertions | Possible shared-route propagator segment | Worst soft degree |
|---:|---|---:|
| 0 | vector, ghost, gaugino, or auxiliary | \(-2\) |
| 1 | ghost and gaugino, either orientation | \(-2-1+1=-2\) |
| 2 | ghost, gaugino, ghost | \(-2-1-2+2=-3\) |
| 3 or more | no compatible contraction | absent |

Here the gaugino has degree \(-1\) because its BMHV numerator
is homogeneous of degree one in its **full** running momentum.
The bosonic and ghost quadratic propagators have degree \(-2\).
The radial measure has homogeneous integral degree \(d=4-2\epsilon\);
the smallest margin is \(1-2\operatorname{Re}\epsilon\), positive
near four dimensions. One may continue the dimension in this bound
by Schwinger parametrizing the soft route and integrating its
large parameter after Gaussian contraction; numerator monomials
give exactly the radial powers in the table or better. It is not
necessary to assign a positive-dimensional hat space at \(d<4\).
A cycle with no distinct second route has only a homogeneous
massless denominator after the loop shift. Its numerator is a
polynomial in that momentum and exterior jets; each term is a
scaleless integral, set to zero in DR, not a separate UV residue
to be kept in this argument.

Therefore repeated routes do **not** supply an infrared
\(1/\epsilon\) even at higher rigid degree. Whenever a projected
mark supplies an explicit \(d-4\) from its spin/tensor algebra,
the only possible nonzero finite limit of that term is its
local UV residue. The bound does not assert by itself that a
particular full higher-rigid spin projection gives \(d-4\);
nor does it determine evanescent or finite source counterterms.
In particular it does not replace an independent renormalized
amplitude calculation in any uncomputed channel.

The [finite endpoint check](check-bmhv-repeated-soft-routes.py)
compares explicit walks and ordered Hessian composition, keeping
both ghost orientations and each numerator degree. It counts
\(5,2,1,0,0,0\) allowed walks with zero through five mixing
vertices. Removing one internal derivative from the unique
two-mixing walk would give degree \(-4\), so the counting alone
without the numerator check would not justify the limit.

```sh
python check-bmhv-repeated-soft-routes.py > /tmp/bmhv-repeated-soft-routes.json
cmp /tmp/bmhv-repeated-soft-routes.json out/bmhv-repeated-soft-routes.json
```
