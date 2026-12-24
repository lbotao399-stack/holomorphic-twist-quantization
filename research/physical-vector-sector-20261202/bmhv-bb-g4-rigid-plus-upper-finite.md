# Complete finite rigid-plus upper source term at the rank-three g4 probe

This is the ordinary curvature source with a bulk rigid-curvature
vertex carrying an exterior plus gluino antifield, sewn to the free
Euler variation of the specified external barred gluino. It is not
the ordinary bulk bracket with the tree source. The kinematics,
tensor conventions and field and color assignments are those of
[the full-transfer calculation](bmhv-bb-g4-upper-only-boxes.md).
The exterior free Euler factor in the signed convention is $i$
for this slot. The two minus-antifield variants have zero exterior
factor on this ray.

All 58 routed barred numerators from the prior Wick enumeration
are integrated. Their sum has 25 scalar box distance classes and
21 scalar triangle classes, together with bubble logarithms and
a rational remainder; it has no pentagon master and no
subtraction-scale logarithm. All 28 box coefficients, including
zeros, agree with the earlier independent cut ledgers. The direct
local angular computation, including extra-dimensional vertices,
has 37,888 accepted Wick attachments and gives zero barred pole
and zero explicit evanescent finite term. Both checks apply to
this entire upper rigid-plus family, not to the pure-vector family.

For the absence of a pole, write $s$ for the source coupling order
and let $n_3,n_4$ count the cubic and quartic gauge vertices in the
ring. The rigid vertex itself is order $g$. Then
$s+n_3+2n_4=3$; there are $2+n_3+n_4$ denominators and at most
$2-s+n_3$ loop numerator powers. The UV degree is at most
$-1$, and the distinct nonexceptional Euclidean routes have no
doubled soft denominator. The exterior Euler factor does not
increase loop degree. This power count is consistent with the
separate local replay; it does not constrain the ordinary finite
terms.

Exact result:
[out/bb-g4-upper-bulk-plus-0.json](out/bb-g4-upper-bulk-plus-0.json).
Independent checks:
[out/bb-g4-upper-bulk-plus-0-finite-check.json](out/bb-g4-upper-bulk-plus-0-finite-check.json).

    export OPENBLAS_NUM_THREADS=1
    python check-bb-g4-ordinary-remaining-upper.py --family bulk-plus --stage raw
    python check-bb-g4-ordinary-remaining-upper.py --family bulk-plus --stage reduce
    python check-bb-g4-ordinary-remaining-upper.py --family bulk-plus --stage hat
    python check-bb-g4-ordinary-upper-finite-family.py bulk-plus
