# Ordinary BMHV bb graphs: vector-antifield and antighost pairing at fourth coupling order

This calculation concerns the ordinary one-particle-irreducible source
graphs for the contracted physical $bb$ insertion, with one exterior
barred gluino and three vectors after tree sewing. It is not the marked
one-loop differential and does not include the other source or bulk
Ward partners.

## Integrand identity

Let $q$ be the momentum at the exterior vector antifield. Keep the
ordinary cubic antifield term $g f^{abc}V_\mu^b c^c V^{\ddagger a}_\mu$
and the antighost vertex $g f^{abc}c^{\prime a}\partial_\mu(V^b_\mu c^c)$
in the same signed action convention. Write $\mathcal A$ for the
unsewn one-loop source amplitude, with the barred gluino ordered first.
Then
$$
 \mathcal A(\bar\lambda,c',V,V)
   = i q_\mu\,\mathcal A(\bar\lambda,V^{\ddagger\mu},V,V).
$$
This identity uses the full regulator. On a primitive source ring the
exterior antighost cannot be at the quadratic antighost–gluino mixing:
that would leave only one internal leg there. Instead, the marked
antighost is on an ordinary ghost cubic vertex. Its two internal legs
are $V$ and $c$, just as for the exterior antifield vertex. Replace
that cubic vertex, keeping its marked exterior assignment, its two
oriented cycle lines, and all remaining vertices. The reversed
replacement is unique even if the graph contains another ghost cubic
vertex. The derivative acts on the exterior antighost; its hat
component vanishes and its barred momentum factor is $-i q_\mu$.
Reordering the odd exterior slot across the odd internal ghost gives
a second minus sign, hence $+i q_\mu$.

After the signed tree vector Euler and antighost variations are sewn,
the paired numerator is the vector-antifield numerator evaluated at
$$
       -q^2 V_\mu+q_\mu(q\cdot V).
$$
Thus a longitudinal exterior vector annihilates the pair. This
argument neither drops the shifted ghost mixing nor identifies the
separate source and bulk counterterms.

## Explicit Wick replay

On the nonexceptional momenta
$e_1,e_2,e_3,(1,2,3,0)$, with $e_j$ the Cartesian unit vectors,
choose the first dotted gluino component and external colors
$(1,1,2,2)$ in the Ward output. The first vector occupies the sewn
slot (the second entry in this ordered list). The two unsewn graph
lists were enumerated independently, including nonlinear source,
quartic gauge, and additional ghost or gluino vertices. With the
barred numerator and physical external legs, each family has
3,312 accepted Wick attachments with nonzero color weight. The
identity holds for all routed numerator coefficients; 5,078 nonzero
coefficients have partners. The projected vertex contraction was
also checked directly against the unprojected tensors on the first
four available Wick attachments in each nonempty sequence.

A separate leading-UV replay including extra-dimensional internal
components gives zero barred pole and zero hat finite term for the
transverse pair at this projection. There were 8,160 accepted
attachments in that replay, including its hatted terms. The UV
vanishing also follows by counting: if the source order is $s$,
its maximum derivative count is $2-s$. The compulsory cubic
antifield, cubic gluino, and quadratic shift vertices are supplemented
by $n_3,n_4,n_{\lambda},n_c$ extra cubic gauge, quartic gauge,
gluino, and ghost vertices. The order condition is
$s+n_3+2n_4+n_{\lambda}+n_c=2$. The numerator rank is at most
$4-s+n_3+n_{\lambda}+n_c$, while the number of propagators is
$4+n_3+n_4+n_{\lambda}+n_c$. Hence the superficial UV degree is
at most $-2$ before sewing; the fixed exterior Euler momentum does
not change that loop count. The double route at the quadratic mixing
does not give an infrared pole at this Euclidean probe, because the
mixing and adjacent gluino propagator contribute soft momentum
powers there. This UV check does not set the ordinary finite
transverse amplitude to zero.

Replays:
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-antifield-pair.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-antifield-transverse.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-antifield-transverse-hats.py

### Transverse numerator and infrared check

For the displayed assignment, retain the external gluino basis
component and take the three ordinary vector polarizations to be
$(1,1,0,1),(0,1,1,-1),(1,0,1,1)$. Integration of the first sewn
vector slot thus uses polarization $(-1,0,0,-1)$ at the vector
antifield. The explicit shifts are retained; no zero-transfer
kinematics is used. The resulting numerator has 5,047 nonzero
monomial coefficients on 38 distinct denominator multisets (each has
one repeated route). At every repeated route, the numerator's
constant and all four first derivatives vanish exactly after
translation to that soft point. The soft-replay script checks this
directly on the accumulated numerator, with no cancellation
assumption about other graph families.

The complete ordinary finite coefficient for this **first sewn slot
only** was integrated at the same probe. It has 25 nonzero box
master coefficients, 21 triangle coefficients, and the remaining
bubble logarithms and rational terms. It has no pentagon master
and no subtraction-scale logarithm. The pole vanishes separately
on every routed numerator, in agreement with the independent local
hat-inclusive replay. The result is in the existing source-engine
normalization, not yet converted to the literal contracted operator.

Exact series:
[out/bb-g4-transverse-anti-1-0.json](out/bb-g4-transverse-anti-1-0.json).
The remaining two sewn slots at this projection and the other Ward
families are not included. The nonlocal master coefficients in this
partial result are not a stand-alone value of the local quantum
supercharge.

The soft test is run after transverse numerator generation:

    OPENBLAS_NUM_THREADS=1 python check-bb-g4-transverse-soft-degree.py
    OPENBLAS_NUM_THREADS=1 python summarize-bb-g4-transverse-anti.py

As a routing cross-check, one can apply the full-dimensional affine
pinches before grouping the numerator polynomials. Translate and
reflect the loop variable to a common denominator representative
before combining terms. This groups the 38 original denominator
multisets into 67 pinched representatives. Every master coefficient
and rational term matches the routewise reduction exactly. This is a
grouping and routing check, not a second Feynman-rule derivation.

    OPENBLAS_NUM_THREADS=1 python check-bb-g4-transverse-affine-grouped.py --canonical

### Sum over all three sewn slots at the same probe

At the same rank-three external momenta, spin and color assignment,
the two other vector legs have now also been used as the sewing
slot. The distinct momentum, polarization and color are preserved
in each assignment, rather than inserting an alternating
three-point color sign. For each slot, the independent local
hat-inclusive calculation gives zero barred pole and zero explicit
hat finite term. Every routed numerator passes the exact double-route
soft check. The ordinary finite lists contain:

| Sewn slot | Barred Wick assignments | Routed numerators | Box classes | Triangle classes |
|---|---:|---:|---:|---:|
| 1 | 3,312 | 38 | 25 | 21 |
| 2 | 2,680 | 46 | 25 | 21 |
| 3 | 2,680 | 46 | 25 | 21 |

The three-slot sum has 25 box classes and 21 triangle
classes in its exact scalar expansion, in addition to the bubble
logs and rational terms when present. There is no overall
subtraction-scale logarithm. The exact grouping, unchanged engine
normalization, and per-slot file hashes are in
[out/bb-g4-transverse-anti-combined-0.json](out/bb-g4-transverse-anti-combined-0.json).
This closes the **ordinary vector-antifield plus antighost graph
family at this projection**, not the other source and bulk partners
or the full one-loop differential.

    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-antifield-transverse.py --slot 2 --resume
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-antifield-transverse.py --slot 3 --resume
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-antifield-transverse-hats.py --slot 2
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-antifield-transverse-hats.py --slot 3
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-transverse-soft-degree.py --slot 2
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-transverse-soft-degree.py --slot 3
    OPENBLAS_NUM_THREADS=1 python combine-bb-g4-transverse-antifield-slots.py
