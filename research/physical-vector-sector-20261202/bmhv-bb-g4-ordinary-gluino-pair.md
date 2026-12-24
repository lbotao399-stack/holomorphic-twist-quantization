# Ordinary BMHV bb gluino-pair graphs at fourth coupling order

This calculation evaluates the ordinary one-particle-irreducible
contracted $bb$ source graphs with two external Majorana gluinos and
two external vectors, after the second gluino is sewn to the linear
rigid curvature variation. It is one part of the upper Ward source
amplitude, not a separately renormalized local one-loop differential.

## Assignment and conventions

Use the rank-three momenta $e_1,e_2,e_3,(1,2,3,0)$, surviving
external gluino component $\bar\lambda_{\dot1}$, and vector
polarizations $(1,1,0,1),(0,1,1,-1),(1,0,1,1)$. The external
color assignment is $(1,1,2,2)$ in that order. These are the same
external data as for the [vector-antifield and antighost pair](bmhv-bb-g4-ordinary-antifield-pair.md).
The Wick order places the surviving odd gluino first and the sewn
odd gluino second. Evaluate the second slot using the linear
curvature variation with the signed graded product rule. In the
source-engine convention, its two components are $-2i$ times the
contraction of the assigned momentum and vector polarization with
the matching rigid antifield vertex tensor. The other two spinor
components are zero. Moving the sewn position changes the assigned
momentum, vector polarization and color, not the chosen exterior
Grassmann order. In particular, no three-point color sign has been
imported into the four-point calculation.

The primitive rings have at least two cubic gluino vertices. The
sequence enumeration also allows additional gluino vertices, three-
and four-vector vertices, and both nonlinearities in the vector
curvature source. It keeps the loop routing and nonzero transfer at
the insertion. An independent three-field replay checks the early
vector contraction and physical color relabeling before the new
four-field tensor reduction: both sewn three-point slots agree
monomial by monomial with the former unprojected Wick replay
(366 and 242 nonzero routed coefficients).

## Why there is no evanescent finite contribution here

Write the coupling order in the source as $s$. Its numerator has
degree at most $2-s$ in the loop. Let $n_3,n_4,n_\lambda$ count
the additional cubic gauge, quartic gauge, and gluino-line vertices
beyond the two obligatory gluino vertices. For the ordinary graphs
at this order $s+n_3+2n_4+n_\lambda=2$. The denominator count is
$3+n_3+n_4+n_\lambda$. There are $1+n_\lambda$ internal fermion
propagators, so the loop numerator has degree at most
$3-s+n_3+n_\lambda$. The UV degree is therefore at most $-1$;
the curvature sewing multiplies only exterior data and does not
raise it. All routes in the finite replay have unit powers and
distinct Euclidean shifts. Thus the possible massless soft points
are integrable and there is no hidden infrared pole. Contributions
with explicitly contracted extra-dimensional indices cannot leave a
finite term by multiplying an ultraviolet or infrared pole in this
packet. A separate Taylor/angular evaluation also retains the
extra-dimensional Clifford terms and checks the pole and evanescent
finite part directly. This argument does not justify dropping hats
in the pure-vector or rigid-antifield families.

## Reproduction

    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-gluino-pair.py --stage calibrate
    for slot in 1 2 3; do
      OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-gluino-pair.py --slot "$slot" --stage raw
      OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-gluino-pair.py --slot "$slot" --stage hat
      OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-gluino-pair.py --slot "$slot" --stage reduce
    done

The raw replay stores the barred monomials and a SHA-checked Wick
receipt. The reduction stage checkpoints exact route integrals and
can be resumed without repeating the already computed routes if the
numerator input is unchanged.

On one actual routed numerator per sewn slot (a box route for the
first, triangle routes for the second and third), direct parameter
quadrature also checks the integrated amplitude, not just the
generic tensor reducer. The observed absolute deviations from the
scalar expansion were 5.24e-11, 1.12e-15 and 1.47e-13,
respectively. These three are numerical integration comparisons,
not a claim that the entire finite sum was numerically re-integrated.

    OPENBLAS_NUM_THREADS=1 python check-bb-g4-gluino-pair-direct-integral.py

## Exact integrated results

| Sewn vector slot | Barred Wick assignments | Routed numerators | Box classes | Triangle classes |
|--|--:|--:|--:|--:|
| 1 | 6,528 | 14 | 15 | 17 |
| 2 | 4,736 | 30 | 25 | 21 |
| 3 | 4,736 | 30 | 25 | 21 |

Every route has zero pole. The independent local BMHV replay
includes 9,472, 6,464 and 6,464 accepted attachments and gives zero
barred pole and zero explicit evanescent finite part in each slot.
The exact three-slot sum has 25 box and 21 triangle distance
classes plus bubble logarithms and rational terms, with no pentagon
or subtraction-scale logarithm. It is saved in
[out/bb-g4-ordinary-gluino-pair-combined-0.json](out/bb-g4-ordinary-gluino-pair-combined-0.json)
in the signed source-engine normalization. The exact boxes and
triangles span the same distance classes as the previously computed
antifield/antighost pair at this probe. Adding just those two finite
results leaves nonzero coefficients in every one of these classes.
Consequently that partial sum is not the local Ward result; the
remaining antifield, vector and bulk partners must still be sewn.

    OPENBLAS_NUM_THREADS=1 python combine-bb-g4-ordinary-gluino-pair.py
