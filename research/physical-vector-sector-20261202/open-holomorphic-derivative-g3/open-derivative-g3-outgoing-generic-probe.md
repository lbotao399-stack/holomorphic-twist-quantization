# Ordinary outgoing one-loop amplitudes at a noncommuting open-color probe

These are the ordinary outgoing amplitudes in the Majorana DR-BMHV
scheme, not the finite Ward difference or the one-loop differential.
Insert the classical rigid and ordinary gauge variations of
`((nabla_(+ dot1) b)_A b_B - b_A (nabla_(+ dot1) b)_B)`.
Use the pinned completed-curvature engine, in which the result
reported below uses the insertion
`-1/4 ((nabla_(+ dot1) fhat)_A fhat_B - fhat_A (nabla_(+ dot1) fhat)_B)`.
Multiply the table by -1/4 for the literal two-b insertion, since
`b_A = -fhat_A/4` and
`fhat_A = fbar_(++,A) + 2 i lambda_A^(antifield,-)`
at unit rigid coefficient.

## Probe

- SU(2) with structure constant C_123 = +1 and input/exterior color
  tuple (A,B,gluino,vector 1,vector 2) = (1,2,1,1,3).
  The exterior vector generators do not commute.
- Gluino and vector momenta, respectively, are (1,2,0,1),
  (-1,1,2,0), (0,1,-1,2) in the Cartesian barred basis.
  These three vectors have rank three, each nonempty sum is
  nonzero, and the operator carries transfer (0,-4,-1,-3).
- Gluino polarization is the first dotted component. Vector
  polarizations in the same Cartesian basis are (1,0,1,0) and
  (0,1,0,1), neither longitudinal.

## Result

Units: rigid coefficient times g^3/(4 pi)^2. The outgoing sign is
before subtracting it from the Ward sum. The barred finite term
includes the continuation of angular averages in the dimension of
the loop integral, but no explicit hatted Dirac contractions. The
explicit hatted finite term is taken from the independently
integrated angular tables, not fitted to the expected Ward sum.

| Insertion | Grouped records | Pole (coefficient of 1/epsilon) | Explicit hatted finite term | Total finite at mu^2=1 |
|---|---:|---:|---:|---:|
| Rigid connection variation | 15 | -1/2 - 3i | 5 + i/4 | 28.1711426533 - 7.6290142772i |
| Ordinary gauge variation with one rigid mixing | 18 | -25/24 - 19i/8 | (67 + 127i)/96 | 1.8028520603 - 3.4733008281i |

The [exact amplitudes](out/open-relative-g3-outgoing-generic-probe-amplitudes.json)
are stored separately for every vertex/attachment group, retaining
scalar triangles, logarithms and rational terms. The triangle label
records the three squared route differences. In this packet there
are no nonzero four-distinct-route masters: the gauge insertion
has four-propagator records with a repeated route, and those
reduce to triangles and lower masters. There are no infrared poles
in the original nonzero grouped numerators at this probe.
The separate sums agree exactly under exchange of the two vector
legs (momenta, polarizations and colors together). The poles
agree with the independently evaluated all-momentum Wick/Taylor
tables. As an independent integration check, shift the numerator
first and integrate over a pinned Feynman-parameter simplex.
All 33 nonzero groups agree with the scalar-master evaluation to
within 1.3e-11 on this test, including the repeated routes. Each
group's scale dependence is checked at mu^2=1 and 2.

The sum retains nonzero triangle coefficients. This makes the other
ordinary Ward partners essential; the outgoing subtraction alone
cannot be identified with a local correction. This is one
nonexceptional open-color projection, not a general tensor.

## Replay

Run from the stage directory with its bundled Wick engine, or set
PYTHONPATH to the Stage 36 engine directory. Run both scripts from
this note's directory in the repository.

```sh
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g3-outgoing-generic-probe.py /tmp/outgoing-g3.json \
  --amplitudes /tmp/outgoing-g3-amplitudes.json
python check-open-derivative-g3-outgoing-generic-probe.py /tmp/outgoing-g3.json
```

The compact table has SHA-256
`43417ad227f9a5026b0a91171bb9e0e2a21f0d4d5e927a48abd75c6249c2d78c`.
The replay including unintegrated numerators has SHA-256
`5327c893cd7d5296a839b965177985499f35622cabdc1f9e6b07448f50d738ab`.
