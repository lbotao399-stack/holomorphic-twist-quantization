# Bare ordinary-to-marked comparison at a noncommuting open-color probe

This comparison uses the [same signed insertion and exterior data](open-derivative-g3-outgoing-generic-probe.md).
In particular, the three barred exterior momenta span rank three,
neither vector polarization is longitudinal, and the transfer into
the operator is nonzero. The two vector colors do not commute.

The ordinary Ward sum in this convention has signs: incoming
source plus simple ordinary bulk bracket minus outgoing source.
Its [barred sum](open-derivative-g3-ordinary-bulk.md) is free of poles,
boxes, triangles and kinematic logarithms, but it does not yet
include the finite terms from explicit hatted numerators.

## Explicit hatted terms

The additional incoming rows are recomputed with the full BMHV
vertices and propagator numerators, not by covariantizing their
barred answers. Use the open color factors and retain the graded
sewing sign when exchanging the vector slots. Extract the coefficient
of one hatted dimension factor and multiply by -2, since
the hatted dimension is -2 epsilon. Constant pure power Taylor
terms without a scale are omitted; the logarithmic Taylor terms
and the simplex variance terms account for their actual UV
residue at nonzero transfer.

Two distinct integrations agree: Cartesian Taylor expansion to
exterior degree two with scaled integer angular moments, and
denominator-first Feynman parametrization, shifting the barred
numerator and taking the exact normalized Dirichlet moments.
The exact receipts agree on all 595 ordered runs. Each method
finds that the complete hatted finite coefficient is zero in
the additional two-gluino, plus rigid antifield, vector antifield,
shifted antighost, and both gauge antifield spin rows at this probe.
This does not say their barred finite parts vanish.

| Ordinary contribution | Explicit hatted finite term |
|---|---:|
| Previously computed linear incoming rows | 119/15 - 91i/60 |
| Six additional linear incoming rows | 0 |
| Nonlinear incoming rows | 0 |
| Simple ordinary bulk bracket | -22 + 6i |
| Outgoing amplitude (before subtraction) | (547 + 151i)/96 |
| **Signed sum** | **(-9487 + 1397i)/480** |

Adding the barred value (6407-4277i)/480 gives **-77/12 - 6i**.
An exact evaluation of the independently derived
[marked exterior tensor](relative-general-jets.md) gives the same
value. In units of g³/(4 pi)² at unit rigid coefficient, the value
for the literal relative two-b operator is therefore **77/48 + 3i/2**
for this *bare Ward difference*. Neither representation has a pole
at this projection.

This closes the bare comparison at this projection, not the
renormalized open-color differential. A separate source-multiplet
counterterm prescription (including the evanescent lifts and any
finite restoration terms), other projections of the ordinary
identity, and the other exterior channels are not inferred from it.

## Replay

```sh
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g3-upper-hats.py
python check-open-derivative-g3-upper-hats-simplex.py
```

The first script also supports `--assemble-only` for the saved
[ordinary-to-marked receipt](out/open-relative-g3-upper-hats.json).
The [independent simplex receipt](out/open-relative-g3-upper-hats-simplex.json)
reproduces all six rows.
