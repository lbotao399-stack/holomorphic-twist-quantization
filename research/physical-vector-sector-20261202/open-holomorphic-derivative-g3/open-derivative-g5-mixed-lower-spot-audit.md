# Ordinary BMHV open-relative mixed incoming cycles: lower-topology controls

This is a direct Wick and integration check of **six individual finite routes**, not a topology sum or a Ward-completed operator. The insertion and external probe are the same as in [the upper mixed calculation](open-derivative-g5-mixed-upper-finite.md). They use the signed curvature-source convention there; multiply the displayed amplitudes by (-1/4) to convert to the literal two-(b) source. The physical external gluino is unmodified. The two mixed replacements are the vector antifield with the external factor (-p^2 V), and the shifted antighost with the factor (-i p\cdot V).

## Enumeration and independent controls

At source coupling order (p) and with (q) ordinary quartic Yang–Mills vertices, the one-loop mixed cycle has (7-p-q) propagator factors and (6-p-q) distinct shifts at this probe. Exactly one line is doubled because the ghost–gluino mixing vertex has no external transfer. Use the full (d=4-2\epsilon) denominators; only the explicit hatted numerator can be omitted here, by the [degree and soft-pole proof](open-derivative-g5-mixed-upper-direct-parameter.md). Do not discard finite terms induced by dimensionally regulated tensor reduction.

- An independent multiset count of cubic and quartic vertices matches **7,648** lower typed jobs, with **616** surviving species-only pruning. This includes both source partial and source connection terms where applicable. The antighost placement at the transverse slot is identically zero.
- At (g^4), the same pruning reproduces all **138** nonzero archived barred route polynomials coefficient by coefficient. The archived 864 jobs include 720 exclusions certified by the species walk.
- At \(g^5\), the lower evaluator also reproduces eight archived upper routed numerators, four in each channel, with the same physical external gluino.
- For each sample, an unpruned Wick contraction reproduces the optimized numerator. The doubled denominator is then evaluated independently by direct sectorized simplex integration and by dimensional tensor reduction, with no inferred Ward or twisted coefficient. The pole is zero in each case.

The table gives signed curvature-source coefficients in units (g^5/(4\pi)^2). All samples use external slot 1 for the mixed partner. The propagator count includes the doubled line twice.

| Mixed partner | Factors | Sample ordered vertex word / source term | Finite coefficient | Absolute quadrature difference |
|---|---:|---|---:|---:|
| Shifted antighost | 4 | `cmf/connection` | (0.5477658978-1.0955317956i) | (3.04\times10^{-13}) |
| Shifted antighost | 5 | `cmfq/connection` | (0.0564119285+0.0738830149i) | (4.06\times10^{-8}) |
| Shifted antighost | 6 | `cccmf/partial` | (0.0245594137-0.0177793844i) | (8.77\times10^{-12}) |
| Vector antifield | 4 | `dmf/connection` | (1.0955317956) | (2.72\times10^{-13}) |
| Vector antifield | 5 | `dmfq/connection` | (-0.3596165862+0.2423287551i) | (1.44\times10^{-7}) |
| Vector antifield | 6 | `dccmf/partial` | (0.0288256035+0.0199881669i) | (5.25\times10^{-12}) |

Here the code words only identify ordering: `c` is the ordinary ghost–gluon vertex, `d` the gauge vertex with a vector antifield, `m` the ghost–gluino mixing, `f` the ordinary gluino–gluon vertex, and `q` the quartic Yang–Mills vertex. At the common four-factor route, the shifted-antighost numerator equals ((1/2-i)) times the vector-antifield numerator exactly, monomial by monomial. No such relation is asserted at other kinematics or topologies.

The [sample certificate](open-derivative-g5-mixed-lower-spot-audit.json) contains the integer shifts, exact numerator polynomials and scalar-master reductions. The complete lower Wick enumeration and the corresponding finite sums are not certified by these samples; the nonlinear, outgoing and bulk Ward contributions are likewise not included.
