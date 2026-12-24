# Ordinary barred triangle and box partners for the open-color relative derivative

This is the three-field test of the physical, untwisted Majorana BMHV
calculation. The input is
`-[(covariant holomorphic derivative of f-hat)_A f-hat_B -
f-hat_A (covariant holomorphic derivative of f-hat)_B]/4`,
where f-hat is the BV-completed curvature defined in the preceding notes.
The derivative is along the plus-dot-one direction. To convert the displayed source coefficients to the literal relative b
input, multiply by -1/4 once, since b = -f-hat/4. The output
has one barred gluino and two vectors. Color axes are T3,T8 at the input
and T2,T1,T8 at the output, with T_a equal to the Gell-Mann matrices divided
by two. The first vector is longitudinal; the second has Cartesian
polarization (1,0,0,1). Only the first dotted component of the barred gluino
is selected. The two ordered sets (gluino, first vector, second vector) of
outgoing Cartesian momenta are

1. ((1,0,2,0), (0,1,0,2), (1,-1,1,0));
2. ((1,2,0,1), (-1,1,2,0), (0,1,-1,2)).

The table gives the **unsigned** source partner coefficients in the same
units, Fourier convention, and source normalization as the previous
numerator probe: strip the rigid ghost and the common g^3/(4 pi)^2.
The incoming entries already include the exterior classical supersymmetry
variation or the linear antifield Euler factor. Subtract the outgoing
entries when forming the Ward difference. All entries exclude explicit
hatted terms and marked graphs. Finite values are at mu^2=1.

| Family | Propagators | Pole 1 | Finite 1 | Pole 2 | Finite 2 |
|---|---:|---:|---:|---:|---:|
| Incoming partial derivative | 3 | 9/2 | -5.036066561 - 9.736160049 i | 9/4 - 9i/2 | 3.775652003 + 5.302970486 i |
| Incoming connection | 3 | -9i/2 | -4.033319226 - 2.976113947 i | -9i/4 | -3.896041082 + 0.502943345 i |
| Incoming antifield, linear Euler factor | 3 | 9i | 2.495329850 + 17.488256747 i | 9i/2 | -2.194775973 - 2.674748347 i |
| Outgoing rigid | 3 | 2 - i/2 | 1.114457508 - 1.933672039 i | -5/2 - 3i | 1.861485328 - 6.924647963 i |
| Outgoing gauge, mixing insertion | 3 | 3 - 9i/4 | 2.671686263 - 2.628764697 i | 3/4 - 27i/4 | 0.656180398 - 4.655623583 i |
| Outgoing gauge, mixing insertion | 4 | -2 - i | -2.036843379 + 1.334931603 i | 1/4 + 3i | -4.476601334 + 2.633946787 i |

The other four-propagator source families vanish on these two probes, not
as general color or momentum tensors. Each sample has 26 nonzero
numerator rows, including six ordered outgoing gauge box rows. Two of the
six are the loop reversal pair with the two gauge-gaugino vertices and
the ghost-gaugino mixing insertion, with `gg|gg|mix` and `mix|gg|gg`
in engine order. **Each has exactly zero pole** but its finite amplitude
is 0.565668891 - 0.620212508 i in sample 1 and
0.918942252 - 0.596761413 i in sample 2. Keeping only pole-supported
graphs would delete this pair.

## Integration and checks

All denominators, including coincident routings at the quadratic mixing
insertion, are retained with multiplicity. For m propagators, group equal
routes into l distinct routes with powers alpha_i, whose sum is m. Use
Dirichlet simplex density
`Gamma(m) prod(x_i^(alpha_i-1))/prod(Gamma(alpha_i))`
with the barred angular factor
`prod((k_i-1)!!)/(2^j Gamma(m))` for a Cartesian even loop monomial
of degree 2j. The variance is the sum of
`x_i x_k |P_i-P_k|^2` over unordered distinct-route pairs.
The radial index is `r=2+j-m`. All convergent terms at negative r
are kept.

For sector quadrature, choose the largest and second largest of the
l simplex coordinates, h and k. Write x_h=1/B and x_i=t w_i/B
otherwise, with w_k=1, B=1+t sum(w_i), and all independent variables in
[0,1]. The simplex Jacobian is t^(l-2)/B^l. The variance is t/B^2
times a positive polynomial bounded below by |P_h-P_k|^2.
The Dirichlet powers give a net t^(m-alpha_h-1+r) before the numerator.
To handle a repeated route, expand the shifted moment polynomial
exactly around -P_h. Its homogeneous part of degree d contributes
an additional (t/B)^d. The replay checks this cancels any negative
endpoint power term by term on these rows. This check is not a general
claim for arbitrary repeated-denominator diagrams.

The 36-node sector quadrature agrees per radial index with the
independent 240-node smoothed Duffy quadrature to within 2.4e-8 on
both probes. The 22-to-36 node sector shift is below 1.4e-9.
These are observed differences, not rigorous numerical error bounds.
The pole is calculated using exact Dirichlet moments from the unexpanded
numerators. All ten source-family/propagator poles per probe match the
independent symbolic Taylor/shifted-simplex tables exactly. Row by row,
changing mu^2 from 1 to 2 gives the exact pole times log(2) to the
reported tolerance.

## Replay and scope

In the work directory with the Stage 36 rules and previously produced
ordinary pole tables:

```sh
python replay-open-derivative-barred-partners.py out/open-relative-barred-sector --sample 0
python replay-open-derivative-barred-partners.py out/open-relative-barred-sector --sample 1
python check-open-derivative-barred-partners.py out out/open-relative-barred-sector
```

The numerator replay is sharded by actual ordered interaction sequence.
The paired gauge-box rows are retained separately. This calculation
completes the **ordinary barred higher-propagator source terms of these
two probes**, not their finite Ward difference. For the latter the
previously evaluated ordinary bubbles, nonlinear lower antifield source,
explicit BMHV hatted terms, marked terms, and the independent finite
bulk/source-contact completion must be assembled with common
normalizations. No all-momentum or all-g conclusion is drawn from the
two samples.
