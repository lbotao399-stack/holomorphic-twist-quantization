# Complete finite reduction of the ordinary BMHV vector hexagons at \(g^5\)

This closes the **two-linear-curvature source with five cubic Yang–Mills
vertices**, at the same fixed external SU(2) colors, momenta, and
polarizations as [the local calculation](open-derivative-g5-ordinary-vector-hexagons.md).
It does not include lower incoming topologies, other BV replacements,
outgoing source partners, or bulk/counterterm contributions.

In the signed curvature-source convention and units \(g^5/(4\pi)^2\),
the result has a pole \(-13/(6\epsilon)\), with coefficient \(-13/6\) multiplying
\(\log\mu^2\), and these finite terms:

- The barred rational part and the full rational sum are recorded as exact Gaussian rationals in the receipt.
- Local term from explicit evanescent loop components: \(13/30\).
- 17 unrecombined bubble logarithms, represented by 9
  logarithms of prime integers after exact factorization.
- 141 scalar boxes and 81 scalar triangles. No independent
  scalar pentagons or hexagons remain at this order in \(\epsilon\).

The complete complex rational coefficients, the positive arguments of
all bubble logarithms, and a representative shift set for each scalar
master are in [the exact receipt](open-derivative-g5-ordinary-vector-hexagon-finite-receipt.json).
For a shift set \((r_1,\dots,r_n)\) and \(n=3,4\), the master is
\(\Gamma(n-2)\) times the integral of
\((\sum_{i<j}x_i x_j |r_i-r_j|^2)^{2-n}\) on the unit simplex, with
measure \(dx_1\cdots dx_{n-1}\) and \(x_n=1-\sum_{i<n}x_i\).
The coefficient of each term for the literal relative two-\(b\)
operator is \(-1/4\) times the tabulated coefficient. The nonlocal
terms of this single diagram family do not determine locality
of the final \(s_1\).

## Checks

Both orientations and all 168 pinched pentagon numerators are included.
The exact polynomial reflections reduce this to 84 independent
integrals, without identifying scalar functions beyond congruent
Euclidean squared-distance data. The dimensional tensor reduction
matches the directly computed barred pole and its scale logarithm.
All 141 box coefficients reproduce the independent unpinched
hexagon cut result. All 425 individual box coefficients in the 85
journaled tensor evaluations also agree with independent pentagon cuts.
Two direct parameter integrations reproduce the full Laurent finite
parts of distinct routed pentagons to absolute deviations of
1.82e-10 and 1.25e-8, respectively. These are not checks of a Ward sum.

The optional sparse polynomial angular-averaging replay replaces
dense symbolic polynomial products without changing the dimensionally
continued Wick trace or radial recurrences. At five distinct shifts
it uses the invertible barred shift differences, and at lower
topologies it retains the first-order angular factor that multiplies
a UV pole. Its output agrees exactly at the checked Laurent samples.

## Replay and audit

Use the [previous commands](open-derivative-g5-ordinary-vector-hexagon-boxes.md)
to produce the raw hexagons, their reflection certificate, and the box
table. Run the tensor job to completion (omit the sample limit), then:

    python check-open-derivative-g5-ordinary-vector-hexagon-finite.py open-derivative-g5-ordinary-vector-hexagons-receipt.json out/masters.json out/boxes.json out/finite.json

No twisted amplitude enters these reductions or checks.
