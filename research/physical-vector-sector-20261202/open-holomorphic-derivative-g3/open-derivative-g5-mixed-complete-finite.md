# Complete linear mixed incoming BMHV amplitudes at the fixed order-five probe

This closes the ordinary one-loop incoming sums for **two specific linear replacements** of a vector leg by a vector antifield or a shifted antighost, including lower and upper topologies. The operator is the literal open-color relative derivative of two $b$'s, $(\nabla_{+\dot 1}b)_A b_B-b_A(\nabla_{+\dot 1}b)_B$, with $b_A=-\tfrac14(\bar f_{++,A}+2i\lambda_A^{\ddagger-})$. External kinematics, polarizations, and colors are those of [the upper mixed calculation](open-derivative-g5-mixed-upper-finite.md). These are fixed-probe, uncompleted Ward amplitudes, **not** the general tensor or the renormalized $s_1$.

Each lower topology retains the repeated ghost–gluino mixing denominator. All 7,648 typed jobs, including the vanishing species assignments, are accounted for; 526 nonzero ordered word-placement records give 1,304 nonzero routed numerator polynomials. Integer replay checks every polynomial's rank, doubled-line soft zero, and exact loop reversal. The resulting 131 shifted-antighost and 159 vector-antifield canonical numerator groups have no affine pinch, as [proved separately](open-derivative-g5-mixed-lower-affine-rank.md). The 84 four-factor rows reproduce the prior independent packet exactly. Independent Cartesian UV evaluation and the full dimensional Laurent reduction agree that the pole is zero for **every** lower group; the explicit hatted contribution is zero by power counting and the doubled-line soft check. Ordinary dimensionally regulated tensor terms were kept. A separate doubled-simplex integration checks the complete lower finite amplitudes without scalar-master reduction.

Coefficients are in literal two-$b$ normalization, in units $g^5/(4\pi)^2$. The combined finite entry uses $\mu^2=1$ for the pure-vector amplitude.

| Computed incoming family | Pole | Finite coefficient |
|---|---:|---:|
| Shifted antighost, lower | $0$ | $0.8134909512+1.1003026244i$ |
| Vector antifield, lower | $0$ | $1.2199912344+4.3373172681i$ |
| Shifted antighost, all its topologies | $0$ | $1.2262742040+1.6099544691i$ |
| Vector antifield, all its topologies | $0$ | $-0.5951042937+0.0432638666i$ |
| Both mixed families | $0$ | $0.6311699102+1.6532183357i$ |
| Both mixed families plus the [pure-vector linear family](open-derivative-g5-ordinary-vector-complete.md) | $7/(3\epsilon)$ | $-5.5531665704+5.2480560645i$ |

The upper and lower vector-antifield imaginary parts have opposite signs ($-4.2940534015$ and $+4.3373172681$); their residual is nonzero. This is a numerical cancellation at the fixed probe, not an algebraic cancellation of scalar-master coefficients. The direct doubled-simplex sums and the master reduction differ by $1.02\times10^{-10}$ and $3.89\times10^{-10}$ respectively in literal normalization. See the [cross-check](open-derivative-g5-linear-mixed-complete-cross-check.json), [lower integer audit](open-derivative-g5-mixed-lower-integer-audit.json), and [Laurent audit](open-derivative-g5-mixed-lower-finite-audit.json). Exact master coefficients are available for the [shifted antighost](open-derivative-g5-mixed-complete-finite-antighost.json), [vector antifield](open-derivative-g5-mixed-complete-finite-vector-antifield.json), and [sum with pure vector](open-derivative-g5-with-pure-vector-exact.json). No box or triangle coefficient vanishes in that sum: all 141 box and 81 triangle coefficients remain nonzero. The outgoing, nonlinear incoming, other linear partners, bulk and counterterm terms are not included.
