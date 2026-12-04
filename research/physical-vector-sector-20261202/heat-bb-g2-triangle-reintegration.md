# Independent integration of the standard-gauge \(g^2\) heat-cut triangles

This replays the **physical standard-gauge** Stage 31 pure-SYM source
\(\operatorname{tr}(\widehat f\,\widehat f)\), with the two-field,
off-shell Wick numerators frozen in
[the existing Stage 31 record](../../stage31/oneloop/out/op_b_b_pure.json).
It changes the integration implementation, not the source or the Wick
contractions. It does not use the split or twisted rules. It is not the
two-regulator match: the stored \(G_0\) fields, source normalization and
ordered matrix colors have not been transported to the present
Majorana-BMHV comparison basis, and the bulk and composite contributions
are not combined here.

## Triangle weights and contact cross-check

With two ordinary times, put \(L_3=\log(3/2)\). At critical degree
\(N=2+\alpha_1+\alpha_2+\beta\), the formula in
[the heat-cut moments note](heat-uv-cut-moments.md) gives:

| Ordinary time monomial | Marked time power | Weight |
| --- | ---: | --- |
| \(1\) | 0 | \(-L_3\) |
| \(u_1\) | 0 | \(-1/12-L_3/2\) |
| \(u_1^2\) | 0 | \(-17/216-L_3/3\) |
| \(u_1u_2\) | 0 | \(-17/216-L_3/6\) |
| \(1\) | 1 | \(1/6\) |
| \(u_1\) | 1 | \(2/27\) |
| \(1\) | 2 | \(1/54\) |

For a critical numerator with marked power zero, the coefficient of
\(-\log((m+1)/m)\) equals the zero-time contact simplex moment
\(\prod_i\alpha_i!/(m+\sum_i\alpha_i-1)!\) with \(m\) ordinary
edges. To see this independently, set \(u_i=T x_i\) in the contact
integral, before restricting the times, and use the ordinary-simplex
Dirichlet integral. The radial measure is \(dT/T\). For a deliberately
shared barred contact numerator this same angular moment is its
dimensional pole residue from \(T^{-1+\epsilon}\). It is **not** the
pole of the full BMHV graph; that assertion would require a proof
that the numerators, insertions and normalization agree.

## Wick numerator reintegration

Take loop momenta \(q,q-p_1,q-p_1-p_2\). For Gaussian mean
\(\sum t_i s_i/\sum t_i\), \(s_i=(0,p_1,p_1+p_2)\), independently
enumerate centered pairings with variance \(1/(2\sum t_i)\).
For \(r\) pairs, the finite scaling selects order \(r\) in the expansion
of the external Gaussian. The potential \(1/t_{\min}\) piece selects
order \(r-1\). The integration separates the marked-time powers:
terms with positive marked power have no zero-time contact numerator.
The library checks the contact simplex against the log coefficient
for every retained centered moment.

The independent rational arithmetic replay reproduces all 30
two-field coefficients of the *sum* of the three raw triangles
and its zero power divergence. It also returns the coefficients and
log residues separately for each cut. The match is polynomial:
the inputs and outputs have degree at most three in the eight
external momentum components; the 165 integer simplex nodes of
coordinate sum at most three determine that polynomial. Evaluation at
those nodes is evaluation of the already extracted local Taylor
coefficient, not an infrared prescription for raw loop integrals.

For example, at \(p_1=(1,2,3,4)\), \(p_2=(2,-1,5,1)\), the coefficient
of the ordered \(\bar\lambda_{\dot-}(p_1)V_1(p_2)\) component is:

| Marked edge | Rational coefficient | Coefficient of \(\log(3/2)\) |
| --- | --- | --- |
| \(q\) | \(101/54-16i\) | \(10+40i/3\) |
| \(q-p_1\) | \(-4/27-i/9\) | \(-32/3+20i\) |
| \(q-p_1-p_2\) | \(-61/54-61i/9\) | \(6+38i/3\) |
| Raw triangle sum | \(16/27-206i/9\) | \(16/3+46i\) |

Units are \(g^2/(4\pi)^2\) in **the stored Stage 31 source and
\(\mathfrak{gl}(2)\) color convention**, with \(E_{01}\) on the first
external field and \(E_{10}\) on the second. This table is intentionally
not an amplitude for the normalized \(bb\) product in BMHV. The
nonzero logarithm of the raw sum must not be set to zero in isolation.
The next check must transport and add the incoming local source,
the restoring bulk action, and the outgoing subtraction consistently,
including the finite source convention.

Run **node replay_heat_bb_g2_triangles.js**. No external numeric package
or Stage 31 integration code is used.
