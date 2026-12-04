# Exact standard-gauge heat-cut moments for the one-loop \(bb\) comparison

These are proper-time weights, not complete Feynman amplitudes. Color,
Majorana numerators, BV insertion signs, and ordinary counterterm partners
must still be included. In particular the table does not establish
equality of heat-kernel and BMHV \(s_1(bb)\).

Use the standard unsplit gauge and the subtracted ultraviolet cut of
[the physical diagram rules](../../article_current/sec4_diagrams.tex).
If the marked edge has time \(t_{\min}\) in the heat term and time zero
in the contact term, scale the \(m\) ordinary edge times by
\(t_{\min}\) and call them \(u_i\ge1\). Write \(U=\sum_i u_i\).
For a monomial with ordinary numerator powers \(\alpha_i\), marked
time power \(\beta\), and total Gaussian denominator power \(N\), the
dimensionless zero-external-invariant subintegral is
\[
\int_{[1,\infty)^m}\prod_i(du_i\,u_i^{\alpha_i})
 \left((U+1)^{-N}-\mathbf1_{\beta=0} U^{-N}\right).
\]
The original scaling factor is
\(t_{\min}^{\,m+\sum_i\alpha_i+\beta-N}\). This is for the local Taylor
coefficient: it is not a prescription to set the external momenta to
zero in an unrenormalized massless diagram. The heat lower bound is
not the BMHV dimensional regulator. An isolated cut need not have a
finite local limit merely because the dimensionless integral converges.

## Evaluation

Insert the Laplace representation of both inverse powers and use
\[
\int_1^\infty du\,u^\alpha e^{-su}
=e^{-s}\sum_{j=0}^{\alpha}\frac{\alpha!}{j!}s^{-(\alpha+1-j)}.
\]
Define \(c_j\) by multiplying the polynomials
\(\sum_{j=0}^{\alpha_i}\alpha_i! x^j/j!\), and let
\(v=N-m-\sum_i\alpha_i+j\). The contribution of \(c_j\) is divided by
\(\Gamma(N)\) and multiplied by the following factor:
- \(\Gamma(v)((m+1)^{-v}-m^{-v})\) for \(v>0,\ \beta=0\);
- \(-\log((m+1)/m)\) for \(v=0,\ \beta=0\);
- \(\Gamma(v)(m+1)^{-v}\) for \(v>0,\ \beta>0\).

For \(\beta=0\) the logarithmic terms are obtained from the paired
integral, not by separately assigning finite constants to its two
terms. Nonzero individual monomials with \(v<0\), or \(v=0\) without
a subtraction, are outside this convergent formula. If sums of
such monomials cancel, first combine the integrands. Within the listed
convergence range the paired \(\beta=0\) integral has one sign for each
monomial so the Laplace exchange is justified without separating the
two marginal pieces.

## Pentagons: four ordinary edges

These are the weights for the marked pentagon family at the \(g^4\)
benchmark, to be multiplied by the actual tensor numerators. We list
the moment that enters the dimension-zero coefficient, \(N=4+\sum
\alpha_i+\beta\).

| Ordinary time monomial | Marked time power | Weight |
| --- | ---: | --- |
| \(1\) | 0 | \(-\log(5/4)/6\) |
| \(u_1\) | 0 | \(-1/480-\log(5/4)/24\) |
| \(u_1^2\) | 0 | \(-49/48000-\log(5/4)/60\) |
| \(u_1u_2\) | 0 | \(-49/48000-\log(5/4)/120\) |
| \(1\) | 1 | \(1/120\) |
| \(u_1\) | 1 | \(1/500\) |
| \(1\) | 2 | \(1/3000\) |

The equal rational terms for \(u_1^2\) and \(u_1u_2\) do not make
the moments interchangeable: their logarithm coefficients differ.
On a box with three ordinary edges the same routine recovers \(1/24\),
\(-\log(4/3)/2\), and \(-1/72-\log(4/3)/6\) for the three reference
weights in the paper.

Run **node replay_heat_uv_cut_moments.js**. The exact integer routine checks
these ten weights and 60 time-sum identities: reinserting the sum of
edge times into a numerator lowers \(N\) by one, separately before
taking the difference and with the zero-time contact numerator retained.
There are no numerical quadratures and no claims here about pole or
logarithm cancellation in the full \(bb\) Ward identity.
