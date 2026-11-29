# Independent review of the matter and mixed three-loop source families

The independently derived original Clifford sewing, all Gaussian tensor
moments, and every reported Laurent coefficient agree with
`q3_matter_source_selfenergy` and `q3_mixed_source_selfenergy`.
The comparison covers **all 24 finite tensor blocks and all 96
coefficients of \(\epsilon^{-3},\epsilon^{-2},\epsilon^{-1},1\)**.
No calculation module from either author packet is imported.

## Original Clifford sewing

The review implements a two-generator Clifford algebra directly from

\[
\bar{\slashed k}^{\,2}=-\bar k^2,\qquad
\hat{\slashed k}^{\,2}=-\hat k^2,\qquad
\bar{\slashed k}\hat{\slashed k}
=-\hat{\slashed k}\bar{\slashed k}.
\]

It gives

\[
\slashed k\bar{\slashed k}\slashed k
=(\hat k^2-\bar k^2)\bar{\slashed k}
-2\bar k^2\hat{\slashed k},
\]

\[
\begin{aligned}
\slashed k\bar{\slashed k}\slashed k
\bar{\slashed k}\slashed k
={}&\bigl[(\bar k^2)^2-3\bar k^2\hat k^2\bigr]
\bar{\slashed k}\\
&+\bigl[3(\bar k^2)^2-\bar k^2\hat k^2\bigr]
\hat{\slashed k}.
\end{aligned}
\]

Together with the original phases \((-i)^3=i\) and
\((-i)^5=-i\), these reproduce both sewn propagator polynomials
in the matter packet. For a gauge self-energy the same multiplication
gives \(\slashed k^3=-k^2\slashed k\), hence the exact original
identity \(P(-iC_d\slashed k)P=P\). Both serial mixed orders thus
have the one-matter numerator while retaining their different original
ordered colour factors.

## Independent Gaussian calculation

The review expands the Gaussian polynomials directly, using independent
commuting Gaussian variables for all four barred directions and two
open hatted directions. A monomial contributes zero if a variable has
odd degree; an even degree \(2j\) contributes
\((2j-1)!!\) times the variance to degree \(j\). All shift
components remain symbolic.

For each \(m=0,1,2\), this independently checks the barred metric,
hatted metric, two-barred momentum, mixed momentum and two-hatted
momentum tensors: fifteen complete Gaussian polynomial identities.
The coefficients are precisely the two tables in the matter packet.

For the original denominator
\((k^2)^{2+m+r\epsilon}(k-p)^2\), the shift
\(k=\ell+(1-x)p\) gives the metric radial factor
\(\Gamma(l+(r+1)\epsilon)\). The remaining parameter exponents
are \(m+1-l-\epsilon\) and \(l-(r+1)\epsilon\). Therefore the
metric factor is exactly

\[
\frac1{2^{m+1-l}}
\left(\frac{\bar p^2}{p^2}\right)^l
\frac{\Gamma(l+(r+1)\epsilon)
\Gamma(m-l+2-\epsilon)\Gamma(l+1-(r+1)\epsilon)}
{\Gamma(m+2+r\epsilon)\Gamma(m+3-(r+2)\epsilon)}.
\]

The two external momentum factors change the radial Gamma argument and
parameter exponents by one, giving

\[
\frac1{2^{m-l}}
\left(\frac{\bar p^2}{p^2}\right)^l
\frac{\Gamma(l+1+(r+1)\epsilon)
\Gamma(m-l+1-\epsilon)\Gamma(l+2-(r+1)\epsilon)}
{\Gamma(m+2+r\epsilon)\Gamma(m+3-(r+2)\epsilon)}
\]

times the original \(p_Np_P/p^2\) tensor. No hatted output index is
contracted in this derivation.

## Independent normalized-Gamma expansion

The new series engine applies Gamma recurrence to each individual Gamma
factor before expanding. It multiplies all rational linear factors as
truncated exact polynomials. The residual factors use

\[
\log\Gamma(1+a\epsilon)
=-\gamma_Ea\epsilon
+\frac{\zeta(2)a^2\epsilon^2}{2}
-\frac{\zeta(3)a^3\epsilon^3}{3}
+O(\epsilon^4).
\]

The original \(e^{(r+1)\gamma_E\epsilon}\) cancels the linear
Euler terms separately for every Gamma product. The scale factor
\(e^{-(r+1)\epsilon\log(p^2/\mu^2)}\) is kept independently in
every forest. Cubic order in the regular series is necessary because
the largest original pole is cubic.

For the two-matter packet the weights are
\(\binom2r(-1)^{2-r}\epsilon^{r-2}\). For the mixed packet the
four actual forests have weights

\[
\frac1{\epsilon^2},\qquad
-\frac1\epsilon,\qquad
-\frac{1-\epsilon}{\epsilon},\qquad
1-\epsilon,
\]

with zero, one, one and two uncontracted bubble factors, respectively.
The review retains the unequal two single-counterterm weights. Their
sum is \(-(2-\epsilon)/\epsilon\), not \(-2/\epsilon\).

The independently calculated poles are:

| Family | Metric | Pole |
|---|---|---|
| Two matter, serial | Barred | \(1/(12\epsilon^3)+5/(72\epsilon^2)-11/(108\epsilon)\) |
| Two matter, serial | Hatted | \(1/(9\epsilon^3)+5/(216\epsilon^2)-367/(2592\epsilon)\) |
| Two matter, split | Barred | \(1/(12\epsilon^3)+1/(24\epsilon^2)-7/(72\epsilon)\) |
| Two matter, split | Hatted | \(1/(6\epsilon^3)+1/(72\epsilon^2)-185/(864\epsilon)\) |
| One gauge, one matter | Barred | \(1/(12\epsilon^3)+1/(18\epsilon^2)-23/(216\epsilon)\) |
| One gauge, one matter | Hatted | \(1/(9\epsilon^3)+1/(27\epsilon^2)-25/(162\epsilon)\) |

All momentum-tensor poles vanish. All 24 complete finite polynomials,
including every \(\bar p^2/p^2\), logarithm and \(\zeta(3)\)
coefficient, agree exactly with the author certificates. The independent
finite polynomials are stored in the review JSON for comparison.

## Scope and reproduction

```bash
python stage30/q3_selfenergy_extension_review.py --check
```

The review stores the hashes of the two inspected certificates. It
checks the exact formula evaluation for the stated zero-total-source-
momentum families, retaining the full continued external momentum.
It does not independently repeat the authors' entire edge-subset census
or outer Wick enumeration, add finite restoring insertions, or claim
that these families exhaust \(Q_3\). The convergence interval of the
reduced scalar-bubble/outer representations does not assert absolute
convergence of each unsplit original linear fermion numerator.
