# Independent review of the selected two-loop source forest

**Verdict:** the tensor and scalar calculations in
[two_loop_source_forest.md](two_loop_source_forest.md) pass an independent
448-check replay. Its result is one labelled original graph in the stated
finite source prescription. It does not determine the full physical
two-loop charge.

The independent program is
[chiral_source_forest_review.py](chiral_source_forest_review.py), with its
complete check record in
[chiral_source_forest_review.json](chiral_source_forest_review.json).
It imports the original Stage 25 gamma matrices and source convention,
and the independently constructed open Clifford realizations. It imports
neither the reviewed source-forest implementation nor its JSON.

## Open source tensor

The literal original triangle numerator is reconstructed as

\[
\left[C_d\hat{\slashed k}\slashed k\gamma_\nu
 (\slashed k-\slashed v)\gamma^\rho\right]_{\lambda_-,a}
 \frac{\delta\mathfrak f_{\rm lin}(m+v-k)}
      {\delta V^\rho(m+v-k)}.
\]

The denominators are \(k^2,(k-v)^2,(k-m-v)^2\). The external
\(m\) has all barred and hatted components. After a Feynman-parameter
shift, the independent implementation sums all six possible rank-two
Gaussian pairings and all three rank-four pairings. It uses

\[
\int_{x_i\geq0,\,\sum x_i=1}x_a x_b\,dx
=\frac{1+\delta_{ab}}{24},
\qquad
\text{rank-two ultraviolet covariance}=\frac12.
\]

The complete rank-four row vanishes. The rank-two row agrees with
equation (9) of the reviewed note, including both

\[
\frac1{6\epsilon}
\left[C_d\gamma_\nu\hat{\slashed m}\gamma^\rho\right]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(v)}{\delta V^\rho(v)}
\]

and the full term proportional to \((d-4)/\epsilon\). This checks
32 and 64 open output entries in the one- and three-hat Clifford
realizations, respectively. Every output spinor coordinate is retained;
the external spinor is not contracted with a terminal hatted state.
These matrix realizations check the separately derived symbolic
dependence on \(d-4\); no interpolation in the dimension is used to
define the answer.

The complete original identities for the other source triangle and
for the remaining graph were checked again with unrestricted symbolic
momenta. They show that the nonzero open hatted counterterm vanishes
only **after** sewing. Its barred-propagator contribution has odd outer
hatted momentum. Its hatted-propagator contribution contains the
identically zero original row

\[
\left[C\gamma_\nu\gamma^\rho\gamma^\sigma\right]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(w)}{\delta V^\rho(w)}
\frac{\delta\mathfrak f_{\rm lin}(r)}{\delta V^\sigma(r)}.
\]

The two source triangles and the source quadrilateral are also found
by enumerating the proper cycles of the actual five-edge graph. There
is no ordinary bulk one-loop cycle in this graph. The quadrilateral's
remaining graph is a polynomial massless tadpole and vanishes in the
declared massless prescription.

## Independent projective integration

Use the parameter grouping already defined in the primitive note:
\(A=\alpha_0+\alpha_1\), \(B=\alpha_2+\alpha_4\),
\(C=\alpha_3\), with \(A+B=1\). After integrating the two relative
line parameters, the first tensor's numerator is

\[
\frac{A^2B^2}{24}(B+C)\bigl[AB+(3A+B)C\bigr].
\]

Its denominator is \((AB+C)^{5-\epsilon}\). Integrating the three
powers \(C^0,C^1,C^2\) by

\[
\int_0^\infty
\frac{C^j\,dC}{(AB+C)^{5-\epsilon}}
=(AB)^{j-4+\epsilon}
\frac{\Gamma(j+1)\Gamma(4-\epsilon-j)}{\Gamma(5-\epsilon)}
\]

and then integrating \(A\) gives, before restoring the external
Schwinger exponent,

\[
\frac{\Gamma(1+\epsilon)^2}{24\Gamma(2+2\epsilon)}
\left[
\frac{1+2\epsilon}{\epsilon(4-\epsilon)}
+\frac{5+1/\epsilon}{(4-\epsilon)(3-\epsilon)}
+\frac4{(4-\epsilon)(3-\epsilon)(2-\epsilon)}
\right].
\]

Exact rational simplification gives equation (16) of the reviewed
note. Its pole is \(1/(72\epsilon)\), and its finite coefficient
is \(19/864\).

Setting \(C=Az\) and taking the actual singular boundary
\(A\to0\) independently gives the density

\[
\frac{x\,y(1-y)}{2(1+z)^4},
\qquad
\int_0^1dx\int_0^\infty dz\,
\frac{x\,y(1-y)}{2(1+z)^4}
=\frac{y(1-y)}{12}.
\]

The complete original quadratic form gives boundary exponent
\(y(1-y)p^2\). Thus the external-exponent correction is exactly

\[
-\frac1{36}\log\frac{p^2}{\mu^2}+\frac5{108}.
\]

The physical finite lower insertion has the independent complete
remaining-graph identity in equation (13) of the reviewed note. Its
integral is

\[
-\frac16e^{\gamma_{\rm E}\epsilon}\Gamma(\epsilon)
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(2-\epsilon)^2}{\Gamma(4-2\epsilon)}.
\]

The resulting coefficients are

| contribution to the first tensor | pole coefficient | finite coefficient |
|---|---:|---:|
| original graph | \(1/72\) | \(59/864-\log(p^2/\mu^2)/36\) |
| proper finite source insertion | \(-1/36\) | \(-5/108+\log(p^2/\mu^2)/36\) |
| before overall minimal subtraction | \(-1/72\) | \(19/864\) |

The logarithm cancels. The remaining local pole is removed by the
overall minimal counterterm. The full remaining-graph identity also
shows that this proper forest contributes nothing to the second
original tensor, whose separately calculated bare coefficient is
\(1/96\).

The literal graph factor is \(-g^3/48\), including the original
\(1/3!\). The labelled source triangle contributes \(-ig^2/4\)
before sewing; inserting an additional isolated \(1/2!\) in that
fixed forest would double-count an action-expansion factorial.

## Finite normalization boundary

The subtraction removes the local term generated by an internal
\((d-4)/\epsilon\), with its declared finite open evanescent
continuation. It does not remove the entire finite one-loop triangle.
The surviving physical part is this contraction's contribution to
the lower insertion in the triangular recovery equation. The other
contractions and finite restoring terms are needed to identify the
complete \(R^{(1)}s_1\mathcal O\).

The certificate verifies the selected graph's calculation, its stated
finite prescription, and the exact cancellation above. It does not
claim the full source normalization, the complete bulk/antifield
restoration, or the complete two-loop charge.

```bash
python stage28/chiral_source_forest_review.py --check
```
