# Three-loop source with one gauge and one matter self-energy

This completes the mixed part of the stated two-self-energy family for
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\) with external
\(\Lambda^C_c(p),\Lambda^D_d(-p)\). The source has zero total
momentum and \(p^2>0\). Both Majorana outputs and the full hatted
external momentum are retained. The coefficient is order
\(g^6/(16\pi^2)^3\), at zero matter mass and zero superpotential
couplings. It is an ordinary-source amplitude with strict proper pole
subtractions.

There are six ordered placements: the two serial orders on the first
line, the two assignments to opposite lines, and the two serial orders
on the second line. Each has four proper forests. The six censuses
examine \(6(2^9-1)=3066\) nonempty edge subsets, keeping actual
scalar, matter-fermion, gaugino and vector lines.

Together with the [two-gauge insertion calculation](q3_source_selfenergy.md)
and [two-matter insertion calculation](q3_matter_source_selfenergy.md),
these are all twelve assignments of two original one-loop gauge or
matter self-energies to the two source gaugino lines, with forty-eight
proper forests. Other three-loop topologies and finite bulk/source
restoring insertions still enter the full \(Q_3\).

## Original propagators and all four forests

The gauge self-energy is proportional to
\((1-\epsilon)C_d\slashed k\), while the matter self-energy is
proportional to \(C_d\bar{\slashed k}\), with their respective
original colour factors. Their full amplitudes and original Majorana
derivations are given in the two linked packets.

The exact identity

\[
\left(-i\frac{\slashed k C_d^{-1}}{k^2}\right)
(-iC_d\slashed k)
\left(-i\frac{\slashed k C_d^{-1}}{k^2}\right)
=-i\frac{\slashed k C_d^{-1}}{k^2}
\]

makes either serial order have the one-matter sewn numerator. Its
colour order is retained. With the matter insertion on the first
source line, the outer numerator is

\[
k_Nk_P\begin{cases}
2\bar k^2/k^2-1,&N\text{ barred},\\
2\bar k^2/k^2,&N\text{ hatted}.
\end{cases}
\]

The original denominator is \((k^2)^2(k-p)^2\). The four forest
weights multiplying this tensor integral, with their inner loop factors
removed from the overall \((16\pi^2)^{-3}\), are

\[
\begin{aligned}
\text{both counterterms}:\quad&\frac1{\epsilon^2},\\
\text{gauge counterterm}:\quad&
-\frac1\epsilon e^{\gamma_{\mathrm E}\epsilon}
\left(\frac{\mu^2}{k^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)},\\
\text{matter counterterm}:\quad&
-\frac{1-\epsilon}{\epsilon}e^{\gamma_{\mathrm E}\epsilon}
\left(\frac{\mu^2}{k^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)},\\
\text{unsubtracted graph}:\quad&
(1-\epsilon)e^{2\gamma_{\mathrm E}\epsilon}
\left(\frac{\mu^2}{k^2}\right)^{2\epsilon}
\frac{\Gamma(\epsilon)^2\Gamma(1-\epsilon)^4}{\Gamma(2-2\epsilon)^2}.
\end{aligned}
\]

The two single-counterterm forests are different. Replacing them by
twice the gauge-counterterm term changes the simple pole; this error
is retained as a negative control. Their genuine sum has coefficient
\(-(2-\epsilon)/\epsilon\) multiplying the original matter bubble.

The full continued outer integrals are the explicitly evaluated
\(m=0,1\) Gamma-function moments in the two-matter packet. After
the exact meromorphic tensor reduction of each original self-energy,
the displayed scalar-bubble/outer representations have the common
convergence interval \(0<\epsilon<1/3\). This is not a claim
of absolute convergence for the unsplit fermion numerators.
There is no infrared pole at \(\epsilon=0\), including at the
zero-source-momentum endpoint. No auxiliary infrared mass is introduced.

## Original ordered colour and open spinors

For a matter insertion on the first source line, the three colour
factors are

\[
\begin{aligned}
\text{first line, gauge then matter}:\quad&
\sum_{U,V,x,a,b,i,j}F_{Aab}F_{Uab}
(\rho_U)^i{}_j(\rho_V)^j{}_i F_{VCx}F_{BDx},\\
\text{first line, matter then gauge}:\quad&
\sum_{U,V,x,a,b,i,j}(\rho_A)^i{}_j(\rho_U)^j{}_i
F_{Uab}F_{Vab}F_{VCx}F_{BDx},\\
\text{matter on first, gauge on second}:\quad&
\sum_{U,V,x,a,b,i,j}(\rho_A)^i{}_j(\rho_U)^j{}_i
F_{Bab}F_{Vab}F_{UCx}F_{VDx}.
\end{aligned}
\]

For a matter insertion on the second source line, they are

\[
\begin{aligned}
\text{gauge on first, matter on second}:\quad&
\sum_{U,V,x,a,b,i,j}F_{Aab}F_{Uab}
(\rho_B)^i{}_j(\rho_V)^j{}_i F_{UCx}F_{VDx},\\
\text{second line, gauge then matter}:\quad&
\sum_{U,V,x,a,b,i,j}F_{Bab}F_{Uab}
(\rho_U)^i{}_j(\rho_V)^j{}_i F_{ACx}F_{VDx},\\
\text{second line, matter then gauge}:\quad&
\sum_{U,V,x,a,b,i,j}(\rho_B)^i{}_j(\rho_U)^j{}_i
F_{Uab}F_{Vab}F_{ACx}F_{VDx}.
\end{aligned}
\]

Each contracts the original open tensor

\[
\sum_M[e_{\bar\lambda_{\dot a}}^T\gamma_N\gamma_M]_c
       [e_{\bar\lambda_{\dot b}}^T\gamma_P\gamma_M]_d.
\]

The direct external ordering has coefficient \(+1\). Exchange
\((C,c)\) and \((D,d)\), including their positions in the original
colour factors, and subtract for the crossed ordering. These signs are
the literal sixteen original outer contractions. No representation
trace is replaced by a quadratic Casimir.

## Complete poles and finite terms

All six placements have metric poles

\[
\bar g_{NP}\left[
\frac1{12\epsilon^3}+\frac1{18\epsilon^2}-\frac{23}{216\epsilon}
\right]
+\hat g_{NP}\left[
\frac1{9\epsilon^3}+\frac1{27\epsilon^2}-\frac{25}{162\epsilon}
\right].
\]

Every momentum-tensor pole cancels. No pole contains
\(\bar p^2/p^2\) or \(\log(p^2/\mu^2)\). The overall source
counterterm has not yet been subtracted in this displayed pole.

The following are all finite coefficients for a matter insertion on
the first line. Each multiplies its named tensor, its original colour
factor, the open spinor rows, and \(g^6/(16\pi^2)^3\). For a
matter insertion on the second line exchange \(N,P\). The zeta
constant is \(\zeta(3)=\sum_{j=1}^{\infty}j^{-3}\).

### Coefficient of \(\bar g_{NP}\)

\[
\begin{aligned}
- \frac{\left(\log\frac{p^2}{\mu^2}\right)^{3}}{12} + \frac{5 \left(\log\frac{p^2}{\mu^2}\right)^{2}}{12} - \frac{49 \log\frac{p^2}{\mu^2}}{36} + \frac{\zeta\left(3\right)}{6} + \frac{1595}{1296}\\
+\frac{\bar p^2}{p^2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{12} - \frac{5 \log\frac{p^2}{\mu^2}}{36} + \frac{37}{216}\right]
\end{aligned}
\]

### Coefficient of \(\hat g_{NP}\)

\[
\begin{aligned}
- \frac{\left(\log\frac{p^2}{\mu^2}\right)^{3}}{9} + \frac{11 \left(\log\frac{p^2}{\mu^2}\right)^{2}}{18} - \frac{103 \log\frac{p^2}{\mu^2}}{54} + \frac{2 \zeta\left(3\right)}{9} + \frac{439}{243}\\
+\frac{\bar p^2}{p^2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{12} - \frac{5 \log\frac{p^2}{\mu^2}}{36} + \frac{37}{216}\right]
\end{aligned}
\]

### Coefficient of \(\bar p_N\bar p_P/p^2\)

\[
\begin{aligned}
\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{6} - \frac{\log\frac{p^2}{\mu^2}}{9} + \frac{10}{27}\\
+\frac{\bar p^2}{p^2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{8 \log\frac{p^2}{\mu^2}}{9} + \frac{17}{27}\right]
\end{aligned}
\]

### Coefficient of \(\bar p_N\hat p_P/p^2\)

\[
\begin{aligned}
\frac{\log\frac{p^2}{\mu^2}}{6} + \frac{1}{36}\\
+\frac{\bar p^2}{p^2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{8 \log\frac{p^2}{\mu^2}}{9} + \frac{17}{27}\right]
\end{aligned}
\]

### Coefficient of \(\hat p_N\bar p_P/p^2\)

\[
\begin{aligned}
\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{2} - \frac{5 \log\frac{p^2}{\mu^2}}{6} + \frac{37}{36}\\
+\frac{\bar p^2}{p^2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{8 \log\frac{p^2}{\mu^2}}{9} + \frac{17}{27}\right]
\end{aligned}
\]

### Coefficient of \(\hat p_N\hat p_P/p^2\)

\[
\begin{aligned}
\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{5 \log\frac{p^2}{\mu^2}}{9} + \frac{37}{54}\\
+\frac{\bar p^2}{p^2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{8 \log\frac{p^2}{\mu^2}}{9} + \frac{17}{27}\right]
\end{aligned}
\]


The dimension \(-2\epsilon\) of a closed hatted metric inside
the full original source Clifford product supplies the finite identity
coefficient

\[
-2\left(-\frac{25}{162}\right)=\frac{25}{81}
\]

in that fixed open basis. This is solely the metric-generated finite
term. All displayed momentum tensors remain, with both output indices
open; it is not a physical supercharge coefficient.

## Reproduction

```bash
python stage30/q3_mixed_source_selfenergy.py --check
```

The exact certificate stores all six original species assignments,
twenty-four proper forests, the four separate scalar forest contributions
for every tensor, complete finite coefficients and local poles, and
the unequal-single-counterterm negative control.
