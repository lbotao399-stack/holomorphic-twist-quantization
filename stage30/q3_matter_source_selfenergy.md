# Three-loop ordinary source with two original matter self-energies

The source is \(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\),
with outputs \(\Lambda^C_c(p),\Lambda^D_d(-p)\). Its total momentum
is zero. The full continued momentum satisfies \(p^2>0\); its hatted
part and both Majorana output indices remain open. All couplings in
this packet are gauge couplings. Matter masses and superpotential
couplings are zero in the evaluated amplitudes.

Insert two original matter-loop self-energies on the two source-adjacent
gaugino lines. The placements are \((2,0),(1,1),(0,2)\). This note
evaluates every tensor coefficient and every proper ultraviolet forest
of these three families through the finite term, in units
\(g^6/(16\pi^2)^3\). It does not assert that these are all three-loop
graphs with two matter traces. Finite restoring insertions, other source
graphs, action-breaking graphs and the physical current must still be
included to recover the full \(Q_3\).

## Original matter loop and exact Majorana sewing

The holomorphic and antiholomorphic original gauge-Yukawa vertices,
their two Majorana attachments, the scalar propagator and the first
moment of the massless bubble give

\[
\boxed{
\begin{aligned}
\Gamma^{(1),\mathrm{matter}}_{\Lambda^A\Lambda^B}(p,-p)
={}&-\frac{ig^2}{16\pi^2}
\sum_{i,j}(\rho_A)^i{}_j(\rho_B)^j{}_i\,
C_d\bar{\slashed p}\,
e^{\gamma_{\mathrm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}.
\end{aligned}}
\]

The flavour factors of the two orientations agree by exchanging the
two summed matter indices. The original chiral matrices give
\(\bar{\slashed p}\), using the BMHV anticommutation with barred
gamma matrices and commutation with hatted gamma matrices. The hatted
slash coefficient is exactly zero. This differs from the original gauge
self-energy, which contains \((1-\epsilon)\slashed p\).

The strict inner counterterm is consequently

\[
+\frac{ig^2}{16\pi^2\epsilon}
\sum_{i,j}(\rho_A)^i{}_j(\rho_B)^j{}_i\,C_d\bar{\slashed p}.
\]

With the original propagator \(-i\slashed k C_d^{-1}/k^2\), one
matter self-energy gives, after its displayed scalar bubble and flavour
factor have been removed,

\[
-\frac{i}{k^2}
\left[
\left(2\frac{\bar k^2}{k^2}-1\right)\bar{\slashed k}
+2\frac{\bar k^2}{k^2}\hat{\slashed k}
\right]C_d^{-1}.
\]

Two consecutive matter self-energies give

\[
-\frac{i}{k^2}
\left[
\left(4\frac{(\bar k^2)^2}{(k^2)^2}-3\frac{\bar k^2}{k^2}\right)
 \bar{\slashed k}
+\left(4\frac{(\bar k^2)^2}{(k^2)^2}-\frac{\bar k^2}{k^2}\right)
 \hat{\slashed k}
\right]C_d^{-1}.
\]

These follow from \(\slashed k^2=-k^2\) and

\[
\slashed k\bar{\slashed k}\slashed k
=k^2\bar{\slashed k}-2\bar k^2\slashed k.
\]

The executable independently replays the two literal matter-loop
attachments and both sewn propagators on complete one- and three-hat
Clifford matrices, with independent symbolic momentum components. A
negative control replaces the matter self-energy by a full slash and
fails. No external spinor row is contracted away.

## Complete proper forests and original colour

Each placement has nine internal edges. The full audit examines all
\(2^9-1=511\) nonempty edge subsets, retaining original matter
fermion, scalar, gaugino and vector species. The only proper divergent
one-particle-irreducible subgraphs are the two original matter bubbles.
There are four proper forests per placement, including the empty
forest, hence twelve in total.

Every replacement by its strict counterterm has the same barred
self-energy numerator. With \(r=0,1,2\) bubbles left uncontracted,
the scalar multiplier is

\[
\binom2r\frac{(-1)^{2-r}}{\epsilon^{2-r}}
e^{(r+1)\gamma_{\mathrm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^{(r+1)\epsilon}
\left[\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
{\Gamma(2-2\epsilon)}\right]^r.
\]

The complete ordered colour factors for the three placements are

\[
\begin{aligned}
(2,0):\quad&
\sum_{U,V,x,i,j,k,l}
(\rho_A)^i{}_j(\rho_U)^j{}_i
(\rho_U)^k{}_l(\rho_V)^l{}_k F_{VCx}F_{BDx},\\
(1,1):\quad&
\sum_{U,V,x,i,j,k,l}
(\rho_A)^i{}_j(\rho_U)^j{}_i
(\rho_B)^k{}_l(\rho_V)^l{}_k F_{UCx}F_{VDx},\\
(0,2):\quad&
\sum_{U,V,x,i,j,k,l}
(\rho_B)^i{}_j(\rho_U)^j{}_i
(\rho_U)^k{}_l(\rho_V)^l{}_k F_{ACx}F_{VDx}.
\end{aligned}
\]

Each multiplies its own tensor coefficient; the three tensors are not
equal. The original source spinor rows are

\[
\sum_M
[e_{\bar\lambda_{\dot a}}^T\gamma_N\gamma_M]_c
[e_{\bar\lambda_{\dot b}}^T\gamma_P\gamma_M]_d.
\]

The sixteen original outer attachments give the direct ordering with
coefficient \(+1\), and the ordering obtained by exchanging
\((C,c)\) with \((D,d)\) with coefficient \(-1\). Their original
Grassmann permutations are included in the certificate. There is no
additional factorial for ordered insertions along one propagator.

## Exact continued outer integral

The required integrals have numerators
\(k_Nk_P(\bar k^2)^m\), with \(m=0,1,2\), and denominators
\((k^2)^{2+m+r\epsilon}(k-p)^2\). Shift
\(k=\ell+(1-x)p\). For a Gaussian with variance \(1/(2u)\),
the coefficients of \((\bar p^2)^l(1-x)^{2l}\) in the metric
part, after extracting \((2u)^{-m-1+l}\), are:

| \(m\) | Barred metric, \(l=0,\ldots,m\) | Hatted metric, \(l=0,\ldots,m\) |
|---|---|---|
| 0 | 1 | 1 |
| 1 | 6, 1 | 4, 1 |
| 2 | 48, 16, 1 | 24, 12, 1 |

For the momentum part, first extract
\((1-x)^2p_Np_P(2u)^{-m+l}\). The corresponding coefficients are:

| \(m\) | Both indices barred | One barred, one hatted | Both indices hatted |
|---|---|---|---|
| 0 | 1 | 1 | 1 |
| 1 | 8, 1 | 6, 1 | 4, 1 |
| 2 | 80, 20, 1 | 48, 16, 1 | 24, 12, 1 |

Every entry follows independently by differentiating the four-dimensional
barred Gaussian generating function. The remaining radial and Feynman
parameter integrations give, for each metric-table entry, that entry
times

\[
\frac1{2^{m+1-l}}
\left(\frac{\bar p^2}{p^2}\right)^l
\frac{\Gamma(l+(r+1)\epsilon)
      \Gamma(m-l+2-\epsilon)\Gamma(l+1-(r+1)\epsilon)}
     {\Gamma(m+2+r\epsilon)\Gamma(m+3-(r+2)\epsilon)}.
\]

For each momentum-table entry, multiplying \(p_Np_P/p^2\), the
factor is

\[
\frac1{2^{m-l}}
\left(\frac{\bar p^2}{p^2}\right)^l
\frac{\Gamma(l+1+(r+1)\epsilon)
      \Gamma(m-l+1-\epsilon)\Gamma(l+2-(r+1)\epsilon)}
     {\Gamma(m+2+r\epsilon)\Gamma(m+3-(r+2)\epsilon)}.
\]

Multiply these by the displayed complete forest multiplier and sum
\(r=0,1,2\). The sewn propagators fix the following linear weights
on the integrals with \(m=0,1,2\):

| Placement and numerator indices | Weight at \(m=0\) | Weight at \(m=1\) | Weight at \(m=2\) |
|---|---:|---:|---:|
| \((2,0)\), first index barred | 0 | −3 | 4 |
| \((2,0)\), first index hatted | 0 | −1 | 4 |
| \((1,1)\), both indices barred | 1 | −4 | 4 |
| \((1,1)\), one index barred | 0 | −2 | 4 |
| \((1,1)\), both indices hatted | 0 | 0 | 4 |
| \((0,2)\), second index barred | 0 | −3 | 4 |
| \((0,2)\), second index hatted | 0 | −1 | 4 |

This is a finite Gamma-function evaluation of each actual proper forest.
After the exact tensor reduction of each original self-energy, every
displayed scalar-bubble/outer representation has the common convergence
interval \(0<\epsilon<1/3\), including the simultaneous
small-momentum endpoint created by the zero-total-momentum source.
The original tensor subintegrals are first defined meromorphically;
this interval is not asserted to give absolute convergence of each
unsplit fermion numerator. There is no infrared pole at
\(\epsilon=0\), and no auxiliary infrared mass is introduced.
The following results give its full Laurent coefficients through degree
zero. The only special constant is \(\zeta(3)=\sum_{j=1}^\infty j^{-3}\).

## Complete poles

| Placement | Tensor | Complete pole |
|---|---|---|
| \((2,0),(0,2)\) | \(\bar g_{NP}\) | \(1/(12\epsilon^3)+5/(72\epsilon^2)-11/(108\epsilon)\) |
| \((2,0),(0,2)\) | \(\hat g_{NP}\) | \(1/(9\epsilon^3)+5/(216\epsilon^2)-367/(2592\epsilon)\) |
| \((1,1)\) | \(\bar g_{NP}\) | \(1/(12\epsilon^3)+1/(24\epsilon^2)-7/(72\epsilon)\) |
| \((1,1)\) | \(\hat g_{NP}\) | \(1/(6\epsilon^3)+1/(72\epsilon^2)-185/(864\epsilon)\) |
| Every placement | Every \(p_Np_P/p^2\) block | 0 |

All poles involving \(\bar p^2/p^2\) or \(\log(p^2/\mu^2)\)
cancel. This check uses all forests, including both single-counterterm
placements. The overall source pole has not yet been subtracted in
this table.

## Complete finite coefficients

Each coefficient below multiplies its named tensor, its displayed
placement's original colour factor and source spinor rows, and
\(g^6/(16\pi^2)^3\). In the \((0,2)\) placement, exchange
\(N\) and \(P\) in the \((2,0)\) formulas. In the \((1,1)\)
placement, the two mixed momentum coefficients are equal. The original
ordered colour factors are still those of their own placements.

### Placement \(2,0\), coefficient of \(\bar g_{NP}\)

\[
\begin{aligned}
- \frac{\left(\log\frac{p^2}{\mu^2}\right)^{3}}{12} + \frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{2} - \frac{65 \log\frac{p^2}{\mu^2}}{36} + \frac{\zeta\left(3\right)}{6} + \frac{10525}{5184}\\
+\left(\frac{\bar p^2}{p^2}\right)^{1}\left[\frac{7 \left(\log\frac{p^2}{\mu^2}\right)^{2}}{72} - \frac{2 \log\frac{p^2}{\mu^2}}{9} + \frac{415}{1296}\right]\\
+\left(\frac{\bar p^2}{p^2}\right)^{2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{36} - \frac{7 \log\frac{p^2}{\mu^2}}{72} + \frac{259}{2592}\right]
\end{aligned}
\]

### Placement \(2,0\), coefficient of \(\hat g_{NP}\)

\[
\begin{aligned}
- \frac{\left(\log\frac{p^2}{\mu^2}\right)^{3}}{9} + \frac{53 \left(\log\frac{p^2}{\mu^2}\right)^{2}}{72} - \frac{1115 \log\frac{p^2}{\mu^2}}{432} + \frac{2 \zeta\left(3\right)}{9} + \frac{94205}{31104}\\
+\left(\frac{\bar p^2}{p^2}\right)^{1}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{8} - \frac{11 \log\frac{p^2}{\mu^2}}{36} + \frac{5}{12}\right]\\
+\left(\frac{\bar p^2}{p^2}\right)^{2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{36} - \frac{7 \log\frac{p^2}{\mu^2}}{72} + \frac{259}{2592}\right]
\end{aligned}
\]

### Placement \(2,0\), coefficient of \(\bar p_N\bar p_P/p^2\)

\[
\begin{aligned}
\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{9} - \frac{\log\frac{p^2}{\mu^2}}{9} + \frac{107}{324}\\
+\left(\frac{\bar p^2}{p^2}\right)^{1}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{18} - \frac{\log\frac{p^2}{\mu^2}}{9} + \frac{89}{648}\right]\\
+\left(\frac{\bar p^2}{p^2}\right)^{2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{23 \log\frac{p^2}{\mu^2}}{18} + \frac{277}{216}\right]
\end{aligned}
\]

### Placement \(2,0\), coefficient of \(\bar p_N\hat p_P/p^2\)

\[
\begin{aligned}
- \frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{12} + \frac{\log\frac{p^2}{\mu^2}}{3} - \frac{67}{216}\\
+\left(\frac{\bar p^2}{p^2}\right)^{1}\left[- \frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{18} + \frac{5 \log\frac{p^2}{\mu^2}}{18} - \frac{85}{324}\right]\\
+\left(\frac{\bar p^2}{p^2}\right)^{2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{23 \log\frac{p^2}{\mu^2}}{18} + \frac{277}{216}\right]
\end{aligned}
\]

### Placement \(2,0\), coefficient of \(\hat p_N\bar p_P/p^2\)

\[
\begin{aligned}
\frac{5 \left(\log\frac{p^2}{\mu^2}\right)^{2}}{12} - \log\frac{p^2}{\mu^2} + \frac{299}{216}\\
+\left(\frac{\bar p^2}{p^2}\right)^{1}\left[\frac{5 \left(\log\frac{p^2}{\mu^2}\right)^{2}}{18} - \frac{17 \log\frac{p^2}{\mu^2}}{18} + \frac{317}{324}\right]\\
+\left(\frac{\bar p^2}{p^2}\right)^{2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{23 \log\frac{p^2}{\mu^2}}{18} + \frac{277}{216}\right]
\end{aligned}
\]

### Placement \(2,0\), coefficient of \(\hat p_N\hat p_P/p^2\)

\[
\begin{aligned}
\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{6} - \frac{7 \log\frac{p^2}{\mu^2}}{18} + \frac{119}{216}\\
+\left(\frac{\bar p^2}{p^2}\right)^{1}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{6} - \frac{5 \log\frac{p^2}{\mu^2}}{9} + \frac{125}{216}\right]\\
+\left(\frac{\bar p^2}{p^2}\right)^{2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{23 \log\frac{p^2}{\mu^2}}{18} + \frac{277}{216}\right]
\end{aligned}
\]

### Placement \(1,1\), coefficient of \(\bar g_{NP}\)

\[
\begin{aligned}
- \frac{\left(\log\frac{p^2}{\mu^2}\right)^{3}}{12} + \frac{13 \left(\log\frac{p^2}{\mu^2}\right)^{2}}{24} - \frac{23 \log\frac{p^2}{\mu^2}}{12} + \frac{\zeta\left(3\right)}{6} + \frac{3815}{1728}\\
+\left(\frac{\bar p^2}{p^2}\right)^{1}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{18} - \frac{\log\frac{p^2}{\mu^2}}{9} + \frac{29}{162}\right]\\
+\left(\frac{\bar p^2}{p^2}\right)^{2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{36} - \frac{7 \log\frac{p^2}{\mu^2}}{72} + \frac{259}{2592}\right]
\end{aligned}
\]

### Placement \(1,1\), coefficient of \(\hat g_{NP}\)

\[
\begin{aligned}
- \frac{\left(\log\frac{p^2}{\mu^2}\right)^{3}}{6} + \frac{9 \left(\log\frac{p^2}{\mu^2}\right)^{2}}{8} - \frac{565 \log\frac{p^2}{\mu^2}}{144} + \frac{\zeta\left(3\right)}{3} + \frac{48103}{10368}\\
+\left(\frac{\bar p^2}{p^2}\right)^{1}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{6} - \frac{5 \log\frac{p^2}{\mu^2}}{12} + \frac{241}{432}\right]\\
+\left(\frac{\bar p^2}{p^2}\right)^{2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{36} - \frac{7 \log\frac{p^2}{\mu^2}}{72} + \frac{259}{2592}\right]
\end{aligned}
\]

### Placement \(1,1\), coefficient of \(\bar p_N\bar p_P/p^2\)

\[
\begin{aligned}
\frac{5 \left(\log\frac{p^2}{\mu^2}\right)^{2}}{18} - \frac{13 \log\frac{p^2}{\mu^2}}{18} + \frac{77}{81}\\
+\left(\frac{\bar p^2}{p^2}\right)^{1}\left[- \frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{9} + \frac{\log\frac{p^2}{\mu^2}}{2} - \frac{313}{648}\right]\\
+\left(\frac{\bar p^2}{p^2}\right)^{2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{23 \log\frac{p^2}{\mu^2}}{18} + \frac{277}{216}\right]
\end{aligned}
\]

### Placement \(1,1\), coefficient of \(\bar p_N\hat p_P/p^2\)

\[
\begin{aligned}
\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{6} - \frac{\log\frac{p^2}{\mu^2}}{3} + \frac{29}{54}\\
+\left(\frac{\bar p^2}{p^2}\right)^{1}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{9} - \frac{\log\frac{p^2}{\mu^2}}{3} + \frac{29}{81}\right]\\
+\left(\frac{\bar p^2}{p^2}\right)^{2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{23 \log\frac{p^2}{\mu^2}}{18} + \frac{277}{216}\right]
\end{aligned}
\]

### Placement \(1,1\), coefficient of \(\hat p_N\hat p_P/p^2\)

\[
\begin{aligned}
\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{5 \log\frac{p^2}{\mu^2}}{6} + \frac{241}{216}\\
+\left(\frac{\bar p^2}{p^2}\right)^{1}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{7 \log\frac{p^2}{\mu^2}}{6} + \frac{259}{216}\right]\\
+\left(\frac{\bar p^2}{p^2}\right)^{2}\left[\frac{\left(\log\frac{p^2}{\mu^2}\right)^{2}}{3} - \frac{23 \log\frac{p^2}{\mu^2}}{18} + \frac{277}{216}\right]
\end{aligned}
\]


## Metric factor in the open hatted source algebra

The closed hatted metric in the final original Clifford product has
dimension \(-2\epsilon\). Its multiplication of the hatted-metric
pole produces the following finite identity coefficient in that fixed
open source basis:

\[
(2,0),(0,2):\quad
-2\left(-\frac{367}{2592}\right)=\frac{367}{1296},
\qquad
(1,1):\quad
-2\left(-\frac{185}{864}\right)=\frac{185}{432}.
\]

These are only the finite identity contributions generated by this
metric dimension factor. The full finite momentum tensors above remain.
Neither the metric factor nor the kinematic choice closes the two
Majorana outputs, and these constants are not the complete \(Q_3\).

## Reproduction

```bash
python stage30/q3_matter_source_selfenergy.py --check
```

The certificate contains all 1,533 edge-subset checks, the twelve proper
forests, original Majorana and fully symbolic momentum replays, eighteen
independent Gaussian moments, sixty locality/exchange checks, every
forest's Laurent coefficients, and all eighteen complete tensor-block
results. The four-dimensional barred and continued hatted components
are kept distinct throughout the original calculation.
