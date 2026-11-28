# Open-output review and a nonzero finite ordinary source tensor

Reviewer: root agent. This internal review found a concrete invalid
step in an exploratory two-loop source-variation proof. The corrected
calculation must retain the finite tensor below.

## 1. A terminal transpose zero is not an open-row zero

For the original commuting constant hatted spinor, the bilinears

\[
s_0^TC_{\widehat{\ }}\Gamma_Ms_0=0,\qquad
s_0^TC_{\widehat{\ }}\Gamma_{[MN]}s_0=0
\]

are exact. The corresponding rows
\(s_0^TC_{\widehat{\ }}\Gamma_M\) and
\(s_0^TC_{\widehat{\ }}\Gamma_{[MN]}\) are generally nonzero.
They must remain when their other endpoint is an original output
fermion or antifield. In particular, varying a hatted vector can
supply such an open row.

The independent full-matrix negative controls in
[open_tensor_matching_review.py](open_tensor_matching_review.py)
verify both nonzero rows while their terminal bilinears are zero.
Thus a path-rank census applying the terminal rule to every path
does not establish an open-output zero.

After the full original isotropic hatted integration, a contraction
internal to a single antisymmetric blade is zero. Two blades can
contract only at equal rank. Three blades have a different condition:
the numbers of cross-contractions are

\[
\frac{r_1+r_2-r_3}{2},\qquad
\frac{r_1+r_3-r_2}{2},\qquad
\frac{r_2+r_3-r_1}{2}.
\]

They must all be nonnegative integers. In particular, ranks
\((3,1,2)\) have six allowed metric pairings. A rank-three terminal
blade can therefore sew with two nonzero open blades of ranks one
and two. The independent exhaustive metric-pairing calculation
checks this negative control and 169 exact identities. It assumes
no external hatted vector in the final Gaussian contraction and
the original regular metric/Clifford basis; subgraphs with external
hatted momenta must retain those momenta.

## 2. Exact ordered triangle at opposite external momenta

Consider the actual ordinary source \(\bar\lambda^A_{\dot a}
\bar\lambda^B_{\dot b}\) with two external vector indices \(M,N\).
Before assigning its Majorana/colour weight, one ordered chain has
the full numerator and denominators

\[
\frac{\slashed k\gamma_M\slashed{k+p}\gamma_N
 \slashed{k+p+q}C_d^{-1}}
 {k^2(k+p)^2(k+p+q)^2}.
\tag{1}
\]

The original source dotted indices and the two vector indices are
retained. With \(M,N\) hatted, its rank-three source tensor is the
original, unassigned
\(s_0^TC_{\widehat{\ }}\Gamma_{[MNr]}s_0\).

The full Gaussian numerator follows directly from

\[
\begin{aligned}
\sum_R\gamma^R\gamma_M\slashed b\gamma_N\gamma_R
={}&(d-6)\gamma_M\slashed b\gamma_N\\
&+4(-b_M\gamma_N+g_{MN}\slashed b-b_N\gamma_M).
\end{aligned}
\tag{2}
\]

Here \(b\) is any full vector used to state this Clifford identity.
It is not a replacement for an original field. The independent
certificate checks every matrix entry of (2).

Set \(q=-p\), with \(p^2>0\), while keeping \(\hat p\) and both
vector indices. If \(x\) is the parameter of \((k+p)^2\), the three
constant numerator momenta are \(-xp,(1-x)p,-xp\). The other
simplex coordinate supplies the factor \(1-x\).

The scalar multiplying
\((C_4^{-1})_{\dot a\dot b}
(s_0^TC_{\widehat{\ }}\Gamma_{[MNr]}s_0)\hat p^r\)
is exactly

\[
\begin{aligned}
&\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\Gamma(\epsilon)
\Bigg[
(-1-\epsilon)
\frac{\Gamma(1-\epsilon)\Gamma(2-\epsilon)}
 {\Gamma(3-2\epsilon)}
\\
&\hspace{4cm}
+(3-2\epsilon)
\frac{\Gamma(2-\epsilon)^2}{\Gamma(4-2\epsilon)}
\Bigg]
\\
&\quad=
-\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
 {\Gamma(2-2\epsilon)}.
\end{aligned}
\tag{3}
\]

This is \(-\epsilon\) times the complete original scalar bubble,
with the plus-momentum routing in (1). Reversing that routing changes
the sign of this ordered kernel.

The pole in (3) is zero. Its finite coefficient is nonzero:

\[
-\frac{1}{16\pi^2}
(C_4^{-1})_{\dot a\dot b}
(s_0^TC_{\widehat{\ }}\Gamma_{[MNr]}s_0)\hat p^r.
\tag{4}
\]

The three separately calculated contributions are

\[
-\frac23-\frac16-\frac16=-1.
\tag{5}
\]

They arise, respectively, from the explicit dimension dependence of
the Gaussian numerator, the parameter logarithm and the cubic
constant numerator. Keeping only the first term would miss one
third of the finite kernel.

For example the exact positive-\(\epsilon\) coefficients of the
regular Gamma factor in (3), before its overall minus sign, are

| Power | Coefficient |
| ---: | --- |
| \(0\) | \(1\) |
| \(1\) | \(2-\log(p^2/\mu^2)\) |
| \(2\) | \(4-2\log(p^2/\mu^2)+\tfrac12\log^2(p^2/\mu^2)-\pi^2/12\) |
| \(3\) | \(8-4\log(p^2/\mu^2)+\log^2(p^2/\mu^2)-\tfrac16\log^3(p^2/\mu^2)-\pi^2/6+\tfrac{\pi^2}{12}\log(p^2/\mu^2)-7\zeta(3)/3\) |

These coefficients can multiply outer poles. They are not optional
once this finite ordinary source is sewn into a higher-loop graph.

## 3. What the calculation establishes

The independent [ordered-triangle certificate](ordered_triangle_review.py)
passes 65 checks. It derives (3), verifies the original dotted-source
matrix entries and keeps the full unrestricted Gaussian word before
the specialization. The complete original source amplitude must
also include its actual Majorana permutations and the two colour
orders; those are calculated in the accompanying original graph
packet.

Equation (3) is a nonzero original source subamplitude. It disproves
the proposed inference from a zero ordinary source pole to a zero
finite source graph. Its opposite-momentum specialization is not a
substitute for the unrestricted kernel in a two-loop sewing.
The overlapping proper poles and the complete finite kernel must be
combined before declaring a recovered two-loop charge coefficient.
