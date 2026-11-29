# Independent source-triangle tensor and forest review

The two source-triangle classes have different ultraviolet behaviour.
The holomorphic source triangle has zero strict proper counterterm and
zero overall source pole. The mixed source triangle has a nonzero proper
source counterterm and, after its insertion, the local overall pole
\(-1/(4\epsilon)\).

This review independently reproduces all **120** angular monomials,
all **four** exact Gamma quotients, and every pole and finite
coefficient of the original calculation. Both complete output tensors
and the full hatted external momentum remain.

## 1. Exact finite ordinary source coefficients

For scalar momentum zero and full fermion momentum \(p^2>0\), the
holomorphic-source-triangle output is

\[
\begin{aligned}
&\frac{\phi^k(0)}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{\ell ab}y_{icd}y_{acj}y_{bdk}
\frac{s_+\hat{\slashed p}\bar{\slashed p}\Psi^\ell(p)}{p^2}\\
&\qquad\times
\frac{12\zeta(3)-29+(12\zeta(3)-9)\hat p^2/p^2}{60}.
\end{aligned}
\tag{1}
\]

There are no pole coefficients. The mixed-source-triangle output,
after strict overall source subtraction, is

\[
\begin{aligned}
&\frac{\phi^k(0)\psi_+^\ell(p)}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{abj}y_{\ell ac}y_{ibd}y_{cdk}\\
&\quad\times\left[
\frac1{24}
+\frac{\hat p^2}{2p^2}\log\frac{p^2}{\mu^2}
+\frac{24\zeta(3)-73}{60}\frac{\hat p^2}{p^2}
+\frac{12\zeta(3)-9}{60}\frac{(\hat p^2)^2}{(p^2)^2}
\right].
\end{aligned}
\tag{2}
\]

The ordinary source row \(s_+\) and the original continued Majorana
field \(\Psi\) have the same meaning as in the primary source packet.
The source does not acquire an additional action-density factor
\(1/2\).

## 2. Independent proper-source sign and exact cograph

The mixed one-loop source contains two original Yukawa vertices,
one of them antiholomorphic. Its canonical chain factor is

\[
2^2\left(\frac12\right)^2(-i)^2(-1)=+1.
\tag{3}
\]

Its two barred slashes have the ultraviolet term

\[
\bar{\slashed k}\bar{\slashed\ell}
\longrightarrow-\bar k^2,\qquad
\left\langle-\bar k^2\right\rangle_{\rm angular}
=-\frac4{4-2\epsilon}k^2.
\tag{4}
\]

Thus the source pole is \(-1/\epsilon\) and its strict
counterterm is \(+1/\epsilon\). It is an insertion with one
fermionic source output, so a Majorana quadratic-action half is
inapplicable. For the holomorphic source, the two hatted slashes
instead give angular factor \(2\epsilon/(4-2\epsilon)\);
its strict pole is zero. Its finite original amplitude is retained.

After contracting the mixed source subgraph, the outer numerator is
the full \(\hat Q^2\). Its exact integral is

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}Q}{(2\pi)^{4-2\epsilon}}
\frac{\hat Q^2}{(Q^2)^2(Q+p)^2}\\
&=\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\left(\frac{\hat p^2}{p^2}-1\right)
\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
 {2(1-2\epsilon)\Gamma(1-2\epsilon)}.
\end{aligned}
\tag{5}
\]

The Gaussian metric term and the external-mean term have the same beta
integral:

\[
\begin{aligned}
&\left[
\frac{\hat p^2}{p^2}\Gamma(1+\epsilon)
-\epsilon\Gamma(\epsilon)\right]
\frac{\Gamma(2-\epsilon)\Gamma(1-\epsilon)}
     {\Gamma(3-2\epsilon)}
\\
&=\left(\frac{\hat p^2}{p^2}-1\right)
\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
 {2(1-2\epsilon)\Gamma(1-2\epsilon)}.
\end{aligned}
\tag{6}
\]

Multiplication by the calculated \(+1/\epsilon\) source
counterterm gives the complete proper cograph used in (2).

## 3. All poles and finite terms before overall subtraction

Every coefficient below carries the common original flavour tensor
and \((16\pi^2)^{-2}\). There are no second- or third-order poles.
For the mixed source:

\[
\begin{array}{c|c}
\text{contribution}&1/\epsilon\text{ coefficient}\\ \hline
\text{original bare graph}&
\displaystyle\frac{1-2\hat p^2/p^2}{4}\\
\text{strict proper-source cograph}&
\displaystyle\frac{\hat p^2/p^2-1}{2}\\
\text{sum before overall subtraction}&-\displaystyle\frac14\\
\text{overall strict source counterterm}&+\displaystyle\frac14
\end{array}
\tag{7}
\]

The corresponding finite bare coefficient is

\[
\begin{aligned}
&-\frac12\log\frac{p^2}{\mu^2}+\frac{25}{24}\\
&+\frac{\hat p^2}{p^2}\left[
\log\frac{p^2}{\mu^2}+\frac{24\zeta(3)-133}{60}\right]
+\frac{12\zeta(3)-9}{60}\frac{(\hat p^2)^2}{(p^2)^2}.
\end{aligned}
\tag{8}
\]

The finite proper-source cograph is

\[
-\frac12\left(\frac{\hat p^2}{p^2}-1\right)
\left(\log\frac{p^2}{\mu^2}-2\right).
\tag{9}
\]

Adding (8) and (9) gives (2). The overall strict counterterm adds
no independent finite source term. The cancellation of all hatted
ratios from the overall pole in (7) is checked exactly.

## 4. Independent angular calculation and scalar integration

The complete original fermion-chain momenta are
\(k,\ell,\ell-k-p,\ell-k-p\). On writing \(r=k-\ell\),
the five scalar denominator powers are

\[
(1,1,1,2,1)
\]

in the order \(k^2,(k+p)^2,r^2,(r+p)^2,(k-r)^2\).
The first original numerator has three hatted slashes and one barred
slash; its Clifford relation gives three metric terms with signs
\(+,-,+\). The remaining rank-three antisymmetric hatted word has
zero complete one-external-vector tensor integral. It is retained
until that tensor statement is used. The second numerator has two
barred slashes and a hatted square.

The review computes all tensor coefficients by explicit metric-index
contraction enumeration. Each barred/hatted index identification is
retained. Closed barred and hatted sums give \(4\) and
\(-2\epsilon\), respectively; mixed metric identifications vanish.
The three rank-four invariant coefficients are fixed by all three
metric contractions. This independently reproduces all sixty scalar
monomials in each family.

Each family contains one scalar integral with the central numerator
\((k-r)^2\). It is evaluated directly, independently of the primary
triangle recurrence, using

\[
(k-r)^2=k^2+r^2-2k\cdot r.
\]

The first two terms factor into scalar bubbles; the last factors into
two vector bubbles. For powers \(a,b\), the vector bubble is
\(-(2-\epsilon-a)/(4-2\epsilon-a-b)\) times \(p_M\)
and its scalar bubble. Restoring the original measure and momentum
scale, the required integral is exactly

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^{2\epsilon}
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{d^{4-2\epsilon}r}{(2\pi)^{4-2\epsilon}}\,
\frac{(k-r)^2}{k^2(k+p)^2r^2[(r+p)^2]^2}\\
&=\frac{e^{2\gamma_{\rm E}\epsilon}}{(16\pi^2)^2}
\left(\frac{\mu^2}{p^2}\right)^{2\epsilon}
\frac{1-\epsilon}{\epsilon^2(1-2\epsilon)^2}
\frac{\Gamma(1+\epsilon)^2\Gamma(1-\epsilon)^4}
     {\Gamma(1-2\epsilon)^2}.
\end{aligned}
\tag{10}
\]

All remaining scalar boundaries use the separate independent
Gaussian/beta-integral evaluator. The only all-positive scalar
master is the five-unit-propagator integral. The resulting four
exact Gamma quotients match the primary result coefficient by
coefficient. Independent polynomial division and Gamma-series
multiplication then reproduce (1), (2), and (7)--(9), including the
scale logarithms.

## 5. Finite bulk insertions and scope

The complete eighteen-class ordinary census contains exactly one
topology for each displayed flavour tensor, and each has only its
stated proper source triangle. A finite kinetic-restoring insertion
expands into a bulk-self-energy graph; no such graph has either
selected flavour tensor. This exclusion is checked against the
complete census.

The inherited gaugeless one-loop bulk normalization has no finite
Yukawa-restoring vertex, as established by the original cubic
species/chirality count in
[the bulk restoration calculation](../stage30/chiral_quartic.md).
The finite scalar-quartic vertex cannot make a one-particle-irreducible
graph with this bilinear source and these outputs: its absence of
fermion legs forces the source fermion to remain external and leaves
the source scalar edge as a bridge. No independent homogeneous finite
source change is introduced.

These are two complete ordinary source classes with their actual
strict source forests and overall strict subtraction. Their actual
classical partners, composed lower-source terms and physical-current
normalization are separate. No complete physical \(Q_2\) or
\(Q_3\) is inferred.

## Reproduction

    python stage31/chiral_source_triangle_review.py --check

The primary source/integral modules are never imported. The literal
192-graph original enumeration and complete spinor-row replays are
attributed to the primary certificate. This review independently
checks the tensor reduction, negative central numerator, four exact
Gamma products, source-forest signs, pole locality and finite terms.
