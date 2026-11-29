# Same-chirality scalar insertion in the original two-loop chiral source

The ordinary source is the original
\(\bar\phi_i(\psi_+^j+i\sqrt2\,\bar F^{\ddagger j})\).
This packet evaluates its complete same-chirality scalar self-energy
insertion at outputs \(\phi^k(0),\Psi^\ell_\alpha(p)\), with
\(p^2=\bar p^2+\hat p^2>0\). The original output spinor index
\(\alpha\) stays open. The theory is massless and the gauge coupling is
zero in this coefficient.

After the actual strict proper subtraction and the already fixed finite
quadratic restoration, the finite vertex is

\[
\boxed{
\frac{\displaystyle\sum_{a,b,c,d}
 \bar y^{\ell ab}y_{icd}y_{acd}y_{bjk}}{(16\pi^2)^2}
\left[
 \frac1{36}\left(1-\frac{\hat p^2}{p^2}\right)
        \log\frac{p^2}{\mu^2}
 +\frac{\hat p^2}{24p^2}-\frac1{72}
\right]
\frac{\bigl[s_0^TC_{\widehat{\ }}
       (\hat p_M\Gamma^M)(\bar p_\mu\gamma^\mu)\bigr]_\alpha}
     {p^2}.
}
\tag{1}
\]

Here \(s_0^TC_{\widehat{\ }}\) is the same original plus-source row
used in `stage30/chiral_two_loop_source.md`; \(\Gamma^M\) and
\(\gamma^\mu\) are its hatted and barred Clifford generators.
Equation (1) is a nonzero full continued kernel. Its complete spinor word
vanishes when the external hatted momentum is zero. That special
kinematic value does not remove (1) from a higher-loop insertion.
There is no overall source pole after the proper subtraction.

## 1. Original contractions and the actual inner subgraph

The source has three original holomorphic Yukawa vertices and one
original antiholomorphic Yukawa vertex. Its canonical graph is class 7
of the sorted sixteen-class four-Yukawa pool in Stage 30. It has
48 original labelled Majorana contractions. The scalar-output vertex
lies between the two outer fermion propagators. The antiholomorphic
vertex supplies the open fermion output. The two remaining holomorphic
vertices form the closed two-fermion scalar self-energy.

Route both outer fermions with \(-k\), both scalar segments with
\(k+p\), and the two inner fermions with
\(\ell,k+p-\ell\). The denominator is

\[
(k^2)^2\bigl[(k+p)^2\bigr]^2\ell^2(k+p-\ell)^2.
\tag{2}
\]

The exact sum of all original contractions, including \(1/3!\),
the four Yukawa halves, the antiholomorphic minus and the Majorana
ordering signs, has numerator

\[
\hat\ell\cdot\widehat{k+p-\ell}\;
\bigl[s_0^TC_{\widehat{\ }}
      (\hat k_M\Gamma^M)(\bar k_\mu\gamma^\mu)\bigr]_\alpha.
\tag{3}
\]

The executable contracts the original slots for all 48 graphs in each
of four tests: one and three hatted Clifford directions, each with two
independent constant source states. Every entry of the open output row
is compared. Only the genuine closed Majorana loop is normalized to
\(\operatorname{Tr}1=4\). The continued dependence on \(-2\epsilon\)
is derived from Gaussian integration, independently of these tests.

Each original graph has exactly one proper ultraviolet candidate: the
complete holomorphic-holomorphic scalar self-energy, with external
species \(\phi,\phi\) and superficial degree two. There is no proper
source triangle in this class. Its two proper forests are the empty
forest and this scalar self-energy.

The original one-loop inner amplitude, its strict counterterm, and its
fixed finite restoring insertion, with \(q=k+p\), are respectively

\[
\begin{aligned}
&\sum_{c,d}y_{icd}y_{acd}
 \frac{-\epsilon q^2+(1-\epsilon)\hat q^2}{2(3-2\epsilon)}
 \frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
 \left(\frac{\mu^2}{q^2}\right)^\epsilon
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)},\\
&-\frac{\sum_{c,d}y_{icd}y_{acd}}{16\pi^2}
       \frac{\hat q^2}{6\epsilon},\\
&+\frac{\sum_{c,d}y_{icd}y_{acd}}{96\pi^2}
       (q^2-\hat q^2).
\end{aligned}
\tag{4}
\]

The same-chirality quadratic density has half its displayed second
functional derivative. Consequently the last line of (4) follows from
the \(1/12\) same-chirality density coefficient already fixed in
[the one-loop superpotential restoration](../stage30/q3_massive_superpotential.md), without adding another normalization.

## 2. Full mixed hatted/barred tensor integration

For the first numerator in (4), the two exact outer ratios are

\[
\begin{aligned}
&\frac{\displaystyle\int d^{4-2\epsilon}k\,
 \frac{\hat k_M\bar k_\mu}{(k^2)^2[(k+p)^2]^{1+\epsilon}}}
 {\displaystyle\int d^{4-2\epsilon}k\,
 \frac1{k^2[(k+p)^2]^{1+\epsilon}}}
 =\frac{\hat p_M\bar p_\mu}{p^2}
   \frac{2\epsilon(1-\epsilon)}{2-3\epsilon},\\
&\frac{\displaystyle\int d^{4-2\epsilon}k\,
 \frac{\hat k_M\bar k_\mu\widehat{(k+p)}^{\,2}}
      {(k^2)^2[(k+p)^2]^{2+\epsilon}}}
 {\displaystyle\int d^{4-2\epsilon}k\,
 \frac1{k^2[(k+p)^2]^{1+\epsilon}}}
 =\frac{\hat p_M\bar p_\mu}{p^2}
   \frac{2\epsilon\left[-1+\epsilon^2
           +(1-4\epsilon^2)\hat p^2/p^2\right]}
        {3(1+\epsilon)(2-3\epsilon)}.
\end{aligned}
\tag{5}
\]

The corresponding strict and finite cograph ratios are

\[
\begin{aligned}
&\frac{\displaystyle\int d^{4-2\epsilon}k\,
 \frac{\hat k_M\bar k_\mu}{(k^2)^2(k+p)^2}}
 {\displaystyle\int d^{4-2\epsilon}k\,
 \frac1{k^2(k+p)^2}}
 =\frac{\hat p_M\bar p_\mu}{p^2}\frac\epsilon2,\\
&\frac{\displaystyle\int d^{4-2\epsilon}k\,
 \frac{\hat k_M\bar k_\mu\widehat{(k+p)}^{\,2}}
      {(k^2)^2[(k+p)^2]^2}}
 {\displaystyle\int d^{4-2\epsilon}k\,
 \frac1{k^2(k+p)^2}}
 =\frac{\hat p_M\bar p_\mu}{p^2}
   \frac{\epsilon\left[-1-\epsilon+\epsilon^2
             +(1-\epsilon^2)\hat p^2/p^2\right]}
        {2(3-2\epsilon)}.
\end{aligned}
\tag{6}
\]

To derive the rank-four ratios, shift \(k=\ell-xp\) in the
Feynman-parameter integral. If the Gaussian covariance of any one
component of \(\ell\) is \(1/(2t)\), the full even average is

\[
\left\langle
 (\hat\ell_M-x\hat p_M)(\bar\ell_\mu-x\bar p_\mu)
 [\hat\ell+(1-x)\hat p]^2
\right\rangle
=\hat p_M\bar p_\mu
\left[
 \frac{-\epsilon x^2-x(1-x)}{t}
 +x^2(1-x)^2\hat p^2
\right].
\tag{7}
\]

The mixed term \(-x(1-x)/t\) comes from contracting the hatted
output with the linear term in the second hatted square. It remains
even though the barred-hatted metric itself is zero. The program
derives (5),(6) from unreduced Gamma/Beta integrals and separately checks
32 Gaussian moment identities over all barred/hatted output pairs.

## 3. Exact forest coefficients and Laurent expansion

Every term in this section multiplies

\[
\frac{\displaystyle\sum_{a,b,c,d}
 \bar y^{\ell ab}y_{icd}y_{acd}y_{bjk}}{(16\pi^2)^2}
\frac{\bigl[s_0^TC_{\widehat{\ }}
       (\hat p_M\Gamma^M)(\bar p_\mu\gamma^\mu)\bigr]_\alpha}{p^2}.
\tag{8}
\]

The original bare coefficient is exactly

\[
\frac{e^{2\gamma_{\rm E}\epsilon}
      (\mu^2/p^2)^{2\epsilon}
      \Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
     {\Gamma(1-3\epsilon)}
\frac{(1-\epsilon)(1+2\epsilon)
       \left[(1-2\epsilon)\hat p^2/p^2-(1+\epsilon)\right]}
 {6\epsilon(1-2\epsilon)(1-3\epsilon)(1+\epsilon)
             (3-2\epsilon)(2-3\epsilon)}.
\tag{9}
\]

The strict proper cograph coefficient is exactly

\[
\frac{e^{\gamma_{\rm E}\epsilon}
      (\mu^2/p^2)^\epsilon
      \Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(1-2\epsilon)}
\frac{1+\epsilon-\epsilon^2-(1-\epsilon^2)\hat p^2/p^2}
 {12\epsilon(1-2\epsilon)(3-2\epsilon)}.
\tag{10}
\]

The fixed finite restoring cograph coefficient is exactly

\[
\frac{e^{\gamma_{\rm E}\epsilon}
      (\mu^2/p^2)^\epsilon
      \Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(1-2\epsilon)}
\frac{4-\epsilon-\epsilon^2-(1-\epsilon^2)\hat p^2/p^2}
 {12(1-2\epsilon)(3-2\epsilon)}.
\tag{11}
\]

Their double poles vanish separately. Their simple-pole coefficients
and finite coefficients are

| Original term | Coefficient of \(1/\epsilon\) | Finite coefficient |
|---|---|---|
| Bare graph | \((\hat p^2/p^2-1)/36\) | \((1-\hat p^2/p^2)\log(p^2/\mu^2)/18+31\hat p^2/(216p^2)-49/216\) |
| Strict proper cograph | \((1-\hat p^2/p^2)/36\) | \((\hat p^2/p^2-1)\log(p^2/\mu^2)/36-2\hat p^2/(27p^2)+11/108\) |
| Fixed finite quadratic insertion | \(0\) | \((4-\hat p^2/p^2)/36\) |

The complete pole is zero. Adding the three finite entries gives (1).
Discarding the hatted term of the inner tensor before the outer
integration would instead give zero through finite order; the exact
program includes this incorrect calculation only as a negative control.

## 4. Infrared and ultraviolet domains

The unsplit inner scalar self-energy is quadratically ultraviolet
divergent near \(\epsilon=0\). Its tensor integral in (4) is evaluated
meromorphically at fixed nonzero \(q\), before outer integration. No
claim of absolute convergence of that unsplit bare double integral near
four dimensions is needed or made.

The full result of the inner integration scales as
\((q^2)^{1-\epsilon}\), with its full angular hatted dependence.
Both local insertions in (4) are quadratic in \(q\). Hence the radial
powers at the two outer soft points are respectively
\(1-2\epsilon\) and \(1-4\epsilon\) for the nested graph, and
\(1-2\epsilon\) for both cographs. The inner soft endpoints at fixed
nonzero \(q\) have radial power \(2-2\epsilon\).
The reduced tensor integral and cographs are infrared integrable in
\(0<\operatorname{Re}\epsilon<1/2\). Their source-pole cancellation
uses the full meromorphic subgraph, with no infrared pole assigned to a
source counterterm.

## 5. Exact eighteen-class coverage without double counting

The certificate regenerates both original ordinary source pools and
matches canonical flavour tensors to the preceding calculation files.
The class numbers below are zero-based indices in Stage 30's sorted
lists. The first pool has sixteen four-Yukawa classes; the second has
two classes with the auxiliary propagator retained.

| Pool and classes | Original contractions | Calculation represented in this audit |
|---|---:|---|
| Four-Yukawa 4 | 48 | Existing mixed scalar self-energy |
| Four-Yukawa 5, 6, 9, 15 | 384 | Existing four fermion-edge classes |
| Auxiliary 1 | 32 | Existing exact auxiliary-scalar tadpole zero |
| Four-Yukawa 1, 12 | 192 | Two new four-Yukawa primitives |
| Auxiliary 0 | 32 | New auxiliary primitive |
| Four-Yukawa 10, 11 | 192 | Two exact closed-triangle zeros |
| Four-Yukawa 7 | 48 | The full continued same-chirality scalar result (1) |
| Four-Yukawa 0, 13 | 192 | Proper-source triangle classes, separate calculation required |
| Four-Yukawa 2, 3, 8, 14 | 384 | Proper-bulk Yukawa vertex classes, separate calculation required |

Thus the specified packets cover twelve distinct topologies and 928
original contractions; the full census contains eighteen topologies
and 1504 contractions. The remaining six classes account for 576
contractions in this snapshot. The original mixed scalar graph and the
auxiliary tadpole share a flavour tensor but remain two distinct
topologies. None of the three primitives or the new same-chirality
graph is counted twice.

This is an audit of the named packets, not a statement that later
vertex-family packets are absent. It establishes one complete ordinary
source class at the stated momentum assignment. General scalar-output
momentum, actual physical-current matching, the remaining Ward
contributions and complete \(Q_2,Q_3\) require their own calculations.

```bash
python stage31/chiral_same_scalar_edge.py --check
```
