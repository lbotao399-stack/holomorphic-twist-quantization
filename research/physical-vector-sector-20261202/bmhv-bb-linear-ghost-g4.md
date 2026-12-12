# Linear rigid degree: two-vector ghost–antifield cancellation

This completes the primitive \(g^4t\) row with exterior
\(\theta(p),c(q),V(l),V(l')\) in the [same BMHV
representative](bmhv-bb-linear-ghost-g3.md). The coefficient has
zero derivative degree. Take zero exterior momenta only in the UV
Taylor coefficient, with nonexceptional off-shell momenta in the
unsubtracted amplitude. The higher Taylor remainder is UV-finite
and evanescent. In the formulas below ordinary vertex insertions
are collected by using the external vectors as a formal constant
letter \(V_\mu\). The gauge-fixing term is the **ordinary**
\((\partial\cdot V)^2/2\) from the pinned action, not background
gauge fixing. A positive auxiliary mass may be used after forming
the logarithmic jets: inserting it in propagators before the
algebra changes the jet identities by terms with an extra
inverse power of \(k^2\), which are UV-finite and evanescent.

## Vector-edge diagrams directly from the two-point insertions

Use \(f^{(1)}(r)=iL_\nu(r)V^\nu(r)\), \(L_\nu(r)=T_{\nu\mu}r_\mu\),
with \(T_{\nu\mu}=-T_{\mu\nu}\). Write
\(A_\mu=g\operatorname{ad}V_\mu\),
\(D_\mu=-ik_\mu+A_\mu\) on the source-side momentum \(-k\),
and
\(f_{\rm ext}=(g/2)T_{\nu\mu}[V_\mu,V_\nu]\).
Thus \(f_{\rm ext}\) is the nonlinear curvature of the constant
exterior letters. The linearized curvature on the internal
vector has two row factors \(r_0=-iL(k)\) and \(r_1=L(A)\).
The derivative at the ghost terminal \(F\) is the full \(-ik\).
The vector covariance has the following insertions:
\[
\begin{aligned}
 K_{\mu\nu}&=k^2\delta_{\mu\nu}+(K_1)_{\mu\nu}+(K_2)_{\mu\nu},\\
 (K_1)_{\mu\nu}&=2i(k\cdot A)\delta_{\mu\nu}
                   -i(k_\mu A_\nu+k_\nu A_\mu),\\
 (K_2)_{\mu\nu}&=-A^2\delta_{\mu\nu}+A_\mu A_\nu
                        -2[A_\mu,A_\nu].
\end{aligned}
\]
Indeed, linearizing the Yang–Mills variation
\(-D_\alpha F_{\alpha\mu}\) gives
\(-D^2\delta_{\mu\nu}+D_\mu D_\nu-2[A_\mu,A_\nu]\);
the \(+k_\mu k_\nu\) gauge-fixing Hessian does not contain an
exterior-vector insertion. Equivalently, \(K_1\) is the cubic
vertex with one constant exterior vector and \(K_2\) is the
quartic vertex with two. The signs of the propagator insertions
are those of the geometric expansion:
\(G_0=k^{-2}\), \(G_1=-K_1/k^4\), and
\(G_2=K_1^2/k^6-K_2/k^4\). A two-vector coefficient of a
polynomial in \(V\) includes both exterior assignments; there is
no additional factor of two for identical insertions.

For compactness define the three color-space matrices
\(Q=k\cdot A\), \(a=L(k)\cdot A\), \(B=L(A)\cdot A\).
Keep their ordering. Transversality gives \(r_0G_0(-ik)=0\).
At one exterior \(V\) the two vector-path graphs from the
linear and nonlinear curvature obey
\[
       r_0G_1(-ik)=-ia/k^2,\qquad r_1G_0(-ik)=+ia/k^2.
\]
Their sum is exactly zero at constant exterior momenta.
Consequently dressing either of the other two edges at \(g^4t\)
cancels between these two vector-path diagrams, for each
ordering of the exterior vectors. If both extra vertices dress
the fermion/ghost paths, the vector contraction is
\(r_0G_0(-ik)=0\) already. This accounts for all diagrams with
external vectors on the other two paths, independently of
their spin or color numerators.

The remaining vector-path diagrams, with both exterior vectors
there or one at \(r_1\), have these unintegrated factors:
| Diagrams | Factor between the marked curvature and \(F\) |
|---|---|
| Two ordinary cubic vector insertions | \(-2Qa/k^4\) |
| One ordinary quartic vector insertion | \((-aQ+2Qa)/k^4\) |
| One nonlinear source curvature and one cubic vector insertion | \(aQ/k^4+B/k^2\) |

For example \(K_1 k=i(kQ-k^2 A)\), and
\(K_2 k=-k A^2-AQ+2QA\), where terms proportional to \(k\)
annihilate \(L(k)\). Multiplying by the ordered \(K_1\) again
gives \(L(k)\cdot K_1^2 k=2k^2 Qa\). The table follows by
contracting the two source rows and the antighost momentum.
It sums to \(B/k^2\) **before** loop integration. The [exact replay](replay-bmhv-bb-linear-ghost-g4.mjs) verifies the ordered matrix identities without commuting the different \(A_\mu\)'s.
For the separate finite integrated entries, the gaugino
and ghost edges supply \(\hat k^2/k^4\) after the spin
projection. In common units equal to the sum of these three
entries, the moment ratio
\(\langle k_\mu k_\nu\rangle =\delta_{\mu\nu}k^2/6\)
in this hat-weighted UV residue gives \(-1/3,+1/2,+5/6\),
respectively. More explicitly \(\hat k^2 Qa/k^8\) integrates
to one sixth of the \(\hat k^2 B/k^6\) integral, whereas
\(\hat k^2 aQ/k^8\) has ratio minus one sixth. These ratios
include the signs from the vector insertions.

## Common normalization and the connection mark

Because \(B=\tfrac12 T_{\nu\mu}[A_\mu,A_\nu]
=g\operatorname{ad} f_{\rm ext}\), the summed vector-path
numerator can be evaluated without choosing a color basis.
The derivative mark gives \(2e_+\Gamma(\hat k)\).
Combining the phase \(-i\) of its fermion covariance with
the projection \(\chi_0e_+ C_d^{-1}\Theta=-\theta\), and
the Wick minus from crossing the ordinary ghost at \(B\)'s
BRST terminal (denoted \(B\!_{\rm BRST}\) in this paragraph
to distinguish it from the matrix), yields \(-2i\,\theta
\hat k^2\). The two action signs are positive in their
product. The remaining color product is
\(C_{ASI}C_{HJA}C_{JIF}\,f_{\rm ext}^S
=-\tfrac12 C_{\rm adj} C_{HFS} f_{\rm ext}^S\).
Together with two markings over 16 and the radial
\(-1/[2(4\pi)^2]\), the vector-path sum is
\[
 -\mathcal U,\qquad
 \mathcal U:=\frac{i g^3 C_{\rm adj}}{16(4\pi)^2}
            C_{HFS}\theta_H c_F f_{\rm ext}^S .
\]
The factor \(f_{\rm ext}\) contains the fourth power of \(g\).

There is one last primitive triangle: the connection evanescent
mark \(-2ig C\hat V_m e_+\Gamma^m\lambda\) and the nonlinear
external curvature \(f_{\rm ext}\) at the source (both
exterior vectors there). The hatted vector goes to the
Faddeev terminal, whose derivative is \(-i\hat k_m\);
the fermion goes to the BRST terminal. This is the
[previous connection-mark triangle](bmhv-bb-linear-ghost-g3.md)
with \(iL(l)\cdot v\) replaced by \(f_{\rm ext}\) at
the same color slot. Its signed amplitude is \(+\mathcal U\).
A connection mark with an exterior **linear** curvature
is proportional to an exterior momentum and cannot enter this
zero-derivative jet. An exterior hatted vector vanishes.

Thus the signed amplitudes at this order in units \(\mathcal U\)
are \(+1/3,-1/2,-5/6,+1\), in the order two cubic vector
vertices, quartic vector vertex, nonlinear source with cubic
vector vertex, and the connection-mark triangle.
The fermion and ghost path pairs vanish as described above.
The primitive \(g^4t\) row is **zero**. There is no bulk
Fierz primitive since no exterior gaugino can be emitted
from its cubic gaugino terminal. Valence and dimension
exclude higher \(g\) in this row. The nonzero lower-order
coefficients in the two- and three-leg rows are not removed
by this zero; finite source renormalization remains separate.
