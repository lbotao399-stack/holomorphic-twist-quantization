# Nonlinear two-vector Costello cuts with an adjacent curvature antifield

Take the pure semisimple vector multiplet, \(O=\Lambda^TC\Lambda/2\), the chosen chiral supersymmetry ghost \(\xi\), and the canonical unsplit standard BV gauge. Let the exterior waves be \(V_\mu^b(p),V_\nu^c(s),\Lambda^e(q)\), at unrestricted physical momenta. The source carries \(-r\), \(r=p+s+q\). No projection on momenta, polarizations or color is made before taking the degree-zero local jet.

This note computes the **two class-(a) primitive rings whose canonical cut joins a leg of \(O\) to the cubic \(\Lambda^\ddagger\xi[V,V]\) vertex**. Their finite-\(L\) and direct-UV representatives are different. The canonical cut between two bulk interaction vertices, cuts ending at a BRST vertex, and the auxiliary supersymmetry interaction are not included.

## 1. Topology and sign

The two ordinary gaugino slots at the source require one ordinary fermion covariance and one canonical gaugino–antifield cut. The cubic rigid vertex has exactly one remaining loop edge (a vector); its third slot is exterior and is a vector. Follow the ordinary path from \(O\) to that rigid vertex. A terminal vertex \(V\Lambda\Lambda\) switches the path from a fermion to a vector and carries the exterior gaugino. The other exterior vector lies either before the switch, on a \(V\Lambda\Lambda\) vertex, or after the switch, on a \(V^3\) vertex. A quartic ordinary interaction cannot accept both a vector and a gaugino exterior and connect the two stipulated ends in this pure action. Ghost, auxiliary, and matter slots cannot close the stated primitive path. These arguments concern only the stipulated location and antifield type of the cut. A rigid curvature vertex with an exterior gaugino on the *ordinary descendant* is not a cut of this type: the rigid interaction at this ghost degree is \(\Lambda^\ddagger\xi[V,V]\).

Write \(B=\bar\gamma_\mu,\ E=\bar\gamma_\nu,\ [B,E]=BE-EB,\ \mathcal C_{bce}=\operatorname{tr}_{\rm ad}(T^bT^cT^e)\), with \((T^b)^{af}=-f_{abf}\). Fix \(b,\mu\) at the rigid vertex and add the second assignment after integration, with the reversed trace. The signs are those of the [adjacent one-vector cut](xi-one-scalar-nonlinear-cut.md): with the even gaugino antifield \(\theta=\Lambda^\ddagger\), the two placements of the dressed source leg give the term \(\Lambda^T C B_{\rm dress}\theta\) with no \(1/2\). The canonical contraction with coefficient \(-\Delta_{\widetilde K_L}\) gives \(-C_{Ij}(B_{\rm dress})_{jI}\); transposing \(S^{\mu n}\xi\) through \(C\) supplies the additional minus and yields the same rooted curvature tensor as in the ordinary outgoing diagram with this exterior assignment. The added ordinary vertex is even; it inserts \(+ig\not k\,\gamma_\rho T^a\) on a gaugino path or \(-ig f W^\rho\) on a vector path. In particular there is no additional closed-fermion-loop sign. The momenta of the adjacent canonical cut and the rooted propagators are distinct, even when some of them agree in the zero Taylor jet.

For clarity the ordered momentum integrals can be written with the common \(i\hbar g^3\mathcal C_{bce}\bar\xi(\cdot)\Lambda^e\) stripped. Use the gaugino momentum \(k\) on the ordinary edge entering \(O\). For the two-fermion family the three ordinary shifts are \(a=(0,s,s+q)\), and its ordered spin numerator is
\[
 N_F(k)=\tfrac12\sum_n[B,\gamma_n]\not k\,E(\not k-\not s)\gamma_n .
\]
For the mixed family the shifts are \(a=(0,q,q+s)\), and its numerator is
\[
 N_M(k)=-\tfrac12\sum_{n,m}[B,\gamma_n]\not k\,\gamma_m W_{nm\nu},\qquad
 W_{nm\nu}=\delta_{nm}(s-2\ell)_\nu
             +\delta_{m\nu}(\ell-2s)_n
             +\delta_{\nu n}(s+\ell)_m,\quad \ell=s+q-k .
\]
The orientation of \(W\), the signs in front of the two chains, and the trace are also checked by [the ordinary cubic paths](nonlinear-scalar-two-vector-cubic-descendant.md), with the rooted endpoint spin contraction just derived. The canonical cut momentum is \(k-r\). In either case, put \(P_{0,L}(z)=\int_0^L dt\,e^{-t z^2}\); the exact finite-scale term is the ordered integral of
\[
  N_{F,M}(k)\,e^{-L(k-r)^2}\,\prod_{j=1}^3 P_{0,L}(k-a_j)\,\frac{d^4k}{(2\pi)^4}
\]
minus the ordered integral with \((b,\mu,p)\leftrightarrow(c,\nu,s)\), accounting for the reversed trace. For example, its proper-time form replaces \(k\) in each linear factor of the numerator by the Gaussian mean \(\bar k=(\sum_jt_j a_j+Lr)/T\), \(T=L+\sum_jt_j\); in each product \(k_i k_j\) use \(\bar k_i\bar k_j+\delta_{ij}/(2T)\). The overall integral is \((4\pi)^{-2}\int_{[0,L]^3}d^3t\,T^{-2}\exp[-\sum_jt_j a_j^2-Lr^2+T\bar k^2]\) against this replacement. All Schwinger parameters, including the separate cut, are retained.

## 2. Local angular and radial factors

In the degree-zero jet the two ordinary numerators are homogeneous quadratic in \(k\), and \(W_{nm\nu}=2k_\nu\delta_{nm}-k_n\delta_{m\nu}-k_m\delta_{\nu n}\). Set \(u=k^2\). In four dimensions,
\[
 \begin{split}
 \langle AEA\rangle/u&=-E/2,\qquad A=\not k,\\
 \tfrac12\sum_n[B,\gamma_n]E\gamma_n&=-BE-2\delta_{\mu\nu}I .
 \end{split}
\]
Thus in the two-fermion case the antisymmetrized coefficient of \(u[B,E]\) is \(1/2\). In the mixed family, apply the three terms of \(W\) to \(\sum [B,\gamma_n] A\gamma_m/2\), before its explicit Wick minus. Their \(BE\) coefficients are \(-1/2,-3/4,-1\), dropping the identity terms. This gives \(9/4\) after the relative minus and exterior exchange. The finite cut does not move these Clifford factors; it replaces a rooted edge by a canonical contraction with no slash or inverse kinetic operator.

After stripping \((4\pi)^{-2}\), the scalar jet for either finite-scale graph is
\[
 C_L=\int_0^\infty\frac{du}{u}\,e^{-Lu}(1-e^{-Lu})^3
    =\log(32/27).
\]
Indeed \(P_{0,L}=(1-e^{-Lu})/u\), the numerator gives \(u\) and the four-dimensional measure gives \(u\,du/(4\pi)^2\). The integral converges at both ends, and expansion of the cube gives the combination \(e^{-Lu}-3e^{-2Lu}+3e^{-3Lu}-e^{-4Lu}\). Integrating differences of exponentials gives \(3\log2-3\log3+\log4\). No time \(L\) is identified with an ordinary edge time.

For the direct-UV convention take \(P_{\varepsilon,L}\) on the same three ordinary edges and \(K_\varepsilon-K_0\) on the canonical cut. Its zeroth jet is
\[
 C_{\rm check}=\lim_{\varepsilon\downarrow0}
 \int_0^\infty\frac{du}{u}\,(e^{-\varepsilon u}-1)
              (e^{-\varepsilon u}-e^{-Lu})^3
 = \int_0^\infty\frac{dx}{x}(e^{-4x}-e^{-3x})
 =\log(3/4).
\]
Use \(x=\varepsilon u\) and dominated convergence with majorant \(e^{-3x}\min(x,1)/x\) at fixed \(L\). This calculates the local Taylor coefficient, not an unregulated scaleless graph. For finite \(L\) the finite-cut coefficient is smooth in generic nonexceptional data; for the direct jet one retains the cutoff during Taylor extraction. Neither computation imposes \(r=0\) in the starting finite-momentum amplitude.

## 3. Result for this restricted set

In units \(i\hbar g^3\mathcal C_{bce}\bar\xi[B,E]\Lambda^e/(4\pi)^2\), the coefficients are:

| Adjacent \(\Lambda^\ddagger\xi[V,V]\) family | Finite-scale cut | Direct UV |
|---|---:|---:|
| Other exterior vector on gaugino path | \(\tfrac12\log(32/27)\) | \(\tfrac12\log(3/4)\) |
| Other exterior vector on vector path | \(\tfrac94\log(32/27)\) | \(\tfrac94\log(3/4)\) |
| **Sum in this subset** | **\(\tfrac{11}{4}\log(32/27)\)** | **\(\tfrac{11}{4}\log(3/4)\)** |

The difference is \(11\log(128/81)/4\); no scale logarithm survives in either local cut convention. This is not the complete two-vector cut. In particular a canonical cut on a bulk-to-bulk gaugino edge can be inserted when both ordinary source legs have compatible gaugino endpoints; the one-vector exclusion does not extend to this valence. These additional cuts and the incoming and bulk Ward terms must be computed before matching against the [barred BMHV outgoing coefficient](nonlinear-scalar-two-vector-barred-bmhv.md).
