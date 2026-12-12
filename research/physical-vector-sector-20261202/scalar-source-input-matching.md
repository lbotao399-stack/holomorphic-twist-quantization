# Same scalar source: ordinary two-gaugino matching between BMHV and Costello

This is the unmarked composite-renormalization contribution for the **same** \(O=\tfrac12\Lambda^T C\Lambda\) used in the \(\xi^1 V_\mu\Lambda\) Ward calculation. Work at rigid ghosts zero, with no matter, in the physical unsplit Feynman gauge and its canonical heat-kernel realization. Both gaugino components remain unrestricted. This evaluates one entry of the finite **input** source map at fixed amputated field coordinates; it does not determine the separate renormalization of the classical output \(s_0O\), the wavefunction map, or the cut Ward sum.

## 1. Complete 1PI source graph and its sign

Use \(A_0=C D_0\), with \(D_0(k)=i\not k\), and the symmetric even scalar source \(J\) added as \(A_J=A_0+JC\). The vector interaction between an internal fluctuation \(\psi\) and an external odd spinor \(\Lambda\) is \(\psi^T A_V\Lambda\), where \(A_V=C\gamma^M gT^a V^a_M\) is skew as a full spin-color kernel. The skew half-quadratic cross terms combine to this full coefficient. Set \(j=A_V\Lambda\). Completing the odd Gaussian square for \(\tfrac12\psi^T A_J\psi+\psi^Tj\) leaves \(+\tfrac12 j^T A_J^{-1}j=-\tfrac12\Lambda^T A_V A_J^{-1}A_V\Lambda\) in the effective action. The derivative of the inverse yields the marked term
\[
 +\tfrac12\Lambda^T A_V A_0^{-1}\,CJ\,A_0^{-1}A_V\Lambda .
\]
The two vertex factors, the relative Majorana normalization, and the sign of the open gaugino chain are therefore fixed before momentum integration. Closing the single vector covariance is the ordinary one-loop marked graph. At this field degree one pure quartic cannot accept the gaugino source. With two cubics, any attachment of an external gaugino to the source itself has a bridge; the only amputated 1PI graph is the two ordinary gaugino–vector vertices linked to the source's two gaugino ends and to each other by a vector line. No ghost, auxiliary or antifield vertex produces the required field endpoints at rigid ghosts zero.

Take zero momentum at \(J\) and nonzero external Euclidean momenta \(p,-p\). This choice suffices for the momentum-independent local counterterm and is IR regular: the adjacent gaugino lines have common momentum \(k\), and their numerator cancels one \(k^2\). In BMHV the real adjoint vertex uses the full \(d\)-vector gamma matrices. The spin/color chain reduces exactly to
\[
 -C\sum_{M,a}\gamma^M \not k\,\not k\,\gamma_M T^aT^a
       =d\, C_A\, k^2 C
\]
for \(C_A>0\) defined by \(\sum_a T^aT^a=-C_A I\). Two factors \(-i\) have been included in the minus sign. Relative to the original source coefficient amid the same two external gauginos, the one-loop coefficient is \(+g^2 C_A d\) times the scalar bubble. In particular its pole is \(+4g^2 C_A O/[(4\pi)^2\epsilon]\), providing the explicit sign check against the current manuscript's scalar gaugino bilinear pole.

## 2. Directly integrated finite matching

Let \(e=(4-d)/2\), let \(\mu\) be the dimensional scale, and strip \(g^2C_A/(4\pi)^2\). With poles subtracted in the uniform four-dimensional \(\overline{\rm MS}\) scheme, the BMHV coefficient is
\[
 (4-2e)\,\Gamma(e)\int_0^1dx\,(4\pi\mu^2/[p^2x(1-x)])^e
 \ \longmapsto\ 4[2-\log(p^2/\mu^2)]-2 .
\]
The \(-2\) is a finite contribution from the spin dimension, not a massless IR term.

For Costello's per-internal-edge cutoff with lower Schwinger time \(\varepsilon\) and upper time \(L=\infty\), the physical spin coefficient is 4. The two coincident gaugino momenta carry \(h_\varepsilon(k)^2\), even though their unregulated numerator cancels one denominator; the vector carries \(h_\varepsilon(p-k)\), with \(h_\varepsilon(k)=e^{-\varepsilon k^2}\). Thus the exactly reduced scalar graph is
\[
 \int\frac{d^4k}{(2\pi)^4}
    \frac{e^{-2\varepsilon k^2-\varepsilon(p-k)^2}}{k^2(p-k)^2}
  ={1\over(4\pi)^2}\int_0^1 dx\, E_1\!\left(
             \varepsilon \max(2/x,1/(1-x))\,p^2x(1-x)\right).
\]
Indeed Schwinger \(t\ge 2\varepsilon,s\ge\varepsilon\) and \(x=t/(t+s)\). The argument is \(\varepsilon p^2\max(2(1-x),x)\), bounded between positive multiples of \(\varepsilon p^2\), so the expansion of \(E_1\) is uniformly integrable. The integration of the logarithm gives
\[
 \int_0^1\log\max(2/x,1/(1-x))\,dx
   =\int_0^{2/3}\log(2/x)\,dx+\int_{2/3}^1\log(1/(1-x))\,dx
   =\log 3 + 1 .
\]
Subtract the cutoff term \(4\log(1/(\varepsilon\mu^2))\) in the same units. The finite coefficient is \(4[2-\log(p^2/\mu^2)-\gamma_E-\log3-1]\). Hence **heat minus DR** for this marked amputated entry at fixed field coordinates is
\[
 \frac{g^2 C_A}{(4\pi)^2}
     \left[\,2-4(1+\gamma_E+\log 3)\,\right].
\]
It is local and nonzero. Bad replacements are to use spin dimension four in the whole DR numerator, or to merge the two cutoffs into a single cutoff just because the unregulated denominators cancel. Either changes this finite number.

At matched field coordinates this input piece enters the finite source redefinition; changing the coordinates adds the separate external-field redefinition. Normalizing this one vertex is insufficient to fix a Ward representative: the finite map on the classical output, the local action restoration, and the genuine \(\xi^1\) cut graphs remain required. There is no claim that this number itself is \(s_1\) or scheme invariant.

## 3. Gaugino kinetic coordinates at the same subtraction scale

The corresponding source-free one-loop two-gaugino 1PI correction is the same completed-square term \(-\tfrac12\Lambda^T A_V A_0^{-1}A_V\Lambda\), without differentiating the propagator. The two ordinary interactions give the unique pure-SYM graph at this field degree and rigid ghosts zero. The full-dimensional contraction \(\gamma^M\not k\gamma_M=(2-d)\not k\) and \(\sum_a T^aT^a=-C_A I\) give \(+i g^2 C_A(d-2)\not k\) inside the loop. The scalar measure is symmetric under \(k\leftrightarrow p-k\), so the normalized kinetic amplitude is \((d-2)/2=1-e\) times the scalar bubble in DR and one times the bubble in four dimensions. This reproduces the positive unit DR UV pole, consistent with the pinned negative kinetic counterterm.

In the heat kernel case there are just two dampings \(h_\varepsilon(k)h_\varepsilon(p-k)\). Now \(t,s\ge\varepsilon\) and the domain logarithm integrates to \(1+\log2\) by splitting at \(x=1/2\). In the same units, the two finite kinetic coefficients are
\[
 Z_{\lambda,{\rm DR}}^{\rm graph}=2-\log(p^2/\mu^2)-1,\qquad
 Z_{\lambda,{\rm HK}}^{\rm graph}
   =2-\log(p^2/\mu^2)-(1+\gamma_E+\log2).
\]
Thus the raw heat-minus-DR kinetic mismatch is \(a_\lambda=-\gamma_E-\log2\) in units \(g^2 C_A/(4\pi)^2\). With \(c=g^2 C_A/(4\pi)^2\), express the heat field as \(\Lambda_{\rm HK}=(1-\hbar c a_\lambda/2)\Lambda_{\rm DR}\) to remove it (and use the inverse transformation for \(\Lambda^\ddagger\) if keeping canonical BV coordinates). In those field coordinates the remaining ordinary two-gaugino input-source mismatch is
\[
 c\,\{\,2-4(1+\gamma_E+\log3)-a_\lambda\,\}
   =c\,[-2-3\gamma_E-4\log3+\log2].
\]
The sign above is heat graph minus DR graph; adding a matching counterterm to the heat representative has the opposite sign. The wavefunction conversion is only the physical gaugino row. It neither sets the map on the separate \(\xi\)-dependent tree output nor substitutes for a Ward sum.

A useful general proper-time check: for scalar two-denominator edges with lower times \(a\varepsilon,b\varepsilon\), the same integral of the domain logarithm is \(1+\log(a+b)\), since the split is \(x=a/(a+b)\). Losing a cutoff from a vanishing numerator changes \(a+b\); it is not a harmless integrand rewrite.

Independent audits checked the skew odd Gaussian expansion, the continued spin dimension, the ordinary coordinate conversion, and the exact proper-time domain logarithms.
