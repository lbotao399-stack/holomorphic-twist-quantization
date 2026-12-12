# Independent marked-cut sign and the conversion of the two raw cut jets

Keep the [same pure-SYM Majorana scalar source and chiral standard gauge](xi-one-scalar-heat-cut-row.md). Let \(x,y,z\) be the marked source, gaugino BRST vertex and rigid auxiliary vertex for cut B. Put \(p,q,r=p+q\) for exterior vector, exterior gaugino and total momentum, \(B=\bar\gamma_\mu\), and \(G=g^2\operatorname{tr}_{\rm ad}(T^bT^d)/(4\pi)^2\).

## Independent B sign before the proper-time integrals

Use the shifted odd Gaussian with sources \(\alpha c+c'\beta\), \(\alpha_h=-g\Lambda^\ddagger_{ai}(T^h)^{ad}\Lambda^d_i(y)\), \(\beta^h=+ig(T^b)^{hf}V_\mu^b(z)\bar\xi B\Lambda^f(z)\). The action Schur term \(-\alpha M_0^{-1}\beta\) has prefactor \(+ig^2\) and order \(\Lambda^\ddagger_y\Lambda_y(\bar\xi B\Lambda_z)\). Replacing the antifield end by its marked bracket inserts \(C\Lambda_x\) at the right: the source half disappears. The interior odd pair \(\Lambda_z,\Lambda_x\) is adjacent, and moving the exterior \(\Lambda_y\) past both has sign plus. With phase \(e^{ik(x-z)}\), the ordered covariance \(\langle\Lambda_z\Lambda_x\rangle\) has numerator \(+i\not k C^{-1}\), not \(-i\not k C^{-1}\). Multiplying the source \(C^T=-C\) gives \(-i\not k\); the Schur \(+i\) gives phase product \(+1\). The color order gives \(\sum_{a,h}(T^h)^{ad}(T^b)^{ha}=-\operatorname{tr}_{\rm ad}(T^bT^d)\). Thus the marked numerator retains the sign \(-g^2\operatorname{tr}_{\rm ad}(T^bT^d)\bar\xi B\not k\Lambda^d\). The [ordinary B0](rigid-transverse-ward-b0-correction.md) instead pairs \(\Lambda_y,\Lambda_z\). Its sign correction does not propagate to this distinct marked graph.

## Conversion with nonzero source momentum

For graph A the ordinary denominator separation is \(w=q\); for B it is \(w=p\). Write \(T=t_1+t_2\) for the two ordinary heat times and \(s\) for the cut heat time. After the Gaussian mean and symmetrizing \(t_2\) with \(t_1\), the linear momentum integral has numerator \(Tw/2+sr\) over \((T+s)^3\), i.e. \(w/[2(T+s)^2]+s(r-w/2)/(T+s)^3\). For the finite-scale cut take \(s=L\) and \(t_i\in[0,L]\); for the direct cut take the difference \(s=\varepsilon\) minus \(s=0\), \(t_i\in[\varepsilon,L]\), then \(\varepsilon\downarrow0\) at fixed \(L\). Both statements concern the linear jet, not the full finite-momentum amplitude. The integrable difference at direct UV follows by domination since the inverse-square difference is \(O((t_1+t_2)^{-3})\) in scaled times.

In the scaled rectangular domains \(U=u_1+u_2\). For finite scale the slice lengths at fixed \(U\) are \(U\) on \([0,1]\) and \(2-U\) on \([1,2]\); integrate \((U+1)^{-2},(U+1)^{-3}\) to obtain \(\log(4/3),1/6\). For direct UV the slice length is \(U-2\) at \(U\ge2\); integrate \((U+1)^{-2}-U^{-2}\) and \((U+1)^{-3}\) to obtain \(\log(2/3),1/6\). Hence the mean changes by \(w\log2/2\), with the \(r-w/2\) coefficient unchanged. Combining the A numerator \(-G(B\not k+2k_\mu I)\) and B numerator \(-G B\not k\) gives
\[
 (\mathrm{finite\ scale}-\mathrm{direct\ UV})_{A+B}
   =-\frac{G\log2}{2}\bar\xi\,[B\not r+2q_\mu I]\,\Lambda^d .
\]
For a transverse exterior vector \(q\cdot V=r\cdot V\), so the conversion vanishes on the simultaneous \(r=0,\ p\cdot V=0\) slice. It does not vanish at generic \(r\), and at \(r=0\) alone the identity tensor need not vanish. This conversion is between two raw local cut representatives. It is neither a third diagram nor a comparison of the full Ward differentials: independent bulk and source maps still enter.
