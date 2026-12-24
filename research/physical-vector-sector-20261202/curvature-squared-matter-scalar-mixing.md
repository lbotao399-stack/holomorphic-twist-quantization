# Curvature-squared input into a chiral-matter scalar two-point vertex

One loop, massless \(\mathcal N=1\) gauge theory at rigid ghosts zero, for a chiral multiplet with complex scalar \(\phi\) in representation \(R\). Treat this as a sector of an anomaly-free theory. For one gauge factor let \(t^a\) be Hermitian generators and \(\sum_a t^a t^a=C_R\mathbf1_R\); for a reducible representation this formula holds block by block. Take \(O_F=\tfrac14 F_{MN}^a F^{a,MN}\) and the same integrated marked source as in [the pure-SYM two-gaugino row](curvature-squared-gaugino-mixing.md). Exterior scalar momentum \(p\) has \(p^2>0\), and the other exterior momentum is \(-p\). Compare \(\overline{\rm MS}\) BMHV with the edgewise heat subtraction at infinite upper time. Use the literal full-\(d\) curvature in BMHV. The calculation is on the physical *untwisted* scalar, not on a twisted \(\gamma\) or a supersymmetric completion of \(F^2\).

## Graph census, transverse insertion, and signs

The curvature-squared quadratic mark inserts the transverse numerator \(\ell^2\delta_{MN}-\ell_M\ell_N\) on a vector line. In each amputated 1PI loop the two marked vector edges must reach genuine vector endpoints: contraction to \(D\) through the mixed heat \(DV\) covariance, or to a longitudinal antifield endpoint, is killed by this transverse numerator. The ordinary one-loop topologies are thus the exchange with two \(V\phi^\dagger\phi\) vertices and the seagull \(VV\phi^\dagger\phi\), with the same mark on its vector loop. The marked cubic \(F^2\) piece with one cubic scalar vertex has a bridge and a vanishing color tadpole. The marked quartic \(F^2\) has no scalar endpoints; the loop/field degree rule leaves no connecting ordinary vertex at this order. No superpotential or Yukawa vertex can supply these transverse vector endpoints. This is a statement about the \(g^2\) entry of this single source, not the full matter \(s_1\).

In \(\exp(-S/\hbar)\) conventions, the ordinary quadratic scalar fluctuation expansion gives \(-g^2 C_R\) times the gauge exchange, from the second cumulant. The derivative of the internal vector inverse gives the second minus, so the marked exchange is **positive**. Its ordered numerator, after dividing the mark's \(\ell^2\) into the vector propagators, is
\[
 (2p-\ell)_M\Big(\delta_{MN}-\frac{\ell_M\ell_N}{\ell^2}\Big)(2p-\ell)_N
    =4\Big(p^2-\frac{(p\cdot\ell)^2}{\ell^2}\Big).
\]
The ordinary seagull is \(+g^2\phi^\dagger t^a t^b\phi V^a_M V^b_M\) in the action, with the pair contracted once. Its marked contribution is
\[
 -g^2 C_R(d-1)\int\frac{d^d\ell}{(2\pi)^d\,\ell^2}
\]
in BMHV. In heat multiply by \(e^{-2\varepsilon\ell^2}\) and put \(d=4\); this is \(-3g^2 C_R/[2(4\pi)^2\varepsilon]\) times the local scalar bilinear. It vanishes as a scaleless integral in BMHV. The stipulated heat prescription subtracts this pole in the cutoff with zero additional finite scalar mass choice. This term has no \(p\) dependence and is separate from kinetic-operator mixing. It is allowed for the marked nonsupersymmetric \(F^2\) component.

## BMHV exchange

Let \(e=(4-d)/2\) and \(k=p-\ell\), and denote the scalar bubble \(\mu^{2e}\int d^d\ell/[(2\pi)^d\ell^2k^2]\) by \(I_{11}(p)\). The tensor term is
\[
 J=\mu^{2e}\int\frac{d^d\ell}{(2\pi)^d}
           \frac{(p\cdot\ell)^2}{(\ell^2)^2 k^2}
   =p^2\left(\frac14+\frac e2\right)I_{11}(p).
\]
To see the fractions, combine denominators with \(2\int_0^1 x\,dx\) and set \(\ell=u+(1-x)p\), \(\Delta=x(1-x)p^2\). The centered angular numerator is \((p^2/d)u^2+(1-x)^2p^4\). For the first term the \(u\)-integral of \(u^2/(u^2+\Delta)^3\) is \((1-e/2)\Gamma(e)\Delta^{-e}/(4\pi)^{2-e}\). The factor \(2(1-e/2)/d=1/2\), followed by the symmetric average of \(x\), gives \(p^2 I_{11}/4\). For the second term the cubic denominator integral supplies \(\Gamma(1+e)\Delta^{-1-e}/[2(4\pi)^{2-e}]\); after canceling \(x(1-x)\) the remaining average is \(1/2\), giving \(e p^2 I_{11}/2\). Consequently the whole BMHV exchange is \(g^2 C_R(d-1)p^2 I_{11}\), and its subtracted coefficient relative to \(g^2 C_R p^2/(4\pi)^2\) is \(3[2-\log(p^2/\mu^2)]-2\).

## Heat exchange and finite kinetic difference

The heat numerator is identical in four dimensions; the original three denominators give the profile \(e^{-\varepsilon(2\ell^2+k^2)}\). The numerator starts at quadratic order in \(p\), so differentiation of the damping gives no additional local kinetic term here. Subtract the large-\(|\ell|\) Taylor jet with a common mask before taking the difference as in the [gaugino row](curvature-squared-gaugino-mixing.md#3-costello-heat-graph-a-nonzero-rational-contact). The \(d\)-dimensional UV angular coefficient of \(p^2/\ell^4\) is \(A(d)=4(1-1/d)\), with \(A(4)=3\), \(2A'(4)=1/2\). Relative to uniform four-dimensional \(\overline{\rm MS}\) the heat radial constant shifts by \(-\gamma_E-1-\log 3\) per unit residue: a masked heat integral has \(E_1(3\varepsilon M^2)\), while a masked DR pole after subtraction leaves \(1+\log(\mu^2/M^2)\). The evanescent change of residue adds \(2A'(4)\) in heat minus DR. The finite off-diagonal mixing after the declared kinetic and mass subtractions is
\[
 \boxed{\frac{g^2 C_R}{(4\pi)^2}
     \left[\frac12-3(\gamma_E+1+\log3)\right]\,\phi^\dagger p^2\phi.}
\]
The coefficient is graph level with tree field coordinates fixed. A direct four-dimensional integral below checks the heat exchange. This integrated-source result determines neither the total-derivative rows with local source momentum nor \(s_1O_F\). It exhibits both a cutoff-only relevant source counterterm and a finite kinetic source matching term in a genuine matter sector.
