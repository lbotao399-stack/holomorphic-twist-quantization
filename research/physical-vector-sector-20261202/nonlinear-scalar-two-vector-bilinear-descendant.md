# Complete ordinary bilinear descendant for the two-vector nonlinear row

Use pure semisimple SYM in the chiral standard gauge \(\sigma=1,\ \bar\xi\gamma_5=\bar\xi\). Let \(O=\Lambda^TC\Lambda/2\). This is the one-loop \(\xi g^3 V_\mu^b(p)V_\nu^c(s)\Lambda^d(q)\) coefficient of the **ordinary** marked transport of \(s_0O\), with arbitrary noncommuting colors. Keep all physical exterior momenta nonexceptional before UV subtraction, including the momentum supplied at the mark. The local jet is of derivative degree zero. Define \(B=\bar\gamma_\mu,\ E=\bar\gamma_\nu,\ \mathcal C_{bcd}=\operatorname{tr}_{\rm ad}(T^bT^cT^d)\) with \((T^b)^{ae}=-f_{abe}\). Below strip \(i\hbar g^3\mathcal C_{bcd}\bar\xi[B,E]\Lambda^d/(4\pi)^2\) from the local sum. This supplements the [four cubic-curvature marked graphs](nonlinear-scalar-two-vector-cubic-descendant.md).

## Fixed-gauge physical census and combined marked kernel

For a bilinear mark both slots lie on the loop in a primitive graph. A terminal ordinary \(V\Lambda\Lambda\) vertex contributes the exterior gaugino and connects the vector path to the gaugino path. The two ordinary exterior vector slots can be placed, one each, on the gaugino path, one on each path, or both on the vector path. A vector on the gaugino path uses an ordinary \(V\Lambda\Lambda\) vertex, a vector on the vector path uses \(V^3\). There is one additional topology, a \(V^4\) vertex on the vector path providing both exterior vectors. Each path is ordered and both assignments of the exterior labels are included. This exhausts the valence partitions of a primitive bilinear-mark one-loop diagram with three exterior physical slots: three ordinary cubics or one cubic and one quartic. A putative interior \(D\) at an ordinary \(c'Dc\) or \(D^\ddagger cD\) vertex cannot leave a physical exterior \(V,\Lambda\) slot and continue the physical loop; the auxiliary source instead uses the mixed \(DV\) edge in the standard gauge. At the stated single rigid-ghost degree the ordinary vertices in this marked \(s_0O\) graph carry no additional rigid ghost. The matter-cycle and ordinary-ghost obstructions are as in the [physical census](matter-cycle-and-cubic-null-tests.md).

Let \(\ell\) be the vector momentum flowing into the marked source, \(A=\gamma\cdot\ell,\ u=\ell^2\). For the linear-curvature \(V\Lambda\) mark the ordered spin factor is \([A,\gamma_n]/2\) when its vector endpoint meets the ordinary path. For the auxiliary \(D\Lambda\) mark the mixed covariance supplies \(-\ell_n I\) in the same units, including the chiral eigenvalue; see the [common-gauge derivation](scalar-output-auxiliary-common-gauge.md). There is no elimination of \(D\). The two marks therefore combine, only **at this contracted endpoint**, into
\[
 \tfrac12[A,\gamma_n]-\ell_n I=-\gamma_n A .
\tag{1}
\]
The identity uses the full \(d\)-dimensional Clifford relation for the literal full-curvature output continuation. It must not be used unchanged for the barred continuation. The two profiles at the replaced source endpoint are the same in their respective terms, so combining them does not drop a profile.

In the zeroth jet every directed ordinary gaugino segment carrying momentum toward \(x\) has \(-\ell\). The ordinary rooted gaugino Wick step contributes \(+ig\,\not k\,\gamma_\rho T^a\), with \(\not k=-A\) at the jet. On the ordered vector path each \(V^3\) has incoming momenta \((-\ell,\ell,0)\) at the jet, hence factor \(-ig f W^\rho\) with
\[
 W^\rho_{nm}=-2\ell_\rho\delta_{nm}+\ell_n\delta_{m\rho}+\delta_{n\rho}\ell_m .
\]
Distinct labeled exterior fields fix the vertex assignments; ordered paths have no extra \(1/2\). Below the common antisymmetric color makes the exchange of the two vectors replace the ordered spin polynomial by its antisymmetric difference.

## The three four-edge terms

**Both exterior vectors on the gaugino path.** The color for order \(b,c\) is \(\sum_a(T^b T^c T^a)^{ad}=-\mathcal C_{bcd}\), by \((T^a)^{hd}=-(T^d)^{ha}\). This minus cancels the one in \((i)^3=-i\). With (1), the spin numerator before exchange is \(+u\sum_n\gamma_n B A E A\gamma_n\). Its angular average divided by \(u^2\) is
\[
 \frac{2-d}{d}\big[(d-4)BE+4\delta_{\mu\nu} I\big].
\]
Use \(\langle AEA\rangle/u=(2-d)E/d\) followed by \(\sum_n\gamma_n BE\gamma_n=(d-4)BE+4\delta_{\mu\nu}I\). The exchanged trace cancels the identity term. This gives \(U_{\rm gg}(d)=(2-d)(d-4)/d\). As a separate check, if the two marked contributions are kept apart, the exchanged linear-curvature coefficient is \((2-d)(d-5)/d\) and the auxiliary coefficient is \((2-d)/d\). They cancel at \(d=4\) but their sum is \(+\eta+O(\eta^2)\) at \(d=4-2\eta\). Thus this family has zero heat zeroth jet and a nonzero BMHV finite local coefficient from the evanescent numerator.

**One exterior vector on each path.** Put \(b,\mu\) on the vector path and \(c,\nu\) on the gaugino path. The color is \(\sum_{a,h}(T^b)^{ah}(T^cT^h)^{ad}=\mathcal C_{bcd}\), as in [the mixed cubic-source graph](nonlinear-scalar-two-vector-mixed-triangle.md). The product of two gaugino phases and one three-vector phase is \(i^2(-i)=+i\). The ordered spin numerator is \(-u\sum_{n,m}\gamma_n E A\gamma_m W^\mu_{nm}\). Its angular average divided by \(u^2\) is
\[
 \frac{2}{d}\big[(d-4)EB+4\delta_{\mu\nu}I\big]
 -\frac{2-d}{d}EB-BE .
\]
Indeed the three summands are the contractions of the three terms in \(W^\mu\) in order, using \(\langle\ell_\rho A\rangle=u\gamma_\rho/d\). The antisymmetric difference therefore gives \(U_{\rm vg}(d)=-4+10/d\).

**Both exterior vectors on the vector path.** The color with order \(b,c\) is \(\sum_{a,h}(T^bT^c)^{ah}(T^h)^{ad}=\mathcal C_{bcd}\). The product of the vertex phases is \((-i)^2i=-i\). Equation (1) with the terminal fermion slash gives \(+u\gamma_n\gamma_m\), multiplying \((W^\mu W^\nu)_{nm}\). The angular antisymmetric part of \(W^\mu W^\nu\) is \(u(1+2/d)(e_\mu e_\nu^T-e_\nu e_\mu^T)\) **in the exchange difference**, as in the [cubic-source vector triangle](nonlinear-scalar-two-vector-cubic-descendant.md). The result including the phase relative to \(+i\) is \(U_{\rm vv}(d)=-1-2/d\).

## Quartic insertion on the vector path

The scalar source spin chain up to the vector path again leaves \(+u\gamma_n\gamma_m\) from (1) and the terminal fermion slash. The quartic kernel has the Wick minus of the action Hessian and the terminal gaugino Wick phase is \(+i\). In the same order of internal and exterior legs as in the [quartic bubble derivation](nonlinear-scalar-two-vector-cubic-descendant.md#the-quartic-vector-bubble), its three color contractions are \((-2,-1,+1)\mathcal C_{bcd}\), because the terminal gaugino color \((T^h)^{ad}\) is equal to the source-bubble color \((T^a)^{dh}\) by cyclicity of \(f\). The respective Lorentz contractions with \(\gamma_n\gamma_m\) are \([B,E],\ d\delta_{\mu\nu}I-EB,\ d\delta_{\mu\nu}I-BE\). Their weighted sum is \(-3[B,E]\). With the Wick minus this gives \(U_{\rm quartic}=+3\), exactly constant in \(d\), and uses three original heat profiles rather than four.

## Pole, finite-scale jets, and finite matching

For \(n\) original profiles at zero Taylor degree the radial jet has phase \(h(u)^n/u\), \(h(u)=e^{-\varepsilon u}-e^{-Lu}\), before angular integration. At finite \(L\) subtract \(\log(1/(\varepsilon\mu^2))\). Write \(\mathcal L_3=\log(L\mu^2)-\log8\) and \(\mathcal L_4=\log(L\mu^2)+4\log3-10\log2\). For \(n=4\) this follows by expanding \(h^4\), integrating the exponential differences with \(du/u\), and taking \(\varepsilon\to0\) at fixed \(L\): the constant is \(-\log4-6\log2+4\log3-\log4\). At infinite \(L\), the common IR mask on the logarithmic UV term gives finite shift \(-H_n\), \(H_n=\gamma_E+1+\log n\), relative to uniform DR subtraction. The mask drops out of the finite difference; differences of the UV-subtracted integrands have a common absolutely integrable limit for the chosen off-shell external data. No momentum derivative of a profile occurs in a zeroth jet.

| Family | Pole residue | Term proportional to \(\eta\) in \(U(4-2\eta)\) | Finite-\(L\) heat jet | Heat minus full BMHV, \(L=\infty\) |
|---|---:|---:|---:|---:|
| Both exterior vectors on gaugino path | \(0\) | \(+\eta\) | \(0\) | \(-1\) |
| One on each path | \(-3/2\) | \(+5\eta/4\) | \(-3\mathcal L_4/2\) | \(3H_4/2-5/4\) |
| Both on vector path | \(-3/2\) | \(-\eta/4\) | \(-3\mathcal L_4/2\) | \(3H_4/2+1/4\) |
| Quartic on vector path | \(3\) | \(0\) | \(3\mathcal L_3\) | \(-3H_3\) |
| **Bilinear sum** | **\(0\)** | **\(2\eta\)** | **\(3(\mathcal L_3-\mathcal L_4)\)** | **\(3(H_4-H_3)-2\)** |

Direct integer-dimensional Clifford sums check the angular averages and Bose exchange through \(d=8\). Combining with the independent cubic descendant gives the **total ordinary physical marked \(s_0O\) jet** here:
\[
 \text{pole residue}=2,\qquad
 \text{finite-}L\text{ heat jet}=\tfrac{13}{2}\mathcal L_3-3\mathcal L_4-\tfrac32\mathcal L_2,\qquad
 \text{HK}-\text{full DR}=3 H_4-\tfrac{13}{2}H_3+\tfrac32 K .
\]
Here \(\mathcal L_2=\log(L\mu^2)-\log4\) and \(K=\gamma_E+1+\log2\). The rational evanescent finite parts cancel in the combined ordinary regulator difference, not in the separate graphs. This is the ordinary outgoing source map, not the nonlinear \(s_1O\): the barred-BMHV basis change, incoming operator transport, bulk action terms and marked cuts are independent. Do not infer the quantum cohomology differential from this contribution alone.

[The separate barred-BMHV conversion](nonlinear-scalar-two-vector-barred-bmhv.md) now finishes the ordinary outgoing basis change.
