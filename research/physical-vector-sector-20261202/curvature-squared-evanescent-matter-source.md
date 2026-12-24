# Literal BMHV curvature source: independent marked evanescent term

At fixed physical nonexceptional exterior \(\bar\phi(p),\Psi_L(q),J_F(-p-q)\), compute the ordinary loop with marked
\[
 E_F=\{S_d,O_{F,d}\}_d\big|_{\xi^1}-P_d,\qquad
 O_{F,d}=\tfrac14 F^a_{MN}F_a^{MN},
\]
where \(P_d\) is the **barred four-dimensional outgoing avatar** used in the [ordinary source comparison](curvature-squared-outgoing-matter-source.md). Work in the pinned sterile matter BMHV continuation, \(d=4-2\eta\), physical common gauge, and keep \(D,B',F\). This is only the *marked* BMHV part at order \(\hbar g^2\); it is not the separate bulk master defect insertion or the Costello cut. Write \(C_R\) for the matter Casimir and normalize relative to \(s_\xi\phi=+i\sqrt2\,\bar\xi\Psi_L\).

## 1. Literal mark and surviving hat placements

The [full BMHV antifield action](../../article_current/sec2_primer.tex) has
\(s_dV_M|_{\xi^1}=-i\bar\xi\gamma_M\Lambda\) for **all** \(d\)-dimensional indices. The sterile prescription keeps the scalar covariant derivative full-dimensional and the interacting matter-fermion vector vertex barred, while the gaugino covariance is full-dimensional. The quadratic literal mark is therefore the full tensor
\[
 -i K_{MN}(a,b)\bar\xi\gamma^N\Lambda,\qquad
 K_{MN}(a,b)=-a\cdot b\,\delta_{MN}+b_M a_N ,
\]
with the other slot on \(V^M\). It is separately transverse in \(a_M,b_N\), so the full-dimensional mixed \(VD\) contraction is still killed, as is any longitudinal endpoint. The same two triangles as for the barred avatar contribute: scalar-current/gauge-Yukawa and fermion-current/gauge-Yukawa. A source term cubic in vector-multiplet variables cannot supply the required exterior matter slot in a primitive of this coupling degree. The only difference is the literal tensor and gamma indices in the marked quadratic. No propagator or sterile vertex has to be added by hand.

Route \(a=k+p,\ b=q-k\), and use physical Clifford slashes \(P=\not p,\ Q=\not q,\ K=\bar{\not k}, A=\bar{\not a},B=\bar{\not b}\). Also let \(H=\hat{\not k}\), \(t=\hat k^2,\ v=\bar k^2,\ u=k^2,\ x=\bar k\cdot p,\ y=\bar k\cdot q,\ z=p\cdot q\). Thus \(\not a=A+H,\ \not b=B-H,\ H^2=t\), and \(a\cdot b=\bar a\cdot\bar b-t\). The hatted gamma commutes with \(\gamma_5\), the barred gamma anticommutes with it, and \(H\) anticommutes with all physical slashes. An odd number of barred gamma matrices in the closed sandwich between the physical ghost and left external projector vanishes. The surviving \(H^2\) terms are scalar on the hatted module; no assumption about an unpaired hatted matrix element is needed.

Use the same phases as in the ordinary source computation: \(s_dV_M=-i\bar\xi\gamma_M\Lambda\), physical gaugino covariance \(-i\not k C_d^{-1}/k^2\), and the chiral Yukawa \(+i\sqrt2\,g\) in the row \(\bar\Lambda=\Lambda^TC_d\). Those phases give the common **minus** relative to the positive stripped scalar transformation \(+i\sqrt2\bar\xi\Psi_L\), for both triangles. In the next two formulas we keep that minus outside, as was done for the barred ordinary numerators.

* **Scalar current.** Transversality reduces the full current to \(-2p_M\). The two terms of its normalized numerator are \(2(a\cdot b) P\not b-2(p\cdot b)\not a\not b\). Between the chiral endpoints \(P\not b\) reduces to \(PB\), but \(\not a\not b\) has the extra \(-t\) from the pair of hats. Subtracting the barred numerator leaves
  \[
    \delta N_S=-2t\,PB+2t(p\cdot b)=2t(PK-x+z-PQ).
  \]
  The first term is the hatted inner product in the mark, the second is the \(HH\) spinor chain. They must both be present even though transverse \(VD\) still vanishes.

* **Matter-fermion current.** The ordinary vector current and the internal sterile physical matter slash are barred. The term proportional to \(-a\cdot b\) contracts over the four barred vector-current indices, giving \(-4(a\cdot b)(\bar a\cdot\bar k)\). The other tensor term has ordered spin word \(\not b\not a\,K A\), whose same-chirality part is \((BA-t)KA\). Here the rightmost \(A\) is barred because the ordinary matter current is barred. Thus
  \[
    \delta N_F=4t(v+x)-t K A=t(3v+4x-KP).
  \]
  A computation that changes the ordinary matter current to a full-dimensional vectorlike current would not give this same avatar difference.

Both formulas have denominator \(k^2a^2b^2\). Their sum decomposes into exterior degrees \(0,1,2\) as \(3tv\), \(t(2x-KP+2PK)\), and \(2t(z-PQ)\). These are direct numerator identities at generic momenta.

## 2. Independent local extraction in two ways

For the UV jet multiply the degree-zero term by the quadratic denominator jet \(-(p^2+q^2)/u+4(x^2+y^2-xy)/u^2\), the degree-one term by \(-2(x-y)/u\), and the degree-two term by one, putting an overall \(u^{-3}\) outside. With \(h=d-4\), the requisite angular means are \(\langle t\rangle=hu/d\), \(\langle t v\rangle=4hu^2/[d(d+2)]\),
\(\langle t\,\bar k_\mu\bar k_\nu\rangle=h u^2\bar\delta_{\mu\nu}/[d(d+2)]\), and
\(\langle t v\,\bar k_\mu\bar k_\nu\rangle=6h u^3\bar\delta_{\mu\nu}/[d(d+2)(d+4)]\). Summing gives the residue multiplier at \(u^{-2}\), before the overall minus,
\[
 h\left[
  \frac{2}{d}(z-PQ)-\frac{6}{d(d+2)}(p^2-PQ)
  -\frac{12}{d(d+2)}(p^2+q^2)
  +\frac{72}{d(d+2)(d+4)}(p^2+q^2-z)\right].
\]
The bracket at \(d=4\) equals \(-3p^2/8-q^2/8+z/8-PQ/4\). Multiplying the UV pole \(1/[(4\pi)^2\eta]\) by \(h=-2\eta\) and restoring the overall minus leaves twice that bracket in the marked amplitude. The lower-degree power term is scaleless in the DR UV jet. At generic \(p,q\) the shifted propagators have separated singularities, and the evanescent part of the UV-convergent remainder vanishes; in particular no hatted infrared pole produces a second contribution.

A check without a Taylor iteration uses Feynman parameters \(x_0,x_1,x_2\) on \(k,a,b\). Shift to the centered momentum with mean \(s=-x_1p+x_2q\), and \(\Delta=x_0x_1p^2+x_0x_2q^2+x_1x_2\rho^2\), where \(\rho=p+q\). Terms odd in the centered loop variable vanish. The remaining numerator before the overall minus is
\[
 t\,[3\bar\ell^2+3s^2+2s\cdot p-\not sP+2P\not s+2(z-PQ)] .
\]
Using full-\(d\) angular moments and radial integration by parts gives
\(\int t/(\ell^2+\Delta)^3=(h/4)I_2(\Delta)\to-1/[2(4\pi)^2]\)
and
\(\int t\bar\ell^2/(\ell^2+\Delta)^3=(h/2)I_1(\Delta)\to+\Delta/(4\pi)^2\).
The latter uses the pole \(-\Delta/[(4\pi)^2\eta]\) of the massive tadpole; it is not a scaleless centered integral at generic momentum. On the normalized simplex \(\langle x_1\rangle=\langle x_2\rangle=1/3\), \(\langle x_1^2\rangle=\langle x_2^2\rangle=1/6,\ \langle x_1x_2\rangle=1/12\). With the common minus restored, the entire result is \(-3\langle\Delta\rangle+\tfrac12\langle 3s^2+2s\cdot p-\not sP+2P\not s+2(z-PQ)\rangle\) in units \((4\pi)^{-2}\). This evaluates to the same expression as the UV calculation.

## 3. Finite marked answer and use in the source comparison

In units \(\hbar g^2 C_R/(4\pi)^2\) relative to \(+i\sqrt2\,\bar\xi\Psi_L\), the ordinary **literal-minus-barred** BMHV outgoing insertion is
\[
  -\frac34 p^2-\frac14 q^2+\frac14 p\cdot q-\frac12\not p\not q
   =-\frac12\rho^2-\frac14(p^2-q^2)+\frac54 p\cdot q-\frac12\not p\not q .
\]
In particular it changes the \((- \Box J_F)\bar\phi s_\xi\phi\) coefficient by \(-1/2\), and resolves a new antisymmetric momentum coefficient that an integrated source also misses. This is an actual marked evanescent one-loop contribution, not a wavefunction effect. It can be kept as a separate direct \(\{S_d,O_d\}_d-P_d\) term, **or** included once in the ordinary literal outgoing normalization, never both. In the latter bookkeeping the earlier ordinary heat-minus-DR incoming-minus-outgoing \(\rho^2\) coefficient changes from \(55/24+\frac32\log(3/2)\) to \(43/24+\frac32\log(3/2)\). This is not a claim that the remaining bulk contact or heat cuts vanish.

[Replay](replay-curvature-squared-evanescent-source.js) verifies the literal versus barred contractions in an auxiliary signed Clifford representation, as well as the two independent moment evaluations.
