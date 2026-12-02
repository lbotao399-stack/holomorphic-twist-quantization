# Exact two-edge flow benchmark and the marked shell endpoint test

Retain the pure-SYM standard gauge and subtractions of the [scalar-source scale check](scalar-source-antifield-eom-scale-check.md). This records an exact scale-flow test, not a change to the calculated one-loop differential.

## Ordinary quadratic bubble at arbitrary Euclidean momentum

For exterior momentum \(p\), use the renormalized two-edge scalar bubble
\[
 I^R(L,p)=\lim_{\varepsilon\downarrow0}\frac{1}{(4\pi)^2}
 \left[\int_\varepsilon^L\frac{dt\,ds}{(t+s)^2}\exp\left(-\frac{ts}{t+s}p^2\right)
       -\log\frac1{\varepsilon\mu^2}\right],
\]
where the double integral is over the square. The upper derivative hits either face. For fixed \(p,\mu\) it gives
\[
 (4\pi)^2\partial_{\log L}I^R=2L\int_0^L\frac{ds}{(L+s)^2}
            e^{-\frac{Ls}{L+s}p^2}=2\int_0^{1/2}e^{-Lp^2u}\,du.
\]
The variable in the last integral is \(u=s/(L+s)\). Set \(z=Lp^2/2\), \(f(z)=(1-e^{-z})/z\), and \(\operatorname{Ein}(z)=\int_0^z(1-e^{-v})\,dv/v\), with \(f(0)=1\). Then
\[
 (4\pi)^2 I^R=\log(L\mu^2/4)+1-\operatorname{Ein}(z)-f(z),
 \qquad (4\pi)^2\partial_{\log L}I^R=f(z).
\]
Indeed \(zf'(z)=e^{-z}-f(z)\), so the right-hand side has the required upper derivative; it is anchored at \(Lp^2\downarrow0\) by \(I^R(L,0)=(4\pi)^{-2}\log(L\mu^2/4)\). The first correction is \(-Lp^2/4\). For \(p^2>0\), use \(\operatorname{Ein}(z)=\gamma_E+\log z+\int_z^\infty e^{-v}\,dv/v\) to obtain the limit \((4\pi)^2 I^R(\infty,p)=\log(\mu^2/p^2)+1-\gamma_E-\log2\). This gives the previous heat-minus-BMHV shift \(-(\gamma_E+1+\log2)/(4\pi)^2\). It does not identify the \(p=0\) Taylor value at finite \(L\) with the singular \(p\to0\) value after taking \(L\to\infty\).

The [corrected B0 graph](rigid-transverse-ward-b0-correction.md) multiplies this bubble by its \(\frac12\gamma_\mu\not p\) tensor in the trace-color normalization. Its quadratic form factor is unchanged by inverse tree substitution: the linear part of the substitution is the identity and the one-loop one-point function vanishes. A contact BV pairing transmits this form factor; it does not make the one-loop quadratic functional polynomial. The independent local finite action remains distinct.

## Exact mixed old-edge/shell identities in the first jet

Write \(u=k^2\), \(h(u)=1-e^{-Lu}\) after the UV limit of the ordinary edge profile, and \(D_L=L\partial_L\). This UV limit is applied **after** taking the derivative of the subtracted logarithm. For a three-edge Taylor term \(h^3\,du/u\), any one marked shell contributes
\[
 \int_0^\infty h^2 (D_L h)\frac{du}{u}
 =\int_0^\infty (1-e^{-x})^2e^{-x}\,dx
 =1-\frac22+\frac13=\frac13,\qquad x=Lu .
\]
The derivative acts on all three original edges, giving the unit slope of the \(\log L\) term. No cancellation of an ordinary numerator removes an original edge profile.

There is a separate mixed-profile check when an original edge has been differentiated in exterior momentum: its radial integral is proportional to \(\int h^2h'\,du\), where \(h'=\partial_u h\). If the shell differentiates one of the other two factors, their combined contribution is
\[
 \int_0^\infty 2 h (D_Lh)h'\,du
 =2\int_0^\infty x(e^{-2x}-e^{-3x})\,dx
 =\frac5{18}.
\]
If it hits the momentum-differentiated edge, the contribution is instead
\[
 \int_0^\infty h^2 (D_L h')\,du
 =\int_0^\infty (1-e^{-x})^2(1-x)e^{-x}\,dx=-\frac5{18}.
\]
Here \(\int_0^\infty e^{-nx}\,dx=1/n\) and its \(n\)-derivative give both values. The shell contributions sum to zero, as the endpoint identity requires. Treating the momentum-differentiated profile as independent of the shell would leave a spurious slope. These controls apply to the primitive ordinary three-edge terms, not to an additional graph in the full source-pair flow.

To distinguish the two residual tensors without putting an exterior field on shell, take \(p=e_1,\ q=e_2\) for an orthonormal physical frame and antisymmetrize in \(q\). In the current raw first jet, a transverse \(V=e_3\) gives \(-\gamma_3\gamma_2/2\), and a transverse \(V=e_2\) gives \(-3I/2\), both in \(g^2\operatorname{tr}_{\rm ad}(T^bT^d)/(4\pi)^2\) units. Their difference after projecting out the measured equation-of-motion coefficient isolates the independent scalar slot. The fixed flowed Bogoliubov prescription implies scale independence of the reconstructed local differential; these raw slopes therefore warrant a check of the source transport or primitive Wick coefficients, not a scale-dependent finite counterterm fitted by hand.
