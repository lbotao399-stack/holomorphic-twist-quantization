# Vector-containing input: curvature squared into the gaugino kinetic operator

Pure massless \(\mathcal N=1\) SYM; one ordinary one-loop source-renormalization entry at order \(g^2\), with all rigid ghosts zero. Use \(O_F=\tfrac14 F_{MN}^a F^{a,MN}\) in the literal \(d\)-dimensional real-adjoint BMHV continuation and its physical four-dimensional Costello counterpart. Insert its source at zero momentum; keep two external Majorana gauginos at \(p,-p\) with \(p^2>0\). Normalize the amplitude relative to the tree kinetic kernel \(\tfrac12\Lambda^T C i\not p\,\Lambda\), with \(C\) the Majorana pairing. Set \(C_A>0\) by \(\sum_a T^aT^a=-C_A I\). This is a vector-containing **incoming** source, a first entry of its mixing matrix, not \(s_1O_F\).

The one-loop 1PI topology is the ordinary gaugino self-energy graph, with the quadratic \(O_F\) insertion splitting its vector edge. Both exterior gauginos must be at ordinary gaugino–vector vertices in a bridgeless graph. A cubic \(O_F\) plus one ordinary cubic would put both exterior gauginos at the same vertex and leave a bridge to an all-vector source tadpole; its color trace also vanishes. The quartic source has no spinor endpoints. Neither nonminimal ghosts nor \(D\) can join this 1PI topology in pure SYM; the \(VV\) covariance is the same along the covariant heat-gauge interpolation at rigid ghosts zero.

## 1. Wick sign and ordered numerator

The source changes the vector inverse kinetic operator by \(\ell^2\delta_{\mu\nu}-\ell_\mu\ell_\nu\), with the gauge-fixing term held fixed. One cannot replace this by \(\ell^2\delta_{\mu\nu}\). Differentiating the vector covariance inserts \(-P_V(\ell)(\ell^2\delta-\ell\ell)P_V(\ell)\) in the self-energy graph. In heat this is a graph insertion, not a prescription to take the derivative of a newly defined cutoff; the two vector factors are kept independently. The [unmarked self-energy](scalar-source-input-matching.md#3-gaugino-kinetic-coordinates-at-the-same-subtraction-scale) has spin chain \(-ig^2C_A\gamma^M\not k\gamma_M\) for \(k=p-\ell\), from the two skew Majorana cross terms and the internal kinetic inverse. Thus the marked action carries \(+ig^2C_A\) times the chain
\[
 \gamma^M\not k\gamma_M-\frac{\not\ell\not k\not\ell}{\ell^2}
 = (3-d)\not p+(d-1)\not\ell
   -2\frac{p\cdot\ell}{\ell^2}\not\ell
 =:N_d(\ell,p).
\]
There is no additional orientation factor in the kinetic half-bilinear. The scalar denominators after numerator reduction are \(\ell^2 k^2\). In heat the original graph multiplies this by \(e^{-\varepsilon(2\ell^2+k^2)}\) at infinite upper time, not by the unmarked two-factor profile.

## 2. Exact DR graph: zero, before any finite normalization

Put \(d=4-2e\). In the common dimensionally continued measure \(\mu^{2e}d^d\ell/(2\pi)^d\), write \(I_{11}(p)\) for the integral of \(1/(\ell^2 k^2)\). Use \(2p\cdot\ell=\ell^2+p^2-k^2\), the symmetric vector bubble \(\int \not\ell/(\ell^2 k^2)=\not p I_{11}/2\), and \(\int\not\ell/\ell^4=0\). The stripped graph reduces to
\[
 (4-d)\not p\,I_{11}/2-\int\frac{p^2\not\ell}{(\ell^2)^2 k^2}.
\]
The last integral is exactly \(e\,\not p\, I_{11}\): combine the denominators with \(2\int_0^1x\,dx\), shift \(\ell\mapsto\ell+(1-x)p\) in the numerator, and integrate the cubic denominator,
\[
 \int\frac{p^2\not\ell}{(\ell^2)^2 k^2}
 =\frac{\mu^{2e}\not p}{(4\pi)^{2-e}(p^2)^e}
   \Gamma(1+e)\int_0^1[x(1-x)]^{-e}dx.
\]
The scalar bubble has the same expression without \(\not p\) and with \(\Gamma(e)\) instead. Since \(\Gamma(1+e)=e\Gamma(e)\), the marked BMHV graph is identically zero in \(d\), including its UV pole and finite coefficient. No projection to barred loop momenta or premature \(d=4\) Dirac identity was used.

## 3. Costello heat graph: a nonzero rational contact

Use an auxiliary \(|\ell|\ge M\) mask on the large-momentum Taylor term only. At fixed \(p^2>0\) the original numerator is at worst angularly bounded near \(\ell=0\) and vanishes linearly near \(k=0\); the original integrals have no massless IR pole. The tail after subtracting the first jet is UV integrable uniformly for the difference. Gaussian derivatives are bounded by powers of \(|\ell|^{-1}\) of the corresponding Taylor order times uniformly bounded polynomials of \(\sqrt{\varepsilon}|\ell|\) with Gaussian damping. Therefore the heat-minus-DR difference is just the difference in the masked local jet, and \(M\) cancels.

At \(p=0\) the reduced odd numerator is \((d-1)\not\ell\). The explicit \(p\) term contributes \((3-d-2/d)\not p\) to the angular first jet at \(1/(\ell^2)^2\). The shifted denominator adds \(2(d-1)\not p/d\), so the undamped first-jet coefficient is \(U(d)=5-d-4/d\). In particular \(U(4)=0\) and \(\partial_d U(4)=-3/4\). The masked DR radial integral has UV pole \(1/[(4\pi)^2e]\). Its evanescent numerator supplies the finite part \(-2\partial_d U(4)=+3/2\) in units \((4\pi)^{-2}\). The finite constant of the undifferentiated heat profile drops out because \(U(4)=0\).

The differentiated heat factor, however, is \(2\varepsilon(\ell\cdot p)e^{-3\varepsilon\ell^2}\). Contracting it against \(3\not\ell\) and angular averaging gives \(\tfrac32\varepsilon\not p\) times the radial integral of \(e^{-3\varepsilon\ell^2}/\ell^2\), which is \(1/[(4\pi)^2 3\varepsilon]\). This contributes \(+1/2\). Thus
\[
 \boxed{\text{heat minus BMHV}
   =-\frac{g^2 C_A}{(4\pi)^2}
            \,\frac12\Lambda^T C i\not p\,\Lambda}
\]
with the overall \(\hbar\) and source coefficient understood. In particular the heat graph is nonzero although the BMHV graph vanishes exactly. This is a finite, local mixing with the gaugino kinetic operator in the particular integrated-source normalization; it is not a physical anomaly. Finite source matching can absorb it. Because the marked \(O_F\) has no tree two-gaugino term, a one-loop gaugino wavefunction rescaling alone cannot remove this off-diagonal mixing. Arbitrary source momentum is needed for its independent total-derivative rows. This calculation does not include \(s_1O_F\), the map on \(s_0O_F\), or the full curvature-squared mixing matrix.

The companion four-dimensional radial/angular integration is a numerical check on the individual heat graph; the boxed coefficient is derived analytically above.
