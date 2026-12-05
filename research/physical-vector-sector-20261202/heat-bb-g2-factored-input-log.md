# The factored two-field heat UV source and its nonlinear variation

In the historical standard unsplit heat scheme, combine the ordinary
two-field logarithm of the quadratic input source with the ordinary
logarithm of its cubic-source bubble. After factoring
\(g^2\log(L/t_{\min})/(4\pi)^2\), the result in the ordered
\(E_{01},E_{10}\) test is **\(-16\) times the full linear tree source**,
not merely its vector component. The tree source is
\(2\widehat f_{\rm H}^{\rm lin}(p_1)\widehat f_{\rm H}^{\rm lin}(p_2)\),
where
\(\widehat f_{\rm H}^{\rm lin}=\lambda_{\rm H}^{\ddagger-}+\tfrac i2 f_{++}^{\rm lin}\).
The factor two is the two assignments of exterior fields. This statement
includes the antifield square and both placements of the mixed term.

For the vector–antifield entry put
\(L(p,V)=i f_{++}^{\rm lin}(p,V)\).
With \(p\) in the vector slot and \(q\) in the antifield slot the
two diagram contributions are \(-2L(p,V)-4L(q,V)\) and
\(-14L(p,V)+4L(q,V)\). The sum is \(-16L(p,V)\), with no
dependence on \(q\). The normalized log/tree ratio
\(-16=-4C_{\rm adj}\) agrees with the bare BMHV two-vector pole
after stripping each scheme's own divergence. This neither equates
the regulators nor assumes their finite representatives coincide.

An independent exact replay clears denominator three and checks every
one of the 25 field pairs on the 45 integer nodes of the degree-two
simplex in the eight independent momentum components. These nodes
determine the full polynomial. Run the attached Node script with the
pinned [linear-source export](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/03eb5b8849021a12e04071c1f57f8467ea74d9e6/stage31/oneloop/out/op_b_b_pure.json)
and [cubic-source bubble export](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/03eb5b8849021a12e04071c1f57f8467ea74d9e6/stage31/oneloop/out/covariant_bb_g2_bubble.json)
as its two arguments.

## Contribution to the physical three-field input variation

For \(V_1(p_1),\bar\lambda_{\dot2}(p_2),V_0(p_3)\) with colors
\(E_{01},E_{10},E_{00}\), use \(d_i=i(p_i)_0-(p_i)_3\).
The unvaried slot is \(V_1(p_1)\), with \(L(p_1,V_1)=d_1\).
The nonlinear antifield variation is the one in the
[common coordinate dictionary](heat-bmhv-bb-g2-transport.md):
\(ig([V_{+\dot1},\bar\lambda_{\dot2}]-[V_{+\dot2},\bar\lambda_{\dot1}])\).
Here \(V_{+\dot1}=-iV_0\), so its coefficient is \(g\) times the
matrix commutator. The color trace is
\(\operatorname{tr}(E_{01}[E_{00},E_{10}])=-1\). The second
external vector cannot be the unvaried one because \(V_1\) has
vanishing \(+\dot1\) component. The nonlinear two-vector variation
creates a gauge ghost rather than a physical barred gaugino, and
the antifield square leaves an antifield.

Thus the lower logarithm supplies \(+16d_1\) in historical
\(g^3\log(L/t_{\min})/(4\pi)^2\) units, before the counterterm sign.
Together with the [five middle-slot free variations](heat-bb-g3-middle-input-log.md)
this leaves a subtotal \(+4d_1\). This subtotal is not used to
set any bulk coefficient. First/third-slot exclusions, the bulk
Ward contribution, and finite terms are not part of this replay.
