# Explicit hatted incoming and outgoing source balance

In the fixed physical-projected Majorana BMHV prescription,
consider the open source
\[
 -\tfrac14\big((\nabla_{+\dot1}\widehat f)_A\widehat f_B
                    -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\big).
\]
This is a comparison of the **unmarked** explicit \(d-4\) pieces
of the sources at order \(tg^3/(4\pi)^2\), not the marked
supersymmetry-breaking insertion and not the renormalized \(s_1\).
Each explicit hatted-trace coefficient is paired with the UV radial
residue before multiplying by \(-2\) in \(d=4-2\epsilon\).

The incoming bare antifield and outgoing rigid and shifted gauge
graphs were each integrated independently with Cartesian Taylor and
shifted-simplex loop integration. The exact graph counts are:

| Source term | Ordered records | Graph-color polynomials |
| --- | ---: | ---: |
| Incoming minus-gaugino antifield and two vectors | 8 | 20 |
| Outgoing rigid partner | 10 | 40 |
| Outgoing shifted gauge partner | 32 | 144 |

The \(tg^2\) incoming minus-gaugino-antifield/vector subgraph has
no term with an explicit hatted trace in either replay. The possible
source and rigid bulk endpoints are barred, and the valences at that
order allow no internal hatted segment bridging two mixed cubics.
This does not set its ordinary finite two-exterior amplitude to zero.

## Two longitudinal tests

Take \(C_{123}=1\) in \(SU(2)\) and input colors \((1,2)\).
Keep the gluino momentum \(q\) independent of the vector momenta
\(p_1,p_2\). Write \(q_j=q_{+\dot j}\), \(p_{ij}=(p_i)_{+\dot j}\),
\(\Delta=p_{11}p_{22}-p_{12}p_{21}\), and
\(E=q_2\bar\lambda_{\dot1}-q_1\bar\lambda_{\dot2}\).
After replacing both vector polarizations by their momenta and varying
the incoming antifield before projecting out antifields, the exact
unmarked results are:

| Source term | Exterior \((3,3,3)\) | Exterior \((1,1,3)\) |
| --- | ---: | ---: |
| Incoming antifield, after its linear BV variation | \((p_{11}-p_{21})E\Delta/6\) | \((-3q_1+5p_{11}+4p_{21})E\Delta/12\) |
| Outgoing rigid | \(\bar\lambda_{\dot1}\Delta^2/12\) | \(\bar\lambda_{\dot1}\Delta^2/48\) |
| Outgoing shifted gauge | \(0\) | \((3q_1-4p_{11}-4p_{21})E\Delta/24\) |

Setting \(q=0\) in these *local polynomials*, both the shifted gauge
and incoming antifield parts then vanish. The independently computed
[incoming connection](open-derivative-incoming-hat-connection.md)
matches the outgoing rigid partner exactly on both color tests:
the connection and rigid terms cancel in the incoming-minus-outgoing
comparison. The remaining explicit hatted source difference on this
projection equals the [incoming plain derivative](open-derivative-incoming-hat-plain.md),
including the \(\bar\lambda_{\dot1} p_{11}^2p_{22}^2\) coefficient
\(-1/20\) in the neutral test and zero in the noncommuting test.

In particular, the noncommuting value cannot account for the
\(-1/8\) coefficient in the separately computed *marked* source
normalization. This is a separation of contributions, not a proof that
\(-1/8\) survives the full finite matching. The ordinary barred finite
integrals, remaining source and bulk BV contacts, and the specified
source counterterms must still be included. See the
[barred radial finite terms](open-derivative-barred-finite-radial.md)
for why ordinary pole agreement is insufficient for that step.

The [exact checker](check-open-derivative-explicit-hat-balance.py)
compares the two integration tables before projecting and checks
source antisymmetry, exterior-vector exchange for all three newly
calculated tables, and the displayed equalities. Replay the
outgoing and incoming antifield drivers with `--hat-local` in
both integration methods. For the lower incoming
antifield/vector graph use the quadratic driver with the same option.
