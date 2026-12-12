# Explicit hatted-vector finite term of the incoming plain derivative

This completes the explicit hatted-vector part of the \(g^3\)
incoming three-vector source, together with the [connection
part](open-derivative-incoming-hat-connection.md). Use the same
physical source normalization as in the [ordinary-pole
calculation](open-derivative-incoming-vector-full-pole.md).
The two nonzero plain families have either two cubic or three cubic
Yang–Mills vertices. The hatted line may be joined directly between
the two mixed cubic vertices, or traverse the third cubic along a
segment with barred derivative and two hatted vector slots. That
segment still has one transverse trace, not two. The code contracts
the transverse labels before selecting the coefficient of \(d-4\).
Multiplying by its UV pole gives the finite term. All other ordinary
vertex sequences vanish in this hatted projection.

The two radial integrations agree exactly: 30 primitive records
and 108 graph/color polynomials (18 raw summed tensors, 36 trace
words). The [exact checker](check-open-derivative-incoming-hat-plain.py)
tests source antisymmetry, all exterior permutations, and two
longitudinal projections. The five rank-two color controls pass
all 108 graph/color records.

For a finite diagnostic, take the rigid variation of vector slot 0,
set its output gluino momentum \(q=0\) in the local polynomial, and
replace both remaining polarizations by the respective momenta.
Write \(p_{ij}=(p_i)_{+\dot j}\) and
\(\Delta=p_{11}p_{22}-p_{12}p_{21}\). For inputs \((1,2)\), and
neutral exterior \((3,3,3)\) with \(C_{123}=1\) in \(SU(2)\),
the plain part is
\[
 \frac{\Delta}{60}
 \left[
 \bar\lambda_{\dot1}(p_{11}p_{12}-p_{21}p_{22}-3\Delta)
 +\bar\lambda_{\dot2}(p_{21}^2-p_{11}^2)
 \right].
\]
For exterior \((1,1,3)\) it is
\[
 -\frac{\Delta}{240}
 \left[
 \bar\lambda_{\dot1}(p_{11}p_{12}-p_{12}p_{21}+6p_{21}p_{22})
 -\bar\lambda_{\dot2}(p_{11}^2-p_{11}p_{21}+6p_{21}^2)
 \right].
\]
The common \(t g^3/(4\pi)^2\) is stripped. Adding the corresponding
connection term shifts the \(\bar\lambda_{\dot1}\Delta^2\) term by
\(1/12\) and \(1/48\) respectively and does not make either complete
incoming hatted projection vanish. The source transfer remains
arbitrary subject to momentum conservation; \(q=0\) here acts on a
local polynomial after the integrals and is not an infrared limit.

This is only the incoming contribution from explicit hatted vector
propagation. Ordinary finite pieces, the outgoing partners, source
counterterms, and BV contacts are not included. In particular these
polynomials are not a finite violation of the renormalized Ward identity.

The [complete plain table](out/open-relative-vvv/hat-simplex-partial.json)
has SHA-256
`04ef3597697ae0947446eda4f0ab034c8cad24c39ea2870f47833bc3f2188bb2`.
With the pinned engine, run the [three-vector driver](replay-open-derivative-incoming-vector.py)
for `taylor` and `simplex`, each with
`--hat-local --part partial --bose-representative`.
