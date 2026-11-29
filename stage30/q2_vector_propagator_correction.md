# Correction of the ordinary-source overall sign

The packet published in commit
`8acbf7f` used an incorrect minus sign for the one internal vector
propagator in the manual three-vertex ordinary-source attachment
calculation. The original propagator is

\[
\langle V_M^x(q)V_N^y(-q)\rangle_0
=\frac{\delta^{xy}g_{MN}}{q^2}.
\tag{1}
\]

This follows from the original Gaussian weight
\(\exp(S/\hbar)\) with vector quadratic action
\(-Vq^2V/2\), and is the literal implementation in
[stage25/bmhv.py](../stage25/bmhv.py), `Ring.propagator`,
and
[stage28/two_loop_exact_engine.py](../stage28/two_loop_exact_engine.py),
`ExactTwoLoop.prop_num`.
The corrected certificate calls the latter implementation for both
barred and hatted vector indices.

For each literal ordered attachment, the scalar factor multiplying
its Wick, momentum-reversal and colour signs is therefore

\[
(-i)^4\,(+1)\,\frac{(1/2)^3}{3!}=\frac1{48}.
\tag{2}
\]

The sums for active source pairs \((A,B),(A,E),(B,E)\),
before the final hatted Clifford reordering, are now
\((+1,-1,+1)\), replacing \((-1,+1,-1)\).
The complete displayed colour and spinor tensors are unchanged.

| Quantity | Previous prefactor | Corrected prefactor |
|---|---|---|
| Prepared ordinary source pole, outer-source equation (11) | \(+g^3(p\cdot r)/[48(16\pi^2)^2\epsilon]\) | \(-g^3(p\cdot r)/[48(16\pi^2)^2\epsilon]\) |
| Its counterterm variation, ordered \(\lambda_-^D(p)\bar\lambda^C(r)\), open-partner equation (5) | \(+ig^3(p\cdot r)/[48(16\pi^2)^2\epsilon]\) | \(-ig^3(p\cdot r)/[48(16\pi^2)^2\epsilon]\) |

The second correction also follows directly from the original
\(\Xi_4^TC_4\gamma_5=(0,-1,0,0)\) and from taking the
counterterm to be the negative of the ordinary source pole.

The positive **scalar radial residue** \(1/48\), the full
all-epsilon finite pair triangle, the graph and proper-boundary
censuses, the vanishing overlapping \(p\cdot r\) forest, and
the corrected open coloured-partner zero are unchanged.
They do not supply the missing vector-propagator sign.

The changes are confined to the literal attachment factors, the
two corresponding displayed overall signs, and explicit
propagator/sign regression checks. The original graph ledgers
retain the same decompressed records.
The correction is additive; the erroneous published convention is
documented here rather than reinterpreted as a different scheme.
