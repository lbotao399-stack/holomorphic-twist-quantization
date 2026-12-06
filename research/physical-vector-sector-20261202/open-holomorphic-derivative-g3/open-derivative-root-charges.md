# Commuting exterior colors on an arbitrary root plane

For the first relative holomorphic covariant derivative, choose the
two input colors \(A,B\) to be an ordered orthonormal real root pair in
a compact Lie algebra. Take the three exterior colors to be commuting
Cartan generators \(H_C,H_D,H_E\), not necessarily proportional. Define
the signed root charge by
\[
 [H,A]=h(H)B,\qquad [H,B]=-h(H)A .
\]
The reference is the same color tensor contracted using \(SU(2)\)
colors \(A=1,B=2,C=D=E=3\) with \(C_{123}=1\). For each tested row the
Cartan evaluation is the \(SU(2)\) reference multiplied by
\(h(H_C)h(H_D)h(H_E)\). Since this is a color-row statement, it does
not specialize the local exterior momenta, source transfer, or spin.

The claim follows from the row shapes, checked separately below.
Every explicit metric pairing pairs an input color with an exterior
Cartan and vanishes. Of the rows with three structure constants and
no metric pairing, alternating repeated slots vanish, and a
disconnected row has an isolated vertex with two exterior Cartans.
The connected rows make a chain with two internal contractions.
If either end vertex takes two Cartans it vanishes. Otherwise one
root input goes on each end, and the three Cartan adjoint actions
act on the same real root plane by the same quarter-turn matrix
times the respective root charges. This gives the multiplier,
including the signs, even when the Cartans are distinct. The
argument is limited to the verified row shapes, not arbitrary
five-index invariant tensors.

## Exact rank-two replay

Use \(T_a=\lambda_a/2\) for the Gell-Mann matrices with real bracket
\([X,Y]_{\rm matrix}/i\); write \(H_8=\sqrt3\,T_8\). The fully lowered
structure constants involving \(H_8\) are rational; its squared norm
is 3, so each internal eighth-axis contraction supplies the inverse
metric \(1/3\). The exact checker uses signed rational sums and five
independent controls (contrasting all three positive roots).

| Root pair | Exterior Cartans in order | Multiplier |
| --- | --- | ---: |
| \(T_4,T_5\) | \(T_3,H_8,T_3+H_8\) | \(3/2\) |
| \(T_4,T_5\) | \(T_3,H_8,H_8-3T_3\) | \(0\) |
| \(T_6,T_7\) | \(T_3,H_8,T_3+H_8\) | \(-3/4\) |
| \(T_6,T_7\) | \(T_3,H_8,H_8-3T_3\) | \(-9/4\) |
| \(T_1,T_2\) | \(T_3,T_3-H_8,T_3+H_8\) | \(1\) |

The zero on the second row is root-specific. The same third
Cartan gives a nonzero contribution for the \(23\) root in the
fourth test and has charge \(-3\) on the \(12\) root.

Run the checker from this directory:
```sh
python check-open-derivative-root-charges.py \
  out/relative-general-exterior-polynomial.json \
  out/open-relative-outgoing-sum-color-polynomial.json \
  out/open-relative-incoming-antifield-color-polynomial.json \
  out/open-relative-vvv/simplex-connection.json
```
The four inputs have 28, 22, 30, and 120 records respectively
(200 total, with 78 nonzero \(SU(2)\) reference values). The first
three are grouped color rows, and the connection is a graph/color
table. This adds rank-two evidence to the commuting-color tests;
it does not test genuinely noncommuting exterior colors, the nonlinear
equation-of-motion contact from the lower antifield pole, or finite
source matching.
