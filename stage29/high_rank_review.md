# Internal review of the ordinary pair-source pole and its cograph

Reviewer: the independent `higher_rank_integral` AI workstream.
Reviewed packet: [source_pole.md](source_pole.md) and its exact source
certificate. This is an internal analytic cross-check, not external
peer review. The reviewer authored the separate higher-rank integral
packet; this note does not serve as an independent review of that packet.

## Normalization and Majorana signs

Two original Majorana vertices contribute \((1/2)^2\), and their
action expansion contributes \(1/2!\). Eight direct labelled
contractions therefore give

\[
8\times\frac12\times\frac12\times\frac1{2!}=1.
\]

The opposite source momenta supply a minus sign and the two propagator
phases supply another. The direct numerator has positive sign. Exchanging
the two complete external Grassmann slots gives the negative crossed
tensor. This agrees with the direct/crossed colour rows in the packet.
The tensor pole is exactly

\[
\frac1d\frac{d\Gamma(\epsilon)}4
=\frac{\Gamma(\epsilon)}4,
\]

so the overall ordered-colour residue is
\(g^2/(64\pi^2\epsilon)\). There is no unaccounted Majorana factor
of two in the displayed amputated source tensor.

As a separate normalization check, direct multiplication of the original
four barred gamma matrices gives, for all source and output indices,

\[
\sum_{\mu,\nu=1}^{4}
 [e_{\bar\lambda_{\dot a}}^T\gamma_\nu\gamma_\mu]_c
 [e_{\bar\lambda_{\dot b}}^T\gamma_\nu\gamma_\mu]_d
=8\epsilon_{\dot a\dot b}\epsilon_{\dot c\dot d}
\]

on the dotted output block, with all other barred-only blocks zero.
Multiplication by the tensor residue \(1/4\) gives the coefficient
\(2\) in the physical-output check. This multiplication used only the
original gamma matrices and epsilon tensors, not the original Wick
engine or the source-pole code.

## Open evanescent terms and strict subtraction

Expanding both open two-gamma words by the Clifford relation gives

\[
\sum_{m,n}\Gamma^m\Gamma^n\otimes\Gamma_m\Gamma_n
=(d-4)1\otimes1
+\sum_{m,n}\Gamma^{[mn]}\otimes\Gamma_{[mn]}.
\]

The mixed metric/blade terms vanish by symmetric–antisymmetric index
contraction. Only the first displayed term has an explicit scalar factor
\(d-4=-2\epsilon\). Consequently the subtraction of that scalar
inside equation (5) of the source-pole packet is exactly strict minimal
subtraction in the stated regular open basis. The rank-one and rank-two
open tensors cannot be removed on this ground.

Reversing the second word, as the original action-breaking triangle in
the separate higher-rank witness requires, gives

\[
\sum_{m,n}\Gamma^m\Gamma^n\otimes\Gamma_n\Gamma_m
=(d-4)1\otimes1
-\sum_{m,n}\Gamma^{[mn]}\otimes\Gamma_{[mn]}.
\]

Its original numerator coefficient is \(-1/4\), so the retained
rank-two pole again has coefficient \(+1/4\). This agrees with the
same-order pair-source calculation. The counterterm carries the
opposite sign.

After one further original hatted slash is sewn on each side, the
rank-two terms give rank-three bilinears; their other terms have rank
one and vanish by the commuting-state transpose identity. Thus the
source-pole packet and the independently integrated witness agree on
both the tensor that must survive and its sign. Taking physical external
state pairings before that sewing would not pass this check.

## Assessment

No discrepancy was found in the ordered Majorana normalization, the
two colour signs, the strict-subtraction scalar term, or the open
rank-two coefficient. The result completes this specified ordinary
one-loop source pole. It does not fix finite source restoration, the
rigid-degree-one pole, the full two-loop Ward sum, or the physical
Noether-current normalization.
