# The g² ordinary vector-antifield and auxiliary-antifield partners

These are incoming ordinary one-loop source diagrams of the contracted two-curvature insertion in physical Majorana BMHV. The external slots are ordered physical gluino first and odd antifield second, and the source transfer is not set to zero. The fixed rigid spinor is the same as in the [auxiliary source](bmhv-bb-g2-ordinary-auxiliary-antifield-source.md). The calculation concerns the candidate two-rigid-ghost Ward row, not the complete row.

The vector-antifield loop has the curvature-curvature source, ordinary $V\lambda\lambda$, ordinary $V^\ddagger[V,c]$, and the shifted quadratic antighost–gluino mixing. The mixing gives four propagators with one repeated loop route. The gluino is exterior at the ordinary gluino–vector vertex, and the vector antifield is exterior at the $V^\ddagger[V,c]$ vertex. Exhausting the cycle permutations gives eight barred and sixteen local BMHV attachments. Sew the external vector-antifield slot to the unscaled linear curvature vertex in $s_0\lambda_+$, with physical vector momentum $-q$, where $q$ flows into the exterior antifield slot of the source loop. In terms of $\Sigma^{\mu\nu}=[\bar\gamma^\mu,\bar\gamma^\nu]/4$ and $\xi=t\xi_0$, the spin row is $-2q_\mu(\Sigma^{\mu\nu}\xi_0)_+$. It is transverse and is derived directly from the linear field strength, not from a nonlocal Ward cancellation. The calculation also retains the minus curvature row in its two numerical probes.

## Exact numerator and dimensional reduction

For each of the two ordered route sets, write $P_{\mathrm{auxiliary}}$ for the barred primitive auxiliary-antifield numerator and $P_{\mathrm{vector}}$ for the barred vector-antifield numerator after contraction with that unscaled plus curvature row. These denote the same signed source normalization and matched exterior spin component. If $r$ is the repeated shift, the direct polynomial replay with independent four-component $p$ and $q$ verifies
```text
2 P_vector = (barred loop momentum + r)^2 P_auxiliary
```
route by route, including all four gluino components. The two undotted components are zero and the other components are nontrivial. This comparison is before inserting the BV antibracket sign.

The repeated propagator is $d$-dimensional. Replacing the barred squared factor by its full inverse propagator introduces a term with the hatted loop norm squared times $P_{\mathrm{auxiliary}}$. Its possible finite residue comes only from the angular trace of the homogeneous quadratic loop part of $P_{\mathrm{auxiliary}}$. This trace vanishes as a symbolic polynomial for both routes. The remaining hatted integrals have no ultraviolet pole and no soft pole at nonexceptional Euclidean momenta, so this replacement gives no extra finite contribution. A separate local BMHV computation with symbolic exterior momenta finds zero ordinary pole and zero explicit evanescent finite coefficient for both partners. Thus twice the unscaled plus-curvature vector-antifield contribution equals the primitive auxiliary contribution in the finite integral, at arbitrary nonexceptional physical momenta in this channel. The minus-curvature replacement does not obey this same identity.

For two concrete momentum pairs, the scalar reductions for both spin rows were also checked by direct parameter integration of all sixteen nonzero routed numerators, retaining the doubled inverse propagator. The quartic angular double trace vanishes exactly in every numerator. The maximal numerical discrepancy is below $2.7\times10^{-14}$. This check does not infer an amplitude from the symbolic identity.

## Relative sign within the two 1PI source sewings

In the signed $e^S$ convention $s_0\Phi^\ddagger=-\delta_R S/\delta\Phi$ for the even fields $D,V_\mu$. Both relevant action terms are even in their gluino-antifield factor. Differentiating them yields the minus sign on each antifield replacement; moving the odd differential through the first exterior gluino gives the second minus sign. The surviving coefficient attached to $\lambda^{\ddagger+}$ is therefore $(\xi_0)_+=-1$ for the auxiliary primitive contribution and $+1$ multiplying the unscaled curvature-row result for the vector-antifield contribution. The sum of **these two 1PI sewings** is minus one half the primitive auxiliary contribution in the signed source normalization. This sum is nonlocal and is not the coefficient of a local $s_1(bb)$ term.

The oriented linear reducible attachment has the numerator identity recorded separately in the auxiliary note. Its coefficient in the full Ward expansion, the two exterior gluino-antifield source partners, and the bulk/restoring contributions are not included in the above two-term subtotal.

    OPENBLAS_NUM_THREADS=1 python check-bb-g2-ordinary-vector-antifield-curvature-sewing.py --all-spins
    OPENBLAS_NUM_THREADS=1 python check-bb-g2-ordinary-vector-antifield-curvature-direct.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g2-ordinary-auxiliary-vector-numerator-identity.py

[Formal equality receipt](out/bb-g2-ordinary-auxiliary-vector-numerator-identity.json) · [Exact projected amplitudes](out/bb-g2-ordinary-vector-antifield-curvature-summary.json) · [Independent quadrature](out/bb-g2-ordinary-vector-antifield-curvature-direct.json).
