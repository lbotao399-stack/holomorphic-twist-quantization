# Ordinary auxiliary-antifield partner of the contracted bb source

This is the first direct source-side calculation in the exterior auxiliary-antifield lane. It is not the integrated bulk master-equation defect, and it is not the full rigid-degree-two source Ward sum. In particular, the previously vanishing bulk auxiliary-antifield defect does not imply a vanishing ordinary source amplitude.

Use the physical Majorana BMHV Lorenz–Feynman convention, with `d = 4 - 2 epsilon` and the same fixed chiral spinor as the [restoration calculation](bmhv-bb-xi2-plus-antifield-restoration.md). The two exterior slots are the physical gaugino and the odd, unpropagated auxiliary antifield $D^\ddagger$, kept in that order. The rigid degree is one and the coupling order is $g^2$. The primitive loop has a two-linear-curvature source, an ordinary $V\lambda\lambda$ vertex and the rigid vertex $-g D^{\ddagger A}F_{ABC} V_M^B\bar\xi\gamma_5\gamma^M\lambda^C$. The gluino leaves the ordinary vertex, while the auxiliary antifield leaves the rigid vertex. The two gauge propagators end at the composite insertion; the other propagator is a gaugino.

Both cyclic orders were contracted independently, with four ordered Wick attachments per order, including four candidate local attachments in the BMHV replay. The unpropagated antifields in the source itself cannot provide this exterior species. With a nonlinear curvature source and only the rigid cubic vertex, the source cannot supply either of the required exterior species. The linear rigid vertex with $D^\ddagger\partial\lambda$ is not a primitive cycle and is excluded here, not inferred to vanish. It requires a separate reducible-source analysis.

At each of the two nonexceptional off-shell momenta the plus and minus undotted exterior gaugino components vanish in both cyclic orders. Both barred components have a nonzero finite expression; each order has zero ordinary pole and zero explicit evanescent finite remainder. For example, with momenta $(1,0,2,0)$ on the exterior dotted component 1 and $(0,1,0,1)$ on the auxiliary antifield, the sum of the two ordinary amplitudes in the signed-source convention is
```text
(-3/5 - i) T(2,5,7)
- 2/5 - log(2)/5 + log(5)/5
- i log(5)/2 - i log(2)/5 + 7 i log(7)/10 .
```
Here $T(2,5,7)$ is the unit-power massless scalar triangle with the indicated three squared virtualities, normalized as in the tensor reducer. The common factor $t g^2/(4\pi)^2$ is removed. The receipt preserves the signed-source convention, before converting to the literal operator.

The routed numerator of every nonzero packet has degree two and is exactly harmonic in its four barred loop components. Thus the potentially logarithmic angular trace vanishes without mixing the two cyclic orders. Independent, unpinched Cartesian simplex integration agrees with the reduced expression in all eight nonzero packets (maximum absolute numerical difference below $1.1\times 10^{-15}$ in the indicated normalizations). This verifies the integration and excludes a spurious triangle coefficient from the master reduction.

The auxiliary antifield can be replaced by the rigid part of its classical BV variation, which selects the plus gaugino antifield on this chiral ray. That produces a candidate term in the rigid-degree-two Ward sum, not a claim of a nonzero final local plus-antifield term. In particular the ordinary nonlinear auxiliary partner, the linear auxiliary attachment, the vector-antifield companion, and the remaining bulk/restoring terms must be kept separate until the full cancellation is checked.

    OPENBLAS_NUM_THREADS=1 python replay-bb-g2-ordinary-auxiliary-antifield-source.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g2-ordinary-auxiliary-source-direct.py

[Exact routed coefficients](out/bb-g2-ordinary-auxiliary-antifield-source.json) · [Independent parameter check](out/bb-g2-ordinary-auxiliary-source-direct.json).

## Oriented linear auxiliary attachment

There is a direct independent check on the reducible auxiliary attachment. For physical connector momentum $q$, use the convention in which the derivative at the auxiliary vertex carries $-q$; its row is $i\xi_0^T C_4\gamma_5\slashed q$. The barred propagator numerator is $i\slashed q C_4^{-1}$. Multiplication of the row and propagator in either orientation gives $q^2\xi_0$ (transposed as required). This is a symbolic two-sided identity for all four components, tested with independent symbolic $q_\mu$; it is not a scalar substitution at the two probe momenta.

Replacing the second gluino of the ordinary two-gluino source by this spinor reproduces the barred primitive auxiliary numerator. At the vertex, the two ordinary Majorana placements each give one half of the same signed color row: changing the color order of the second placement gives the minus sign, and moving the odd exterior slot past the surviving gluino in the first placement gives the other minus sign. The remaining spin row equals the required row since $C_4\bar\gamma^\mu$ is symmetric and $\xi_0^T C_4\gamma_5=\xi_0^T C_4$. This explains the equality of the barred tensors before choosing kinematics, with the same orientation and exterior order. The replay independently confirms exact route-by-route numerator equality on both probe momenta in all four exterior spin components. The separate BMHV local check of the linear attachment also gives zero pole and zero explicit evanescent finite contribution in these projections.

This is a connector and numerator identity, not a determination of the relative coefficient with which the linear reducible and nonlinear primitive pieces appear in the full composite BV Ward equation. That relative coefficient has to be fixed in the source Ward expansion, along with the vector-antifield and restoring terms.

    OPENBLAS_NUM_THREADS=1 python check-bb-g2-ordinary-auxiliary-linear-sewing.py

[Oriented connector receipt](out/bb-g2-ordinary-auxiliary-linear-sewing.json).
