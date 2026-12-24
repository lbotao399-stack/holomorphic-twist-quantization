# Projected renormalized one-loop s₁ at the open-color g⁴ probe

This calculation fixes the same prescription as the [cubic projection](open-derivative-g3-projected-counterterms.md): uniform MS-bar, strictly barred local lifts of all pole residues, the manuscript's particular bulk supersymmetry-restoring counterterm, and no optional finite redefinitions of the action or either source. The insertion is the actual relative holomorphic covariant derivative of two BV-completed `b` factors. All claims below are at the [fixed physical off-shell SU(2) projection](open-derivative-g4-complete-primitive-marked.md).

The [ordinary Ward calculation](open-derivative-g4-ordinary-bulk.md) closes before reading the independent marked value. Here, the incoming and outgoing poles are taken from their separately computed ordinary amplitudes. The action contribution is constructed independently from the tree source sewings and from the [pinned action counterterm](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex), rather than inferred from the bulk loop.

## Independent tree brackets

In units of the common MS-bar coefficient times the adjoint Casimir, the coupling, gauge field, shifted gauge antifield and Majorana gluino rescalings are respectively `-3/2`, `+1/2`, `-1/2`, and `-1/2`. The two-point Euler and rigid pairings therefore each have a relative coefficient of `-1`; the cubic Majorana Euler pairing has a relative coefficient of `-2`. The two Majorana slot orderings of the cubic tree are evaluated with their Grassmann and color signs. No local dimension-four four-leg vertex can contribute here: two gluinos and two vectors already have dimension five, as does a vector antifield, a gluino, a vector and one rigid ghost of dimension minus one-half. The cubic rigid tree consequently vanishes as well. The pole contributions of the independently evaluated bulk loops were checked against the action terms only after evaluating these tree maps.

| Counterterm bracket | Signed coefficient of the common MS-bar factor |
|---|---:|
| Incoming source | -25/2 - 14i |
| Action: two-point Euler | 4 - 4i |
| Action: two-point rigid | 2 + 2i |
| Action: cubic Euler, spectator slots 1 and 2 | 12 - 8i |
| Action: cubic Euler, spectator slots 1 and 3 | -12 + 20i |
| Action: all other projected tree slots | 0 |
| Subtraction of outgoing-source counterterm | 13/2 + 4i |
| **Total** | **0** |

The table is in signed curvature units of `g^4/(4π)^2` with unit rigid coefficient. Each local pole tensor is strictly barred. The tree pairing is performed with four-dimensional spinor and vector indices and ordinary finite color sums, so the common MS-bar constant cancels with the pole and there is no implicit hatted trace multiplying it. For the particular finite restoration, the action terms depend only on the vector and the Majorana antifield, as does the source. Neither depends on the other's conjugate variable. The direct antibracket is zero. This does not equate the direct bracket with the separate bulk symmetry-restoration identity; the reducible breaking bridges belong to that identity, outside the projected 1PI extraction. The [receipt](open-derivative-g4-projected-counterterms.json) also records the response to independent scalar evanescent lifts of the three pole tensors: equal lifts give zero, while independently changing them need not leave the finite representative fixed.

Thus the literal two-`b` finite result in this prescribed projected representative is
`(-479/96 - 391i/96) g^4/(4π)^2`, equal to the independently computed primitive marked result. This does not establish a general-momentum tensor identity or the ghost and antifield output components.

```sh
OPENBLAS_NUM_THREADS=1 python check-open-derivative-g4-projected-counterterms.py out/g4-ct.json
```
