# Restoring the ordered group and potential tensors

[Kernel](README.md) · [Sparse tensor product](colour.py) · [Ordered jets](covariant.py) · [Independent holomorphic comparison](compare90.py)

## 1. One tensor along each path

Apply the signed polynomial from [opened.py](opened.py) at fixed order of the two selected roots and fixed sequence of background vertices. Attach the two internal slots at a vertex in the order that the path visits them. Use the following charge labels only to indicate a representation, its dual and the gauge space: $+1,-1,0$. The two slots at the ends of an edge have opposite charge. The ordered trilinear group tensor is

| Charges of the first internal, second internal and background slots | Tensor |
|---|---|
| $(0,0,0)$ | $g f_{ABC}$ |
| $(0,+1,-1)$ with gauge, representation and dual slots labelled $A,I,J$ | $g(\rho_A)^J{}_I$ |
| Cyclic permutation of the preceding row | same tensor with the slots permuted |
| Reversed orientation | negative |

The sign from permutations of odd *fields* has already been applied to the numerator. The table gives just the sign of the Lie action. An internal gauge edge contracts by $\kappa^{AB}$, including the outer edges on the two roots. Use canonical duality on matter edges. In particular `b` and `c` are both gauge slots, `g` is a dual slot and `f` a representation slot. A projected spinor at a gauge vertex is already included with all its component factors. With the [potential notation](../stage89/README.md#1-which-terms-to-add), the other Hessians have

| Code | Ordered internal charges | Remaining tensor |
|---|---|---|
| `D` | $-1,-1$ | $\bar W^{IJ}(\gamma)$ |
| `Y` | $+1,+1$ | $Y_{IJL}\Psi^L/3$ |
| `Z` | $+1,+1$ | $-Y_{IJL}\bar W^L(\gamma)/3$ |

If the first internal charge and the indicated background are given, each row fixes the second charge uniquely. Starting at an incoming root the entire chain is determined. This is also a direct proof that summing the species at fixed matrix order in [the degree test](PERIOD.md#1-the-cut-and-its-finite-support) never uses a cancellation between different gauge tensors.

In `Covariant(C,rho,W,Wbar,g,K,inverse)`, `C[i,j,k]` is $f_{jk}{}^i$ and `rho[i,j,k]` is $(\rho_i)^j{}_k$ in a chosen basis, both without the coupling. `K` and `inverse` are dictionaries for the metric and its inverse, defaulting to orthonormal components. Potentials are dictionaries keyed by the tuple of components in a monomial, with its actual polynomial coefficient. Partial derivatives select ordered occurrences, including repeats. A momentum on a multi-field background differentiates the whole product.

## 2. All split channels

The following constants multiply the determinant integral in [the result](README.md#1-from-the-physical-cut-to-the-holomorphic-integral) before the tensors in §1. For multiple outputs in a row the constants are in column order. They are obtained by evaluating the zeroth marked numerator at $q=s_0$ and dividing by $\det(p,k)$ in the polynomial field, followed by the three polynomial identities with arbitrary $q$.

| Ordered input | Ordered outputs | Constants |
|---|---|---|
| `cb` or `bc` | `cc` | $i$ |
| `bb` | `bc,cb,fg,gf` | $-i,i,-i\sqrt2,i\sqrt2$ |
| `bg` or `gb` | `cg,gc` | $i,-i$ |
| `bf` | `cf,fc,gD` | $i,i,\sqrt2$ |
| `fb` | `cf,fc,Dg` | $i,i,\sqrt2$ |
| `gf` or `fg` | `cc` | $-i/\sqrt2$ |
| `ff` | `Dc,cD` | $-1,1$ |

For example, in `fg` the two matter vertices both have charges $(-1,+1,0)$. Their two minus signs cancel, leaving $g^2(\rho_A)^I{}_K(\rho_B)^K{}_J$. Before summing the two output ghost assignments, the common integral for an undifferentiated pair gives $-ig^2(\rho_A\rho_B)^I{}_J\det(p,k)/(2\sqrt2)$ in loop units. The exchange of the two ghosts changes both the determinant and the odd ordering.

For comparison with the [Paper III superfield evaluator](../stage42/eft/COEFFICIENTS.md), the Stage 23 input slots in order `c,b,g,f` are
$$
 -\mathfrak c_{\rm III}^A,\qquad
 -2i\kappa^{AB}\mathfrak b_{{\rm III},B},\qquad
 \gamma_I,\qquad i\sqrt2\,\beta^I.
$$
The second identity uses the dual sign in [Stage 81](../stage81/DRESS.md) and the completed curvature, not just its field part. In the ordered holomorphic Hessian routine the vertex data are $g f_{BC}{}^A$ and $ig t_A=-g\rho_A$, and the denominator there is $32\pi^2$. Applying the four input factors and inverse output factors before comparing in $16\pi^2$ units gives [the independent component checks](check.log). The reduction of the Gaussian to the affine integral and the typed colour rule above are independent of those finite tests.
