# Preserve the constant gauge-ghost shift through the heat calculation

[Why the shift is needed](../stage43/DESCENT.md#1-point-jets-at-zero-supersymmetry-ghost) · [The two-parameter gauge](GAUGES.md) · [Split heat identity](../stage81/README.md)

## 1. Rotation at finite heat time

Let $w$ be the even constant Lie algebra variable of ghost number two in [Stage 43](../stage43/SHIFT.md). Work on simultaneous constant gauge invariants, with no integration over $w$. The odd derivation $i_w$ replaces the undifferentiated gauge ghost by $w$ in Paper III, hence by $-w$ in the [Stage 23 substitution](../stage81/DRESS.md). It kills its positive derivatives. Let $R_w$ be the infinitesimal constant rotation, including the coupling $g$, of all fields, duals and the nonminimal sector. Write $H_w$ for its odd Hamiltonian, so that $\{H_w,-\}=R_w$. This is the signed Hamiltonian in the same substitution as $I$. The variation of the gauge fermion vanishes under the rotation.

In the free heat splitting, $[M,i_w]=0$ since $M$ uses only derivatives of the gauge ghost. Also $i_w H_w=0$ by $[w,w]=0$ and $M H_w=0$ by equivariance. For the canonical BV pairing,
$$
 [\Delta_K,\mathbf m_{H_w}]=-R_w,
$$
where $\mathbf m$ denotes multiplication. The superdivergence vanishes in the off-shell blocks. On the chiral field slots the generator trace has coefficient $1-2+1=0$, likewise on the conjugates. The adjoint trace vanishes by unimodularity. Equivalently use a heat profile before taking the canonical limit in this identity.

For any of the gauges of [GAUGES](GAUGES.md), apply the Wick conjugation to the multiplication alone:
$$
 B_{H_w,L}
 =e^{\hbar\partial_{\widetilde P(0,L)}}\mathbf m_{H_w}
          e^{-\hbar\partial_{\widetilde P(0,L)}}
 =\mathbf m_{H_w}+\hbar[\partial_{\widetilde P(0,L)},\mathbf m_{H_w}].
                                                                    \tag{1}
$$
To justify the lower endpoint, start at positive short time. A self-pairing is zero by the rotation trace (the adjoint or the paired representation and dual, with the signed divergence for the canonical pairing). More explicitly the chiral and antichiral free blocks have opposite representation actions, and the field-independent self-contraction of the odd $H_w$ with the even ordinary line is zero. A possible odd one-form line pairs by $G\,\partial_tG$, which changes the field grading by two, so cannot connect dual coordinates. In fact a diagonal coefficient of $G(dG)^j$ would have to preserve $\mathrm{tdeg}$ while that operator lowers it by $j+1$.

Two incident lines at $H_w$ give zero. Move the generator through the free symbols by equivariance and use the inverse pairing in the Hessian of $H_w$ to compose the two line matrices. Up to the endpoint exchange sign the result has the factor
$$
 G(dG)^j R_w\,G(dG)^k=0 .
$$
Indeed $G$ commutes with $dG$ in total degree by differentiation of $G^2=0$, and $R_w$ commutes with both. Momentum conservation at $H_w$ gives the same momentum on the two composable factors. This proves the truncation of (1) for every form component. The one-line term is a first-order variation on external fields. Its momentum is fixed by the external slot. The heat multiplier has a smooth limit on smooth inputs. As in [the dressing proof](../stage81/DRESS.md#3-why-no-power-divergence-is-lost) there is no new divergent cluster at a terminal vertex. Use the algebraic identity as the definition at zero lower time. Separate exponentials of the singular operator on arbitrary functionals are unnecessary.

On renormalized exponentials use
$$
 \mathcal Q_L=M+d+i_w+\hbar\Delta_{\widetilde K_L}
                         -\hbar^{-1}B_{H_w,L}.
$$
Conjugation by the heat operator, or the commutator of the two terms in (1), gives
$$
 \mathcal Q_L^2=R_w,\qquad
 \mathcal Q_L\mathcal Z_L(I)
   =d\mathcal Z_{L,I}\big((d+D_{\rm loc})(I)+i_w I-H_w\big).
$$
Here $\mathcal Z_L=e^{\widetilde W_L/\hbar}$ and $d$ in the first parenthesis differentiates the parameters. Wick rotations commute with $R_w$. Translation by the constant ghost differentiates the source and all its counterterms, with the same signs in every forest. The term with $H_w$ follows from the terminal-vertex identity. These statements use the common minimal prescription. A finite local chart change pushes forward the **entire** right-hand side. It need not commute separately with $i_w$. On the invariant subalgebra the square is zero.

At tree level the usual input with the constant shift includes $(R_w\mathfrak c')_A B'^{\ddagger A}$ integrated over spacetime, in the same action convention. Its free variation is the rotation Hamiltonian of the nonminimal pair. The shift of the interaction supplies the minimal rotation. This is why the antighost and multiplier must be included even in a comparison intended only for matter operators.

## 2. Endpoints and homotopy

For a solution, normalize $\mathcal Q_L$ on its exponential. The multiplication in (1) cancels from the normalized differential. The extra terms in the scale tangent are precisely
$$
 i_w-[\partial_{\widetilde P(0,L)},\mathbf m_{H_w}] .
$$
The one-form component of the second term is part of the effective connection in [SCALE (1)](SCALE.md#1-follow-the-renormalized-action-on-the-whole-interval). The corresponding local tangent uses the shifted master field above. The homotopy argument is unchanged since the two family squares vanish on invariants. The standard dressing commutes with $i_w$ and carries $H_w$ to itself by equivariance and preservation of the pairing.

At the split endpoint the symplectic projector commutes with $R_w$ and the shift preserves the retained sector. It has no complementary component because only the constant undifferentiated ghost shifts. The Hamiltonian is the sum of the two block Hamiltonians. Apply $p_L=\pi e^{\hbar\partial_{A_L}}$ of Stage 81 to (1). The combined acyclic line is $A_0$ after the cancellation of $-A_L$. The complementary rotation vertex has no two-line contribution by $h^2=0$ and no self-line by the same trace. At least one complementary external slot remains and is killed by $\pi$. Thus
$$
 p_L B_{H_w,L}^{S}=B_{H_{w,\rm red},L}^{H}p_L,\qquad
 p_L\mathcal Q_L^S=\mathcal Q_L^H p_L .
$$
Here $H_{w,\rm red}$ generates the rotation of the retained multiplets. This proves the full sourced comparison in the shifted equation, including the defect if a zero has not been restored. The inverse of [Stage 81 (2)](../stage81/HOMOTOPY.md#1-a-single-change-of-variables-at-every-source-degree) uses $M+i_w$ for the leading differential on the positive count. Its anticommutator with the count homotopy is unchanged, because $i_w$ acts on the retained ghost only. Rotation corrections start in positive interaction order.

Use the original physical differential with variable commuting supersymmetry ghost to extract the charge. No continuation of the split gauge to a vanishing supersymmetry ghost has been used.
