# Keeping the commuting supersymmetry ghost

[Source identities](SOURCES.md) · [Jet resolution and descent](DESCENT.md) · [Composite map](OPERATORS.md) · [Checks](tests/check_shift.py)

The fixed-ghost comparison alone does not determine a derivative at zero ghost. Here the constant shift of [the canonical branch, §17](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/9ceefd7d0595bc2720bbb65622c0f4941ef9ccde/stage41/README.md#17-constant-shifts-of-central-ghosts) is applied to **all** gauge directions, including the adjoint and nonminimal sector. We keep the shift variable throughout the descent. This removes the upper bound on the dimensions of the interactions in the old argument.

## 1. The curvature of the shifted equation

Use [Paper I](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L58-L83) with $B'$ restored before eliminating it, at $\xi^-=1$ and all other rigid ghosts zero. Work on lifted four-dimensional slots with the full dimensionally continued free inverse. Work first with every interaction slot lifted by $\sharp$. Return to the prescribed continuation by local comparison after restoring the rigid variable. The Lie algebra is compact, the symmetric cubic gauge trace vanishes, and each potential is invariant.

For an even constant adjoint variable $w^A$ of ghost number two and dimension zero, $i_w$ differentiates from the left along $\mathfrak c^A\mapsto\mathfrak c^A+w^A$ on the undifferentiated ghost. It has odd parity. Equivalently its value on $\mathfrak c^A$ is $w^A$ and on all positive jets of $\mathfrak c$ is zero. The constant infinitesimal rotation $R_w$ acts on adjoints by $gC^A{}_{BC}w^B X^C$ and on chiral matter by $-ig w^At_A$, with the dual actions on dual slots. Write its BV Hamiltonian as
$$
 H_w=\int d^4x\,(R_w\Phi)^\Lambda\Phi^\ddagger_\Lambda ,
 \qquad R_w=\{H_w,-\}.
$$
Include the ghost, antighost and multiplier. The summation is canonical evaluation on the field space. The symmetry on the variable itself is zero since $[w,w]=0$. Take invariants under simultaneous constant rotations of the fields and $w$. Then $R_w$ vanishes on this algebra.

Write $\mathcal Z$ for the full renormalized Wick exponential of [SOURCES §2](SOURCES.md), $Q$ for its exterior free differential and $B_K$ for multiplication by an integrated polynomial $K$ conjugated by the free Wick exponential. For a quadratic $K$ it stops at
$$
 B_K=K+\hbar[\partial_{P_d},K]
        +\tfrac{\hbar^2}{2}[\partial_{P_d},[\partial_{P_d},K]] .
$$
All commutators are graded. A gauge-fermion shift changes $H_w$ by the variation of the gauge fermion, zero. Thus, in coordinates where the linear gauge graph is horizontal, one factor of $H_w$ is an antifield with no Wick line. The same statement holds under linear transport of both graph and Hamiltonian. Its one-line attachments have fixed momentum on the line, so first renormalize the amplitude without this terminal insertion. There is no new loop at this vertex. The physical projection of that one line can then be taken. There is also no self-contraction. With all other source coefficients arbitrary,
$$
 -\hbar\,d\mathcal Z_{\mathcal V}(H_w)=B_{H_w}\mathcal Z(\mathcal V),
 \qquad i_w\mathcal Z(\mathcal V)=d\mathcal Z_{\mathcal V}(i_w\mathcal V).
$$
The second equality follows by differentiating the field-independent Wick rule and each forest. For the linear canonical transformation used here the shift commutes with it, since the linear change uses only derivatives of $\mathfrak c$.

On the finite external operations, conjugating $Q$ back gives $Q-\hbar\Delta_{\rm BV}$. Hence
$$
 [Q,B_K]=B_{QK}-\hbar B_{[\Delta_{\rm BV},K]}.
$$
On an operator the subscript means conjugation of that operator. We have $QH_w=0$, $[\Delta_{\rm BV},H_w]=-R_w$, and $i_wH_w=0$. The last two identities use the invariant measure and antisymmetry of the Lie bracket. Constant rotations commute with the lifted covariance. The free equation contains the ghost through derivatives only. Consequently
$$
\begin{aligned}
 (Q+i_w+\hbar^{-1}B_{H_w})^2&=R_w,\\
 (Q+i_w+\hbar^{-1}B_{H_w})\mathcal Z(\mathcal V)
 &=d\mathcal Z_{\mathcal V}
   \big(D_{\rm loc}(\mathcal V)+i_w\mathcal V-H_w\big).
\end{aligned}
$$
Here the square of $B_{H_w}$ is zero by odd multiplication. By injectivity the master field on the right has square $R_w\mathcal V$. This is the equivariant equation. We impose its zero on invariant interactions only. No constant ghost is integrated.

## 2. The extra quadratic vertex

Use the free linear part of [the canonical substitution](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/9ceefd7d0595bc2720bbb65622c0f4941ef9ccde/stage40/README.md#5-the-triangular-field-change-and-its-cotangent-lift). Take the matter signs of [current Paper I](../papers/I_dr_axiomatic/sections/s09_general.tex#L38-L54). In these coordinates a pair $(u,v)$ has $Qu=a_{uv}v$, $Qv=0$ with the following entries. Primes in this table use the free linear part only.

| $u$ | $v$ | $a_{uv}$ |
|---|---|---:|
| $V_{+\dot a}$ | $\bar\lambda_{\dot a}+\partial_{+\dot a}\mathfrak c/2$ | $-2$ |
| $\lambda_+$ | $D-i f_{+-}^{\rm lin}$ | $-1$ |
| $\phi$ | $\psi_-$ | $-i\sqrt2$ |
| $\psi_+$ | $F$ | $i\sqrt2$ |
| $\mathfrak c'$ | $B'$ | $1$ |

Let $H_{w,\rm red}$ generate rotation of the retained superfields. It is $i_w I_{\rm hol}$ for the retained interaction $I_{\rm hol}$, including the variation of both ghost slots of the gauge cubic. Introduce the integrated quadratic insertion
$$
 \chi_w=\int d^4x
 \sum_{\substack{(u,v)\\\mathrm{contractible\ pairs}}}
 a_{uv}^{-1}(R_w u)^\Lambda v^\ddagger_\Lambda .
$$
The arrow on $v^\ddagger$ is $Qv^\ddagger=(-1)^{|u|}a_{uv}u^\ddagger$. Thus
$$
 Q\chi_w=\int d^4x
 \sum_{\substack{(u,v)\\\mathrm{contractible\ pairs}}}
 \left((R_w v)^\Lambda v^\ddagger_\Lambda+
       (R_w u)^\Lambda u^\ddagger_\Lambda\right)
 =H_w-H_{w,\rm red}.
$$
Also $i_w\chi_w=\{\chi_w,\chi_w\}=0$. The signs and the nonminimal term matter in BMHV.

On the transported **linear** Lorenz–Feynman graph the duals of $\bar\lambda',\psi_-,F$ in the table vanish. For the two others differentiate the gauge fermion
$\Psi_{\rm LF}-\Psi_{\rm tw}^{(2)}$ with respect to $D',B'$. Its terms are $\tfrac12 D'{}^A\lambda_{+A}-\tfrac12\mathfrak c'_A B'^A$. This gives
$$
 D'^\ddagger_A=\tfrac12\lambda_{+A},\qquad
 B'^\ddagger_A=-\tfrac12\mathfrak c'_A .
$$
Only for the purpose of testing **two contractions**, the quadratic vertex reduces there to
$$
 -\tfrac12\int d^4x\,\left(
 (R_w\lambda_+)^A\lambda_{+A}+
 (R_w\mathfrak c')_A\,\kappa^{AB}\mathfrak c'_B\right).
$$
The invariant metric $\kappa$ gives the contraction on the adjoint. The only retained component to which these odd fields can attach is $\mathfrak c^{(0)}$. In particular the retained one-form of $\mathfrak b$ contains a derivative of $\mathfrak c'+i\lambda_+$ on the graph, with zero line to either field. Same-chirality physical spinor numerators vanish by $u^{\mathsf T}\hat C\Gamma^m u=0$ for the fixed hat spinor of Paper I. The [actual inverse](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/9ceefd7d0595bc2720bbb65622c0f4941ef9ccde/stage40/README.md#10-invert-the-bmhv-quadratic-form) gives
$$
 \langle\lambda_+{}^A(q)\mathfrak c^B(-q)\rangle
   =i\hbar\kappa^{AB}/q^2,\qquad
 \langle\mathfrak c'_A(q)\mathfrak c^B(-q)\rangle
   =-\hbar\delta_A{}^B/q^2 .
$$
Both orientations have the same colour and odd permutation sign in the two contributions. Their combined scalar is
$$
 -\frac{\hbar^2}{2(q^2)^2}\big(i^2+(-1)^2\big)=0 .
$$
This is pointwise before integration, including hatted loop momentum. Two $\chi_w$ vertices cannot pair with one another. The only additional unpaired fields arising in one contraction are $V_+,\phi,\psi_+$ or the duals that vanish on the graph. The metric on the $V_+$ plane is zero, and the same-type matter lines vanish. Thus each $\chi_w$ can be treated as a terminal insertion on a retained expansion, even in the presence of arbitrary retained jet sources.

## 3. Initial equation and its tangent

For any interaction $I$ on retained slots, including independent tests, the preceding calculation gives
$$
 \mathcal Z(I+\chi_w)=e^{-B_{\chi_w}/\hbar}\mathcal Z(I).
$$
Contractions with two retained legs vanish also for $H_{w,\rm red}$. It is an integrated top component. The two one-forms at this vertex have opposite momenta, giving $k_{+\dot a}k_+{}^{\dot a}=0$. Its self-contraction vanishes by the exterior difference at identical endpoints. This proves $B_{H_{w,\rm red}}\mathcal Z(I)=-\hbar\,d\mathcal Z_I(H_{w,\rm red})$. In the commutator with $B_{\chi_w}$, $[\Delta_{\rm BV},\chi_w]=\{\chi_w,-\}$ annihilates the retained algebra even after conjugation, since Wick pairing preserves that algebra. It commutes with multiplication by $\chi_w$ before conjugation. The conjugated multiplications by the quadratic vertices commute as graded operators. Therefore
$$
\begin{aligned}
 &(Q+i_w+\hbar^{-1}B_{H_w})\mathcal Z(I+\chi_w)\\
 &\qquad=e^{-B_{\chi_w}/\hbar}
 (Q+i_w+\hbar^{-1}B_{H_{w,\rm red}})\mathcal Z(I)\\
 &\qquad=e^{-B_{\chi_w}/\hbar}
 d\mathcal Z_I\left(D_{\rm loc}(I)+i_w I-H_{w,\rm red}\right).
\end{aligned}
$$
At $I_{\rm hol}$ this vanishes by the [bulk triangle calculation](../stage42/eft/REDUCTION.md). Its tangent on retained words is exactly the holomorphic differential plus $i_w$. In particular the auxiliary shift introduces **no new word coefficient**. The equality uses the full inverse at nonzero $\epsilon$ in both two-line tests. The four-dimensional commutator in §1 was used only on terminal external operations.

## 4. Return to the untwisted fields

Use the path $T(1-t)T^{-1}$ of [the canonical calculation, §4](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/9ceefd7d0595bc2720bbb65622c0f4941ef9ccde/stage41/README.md#4-transport-the-interaction-and-the-sources). $T(t)$ multiplies the coupling-dependent parts of the shear and triangular generator by $t$. Denote the instantaneous generator by $\Psi_t$, in the convention $\dot T T^{-1} X=\{X,\Psi_t\}$ for the moving substitution. Use
$$
 \dot{\mathcal V}=dD_{{\rm loc},\mathcal V}(\Psi_t)+i_w\Psi_t.
$$
This is the commutator of the shifted master field with constant odd translation by $\Psi_t$. By §1 and invariance of the generator it preserves the zero equation. Differentiate the flow on sources with the graded source parameters on the right. It is invertible by reverse transport, order by order in the interactions. The tangent is a chain isomorphism.

At tree order the field-only shear has no ghost. Its coupling-dependent part is independent of the four translated fields $\bar\lambda',D',\psi_-,F$. The triangular generator has the following ghost coefficients in the four dual slots, in the order of the table,
$$
 \tfrac12(\nabla_{+\dot a}\mathfrak c)^A,\quad
 -g C^A{}_{BC}\mathfrak c^B\lambda_+{}^C,\quad
 \tfrac{g}{\sqrt2}\mathfrak c^A(t_A)^I{}_J\phi^J,\quad
 -\tfrac{g}{\sqrt2}\mathfrak c^A(t_A)^I{}_J\psi_+{}^J .
$$
Their constant shift is exactly the first four terms of $\chi_w$. They commute with these terms by disjointness of the translated slots. Thus the reverse path contributes their negatives through $i_w\Psi_t$. At the end only $(R_w\mathfrak c')_A B'^{\ddagger A}$ remains in the extra tree vertex, with canonical dual pairing. Undo the linear change too. The ordinary tree interaction at $w=0$ is precisely the original one. For higher-derivative exact terms whose primitive depends on translated fields, append the separate field-only flow **after** this step, as in [the extensions](EXTENSIONS.md).

At higher loops keep all powers of $w$. [Descent](DESCENT.md) now constructs a polynomial family in $\xi^-$. At $w=0$ this is a solution of the ordinary sourced master equation. It selects one nilpotent chiral charge. The proof makes no assertion of an anomaly-free local current for every rigid symmetry.
