# All source orders, including collisions

[Local subtraction](SOURCES.md) · [Retained Gaussian](SHIFT.md) · [One input and the on-shell charge](OPERATORS.md) · [Actual bracket test](tests/check_contacts.py) · [Log](tests/contacts.log)

Work at fixed chiral ghost and zero shift on the **absolute** complex. In this note a source is a finite-jet local functional with arbitrary smooth test coefficients. Allow derivatives of the tests, terms without fields and any number of labelled tests. Retain the whole Dolbeault multiplet, including its dual components. Bottom words suffice for one point but need not be closed under every contact operation.

**Claim.** There is an invertible local change of *all* source coefficients taking the master field about the physical solution to the direct retained master field and a linear acyclic summand. In each arity the change is determined by the ordinary sourced forest coefficients and the pair homotopy below. For a fixed input one must apply the change and its inverse tangent. On the matched retained inputs the complementary term vanishes. On other inputs its primitive is explicit.

## 1. Source-linear part before contracting antiholomorphic jets

Start at the reduced endpoint of [SHIFT](SHIFT.md). For an arbitrary source perturbation $X$ use $D(X)=D_{\rm loc}(I_{\rm hol}+X)$, with the matched corrections to $I_{\rm hol}$ understood. Thus $D(0)=0$ and $dD_XD(X)=0$. This equation is on local functionals, including their vacuum terms. Write $D_{\rm ret}$ for its restriction to functionals of the retained slots alone.

This restriction exists at **every source order**. The four-dimensional free differential preserves these slots. A Wick line between them contracts just two such slots, even for tests with antiholomorphic derivatives. It is the same projected Gaussian as in [Stage 42 §1](../stage42/eft/REDUCTION.md). Products, extension of scalar distributions on diagonals, derivatives on the remaining fields and the inverse tangent used in [SOURCES §2](SOURCES.md) all stay in those slots. One may perform the subtractions in the retained algebra first and extend by polarization to the other vertices. A different subtraction brings its own local $Z$. Thus this is the direct retained quantization with the same subtraction on retained tests. No convergence of unrenormalized arbitrary composite contacts is assumed.

Split the source vector space by the number of contractible slots of [SHIFT §2](SHIFT.md), counting their duals and jets too. Count zero is the retained summand. Write $d$ for the **free** differential on the positive-count summand. Let $h$ reverse the free pair arrows and their dual arrows as an odd derivation, divided by the total positive count. Set it to zero at count zero. The identities
$$
 dh+hd=1,\qquad h^2=0
$$
hold on the positive summand. In particular $h$ commutes with the spacetime total derivatives, so it acts on integrated densities with tests. This is where it matters to stop before the antiholomorphic point contraction.

Let $s_\hbar=dD_0$ denote the derivative at zero source and $d_{\rm ret}=d(D_{\rm ret})_0$ its restriction. On the direct sum put
$$
 F_1=1+(s_\hbar-d)h .
$$
Only the positive summand is used in $dh$. Its image of $h$ is a complement to the free cycles there. On $y\in\operatorname{im}h$ the map fixes $y$ and sends $dy$ to $s_\hbar y$. It fixes all retained inputs. Hence
$$
 s_\hbar F_1=F_1(d_{\rm ret}\oplus d).
$$
At zero interaction and zero loops $F_1=1$, so the inverse is a convergent formal geometric series. All entries are local differential operations on the tests. In particular this construction uses the actual ordinary Ward columns on $\operatorname{im}h$.

## 2. Higher contacts

For $X=(X_{\rm ret},X_{\mathcal T})$ in the two summands write
$$
 D_{\rm split}(X)=(D_{\rm ret}(X_{\rm ret}),dX_{\mathcal T}),\qquad
 F(X)=F_1X+\sum_{\substack{m\ge2\\\mathrm{source\ degrees}}}F_m(X).
$$
The $F_m$ are homogeneous Taylor terms, including their Taylor factorials. Assume $D(F)=dF\,D_{\rm split}$ through degree $m-1$. Define $E_m$ as degree $m$ of the left side minus the right side using just these known terms. On retained inputs it is zero because $F_1$ is the inclusion there and all $F_l$ for $2\le l<m$ vanish there.

On polarized inputs let $d_{\rm in}$ be the sum of $d_{\rm ret}\oplus d$ over the $m$ slots with graded signs. On a tensor with $r>0$ complementary slots take
$$
 H=\frac1r\sum_{\substack{j\\\mathrm{complementary\ inputs}}}
 1\otimes\cdots\otimes h\otimes\cdots\otimes1 .
$$
The $h$ is in slot $j$, with the Koszul tensor convention. Set $H=0$ for $r=0$. Cross terms cancel by odd parity, so $d_{\rm in}H+Hd_{\rm in}=1$ for $r>0$. The operator is permutation equivariant. It acts on each input before they meet and does not require splitting a density after integration by parts.

Differentiate the error in the direction $D_{\rm split}$. The two square identities give
$$
 s_\hbar E_m+E_m d_{\rm in}=0 .
$$
Indeed the second derivative of $F$ on two copies of the same odd vector vanishes. All nonlinear factors multiplying the first error have too high a degree. The missing Taylor term and its entire contribution to the error are therefore
$$
 \boxed{F_m=E_m H},\qquad
 s_\hbar F_m-F_m d_{\rm in}
   =-E_m(d_{\rm in}H+Hd_{\rm in})=-E_m .
$$
This also proves the induction hypothesis on purely retained inputs. All derivatives of the test functions were retained. At a fixed order the operations are finite on individual finite-jet inputs. The inverse of $F$ uses $F_1^{-1}$ followed by the same source-degree recursion. At one label it is just $F_1^{-1}$.

Compose $F$ with the forward canonical flows on the **full** sourced interaction and the prescription changes of SOURCES, subtracting their zero-source values. Denote the composition by $T$. For a prescribed physical source $Y$ put $X=T^{-1}(Y)$. Its exact answer is
$$
 D_{\rm phys}(Y)
  =dT_X(D_{\rm ret}(X_{\rm ret}),0)
   +dT_X(0,dX_{\mathcal T}),\qquad
 dX_{\mathcal T}=d(hdX_{\mathcal T}) .
$$
Here $D_{\rm phys}$ is the master field translated to the physical solution. Equivalently the last vector field is the commutator of $D_{\rm phys}$ with the pushforward of $(0,hdX_{\mathcal T})$. Indeed $hd$ projects to $\operatorname{im}h$, its product with $d$ on the right vanishes, and $dhd=d$. The commutator is taken with the sign giving $dhd$ on columns. At a single source this is the ordinary chain-boundary calculation of [OPERATORS §4](OPERATORS.md). At several sources the commutator includes differentiation of the change of coordinates. Keeping only the one-source tangent would lose contacts. The on-shell projection in OPERATORS concerns a linear point label. No canonical product of coincident physical classes is asserted.

## 3. Chiral doublet, all contact orders

Take the actual free pair $u=\phi$, $v=\psi_-$ of [Paper I](../papers/I_dr_axiomatic/sections/s09_general.tex#L38-L54), $a_{uv}=-i\sqrt2$, and their BV duals. The generator $a_{uv}v u^\ddagger$ gives $du=a_{uv}v$, $dv^\ddagger=a_{uv}u^\ddagger$. Use the ordered slots
$$
 1,\ u,\ v,\ u^\ddagger,\ v^\ddagger,\ uu^\ddagger,\ uv^\ddagger,\
 vu^\ddagger,\ vv^\ddagger .
$$
Number the tests $J_0,\ldots,J_8$ in this order, on the right with the parity of their slots. This space closes under the classical master field. Its quadratic part $B(X)=\{X,X\}/2$ gives the following four rows by [the right-left bracket](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L75-L76),
$$
 B_0=-J_1J_3+J_2J_4,\quad B_2=J_1J_7-J_2J_8,\quad
 B_3=J_3J_5+J_4J_7,\quad B_7=J_5J_7-J_7J_8 .
$$
In particular omitting the constant output already misses two contacts. The constant row of $F_2$ is $J_2J_3/a_{uv}$. Evaluating its derivative on $dX$ puts the odd tangent parameter on the right and gives $-J_1J_3+J_2J_4$.

For $m>1$, $d(F_m)_X(hX)=0$ since $H^2=0$. All nonconstant slots here are complementary, and $B$ ignores $J_0$. Thus
$$
 mF_m=dB_{F_{m-1}}(hX).
$$
The derivative of a quadratic polynomial is linear in its base. To compute the coefficient with tests $J_2,J_3,J_7$ only, the nonzero entries of $a_{uv}hX$ are $J_2,J_3,J_7/2,-J_7/2$ in rows $1,4,5,8$. Multiply $F_m$ by $m!a_{uv}^{m-1}$. In this multiplied column the row $7$ is $J_7^m$. In rows $2,3$ the coefficient of $J_i J_7^{m-1}$ is one at $m=1$ and at the next step is one plus half the previous value. It is $2-2^{1-m}$. The constant row receives both at the preceding degree, giving
$$
 \boxed{\displaystyle
 [J_2J_3 J_7^{m-2}]\,(F_m)_0=
 \frac{4(1-2^{1-m})}{m!\,(-i\sqrt2)^{m-1}},\qquad m\ge2 .}
$$
All tests multiply at the same spacetime point. The [script](tests/check_contacts.py) constructs both derivatives of the nine-slot algebra and evaluates the full error on *all* test monomials through degree nine. The omitted constant-row control fails. The example is a tree-level contact calculation. The loop argument is the induction in §§1–2.
