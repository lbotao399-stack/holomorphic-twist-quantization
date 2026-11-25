# The regularized transfer: statement

General off-shell $\mathcal N=1$ theory on flat Euclidean four-space: compact gauge group with Lie algebra $\mathfrak g$, chiral multiplets in a representation $\mathcal R$, gauge-invariant superpotential $W$. Notation of Stages 1–6. This note fixes the two regularized theories, the transfer between them at finite cutoff, and the theorems. Proofs are in *Gauge paths* (H2), *Torsors and existence* (H3, H1) and *Operators and sources*.

**The supercharge.** For commuting spinors $(\xi Q+\bar\xi\bar Q)^2=2\,\xi\sigma^\mu\bar\xi\,P_\mu$, and $\xi\sigma^\mu\bar\xi=0$ only if $\xi=0$ or $\bar\xi=0$. So a nilpotent supercharge is chiral or antichiral, and rotations and the $R$-symmetry bring a chiral one to $\xi_0Q$, $\xi_0=(1,0)$. Nothing below depends on more than this one supercharge.

## 1. The two regularized theories

**Physical side.** Fields $\mathcal E$ (multiplets, ghosts, antighosts, multipliers, antifields), free differential $Q_{\rm BV}$, gauge fixing operator $G_\xi$ of the half-supersymmetric gauge $\Psi_\xi=c'(\partial\!\cdot\!V+iD)$, heat operator $\kappa_l=e^{-lq^2}$, propagator $P_{\varepsilon,L}=\int_\varepsilon^LG_\xi\kappa_l\,dl$. At $\xi=\xi_0$ the classical interaction is $I_{\rm cl}=q+I^{\ge3}$ with $q$ quadratic, $(q,\cdot)=Q_s$. A regularized theory is a bare action and its flow,

$$
I^B(\varepsilon)=I_{\rm cl}-I^{CT}(\varepsilon),\qquad Z[\varepsilon,L]=e^{\hbar\partial_{P_{\varepsilon,L}}}e^{I^B(\varepsilon)/\hbar},\qquad I[L]=\lim_{\varepsilon\to0}\hbar\log Z[\varepsilon,L],
$$

with $I^{CT}(\varepsilon)\in\hbar\,\mathcal O_{\rm loc}[[\hbar]]$ singular in $\varepsilon$. Chains of the quadratic vertex terminate because $(G_\xi Q_s)^2=0$, so the flow is well defined although $q$ is not small. The master equation is controlled at the cutoff:

$$
(Q_{\rm BV}+\hbar\Delta_L)Z[\varepsilon,L]=e^{\hbar\partial_{P_{\varepsilon,L}}}\Theta^B(\varepsilon),\qquad \Theta^B(\varepsilon)=(Q_{\rm BV}+\hbar\Delta_\varepsilon)e^{I^B(\varepsilon)/\hbar}. \tag{1}
$$

A **quantization at $\xi_0$** is a choice of counterterms, including finite ones, for which the limit exists and the right side of (1) tends to zero. $\mathcal Q_{\rm phys}$ denotes the simplicial set of these (Costello's $\mathcal T^{(\infty)}$ for this gauge), $\mathcal Q^{(n)}_{\rm phys}$ its truncation modulo $\hbar^{n+1}$.

**Holomorphic side.** $\mathcal E_{\rm hol}=\Omega^{0,\bullet}(\mathbb C^2,\mathfrak g)[1]\oplus\Omega^{2,\bullet}(\mathbb C^2,\mathfrak g^*)\oplus\Omega^{0,\bullet}(\mathbb C^2,\mathcal R^\vee)\oplus\Omega^{2,\bullet}(\mathbb C^2,\mathcal R)[-1]$ up to the twist by powers of the canonical bundle fixed by the $R$-charges; fields $A,B,\gamma,\beta$; differential $\bar\partial$; gauge fixing $\bar\partial^*$; the same scalar heat operator. The interaction is

$$
I_{\rm hol}=\tfrac12\langle B,[A,A]\rangle+\langle\beta,A\cdot\gamma\rangle+\int\bar W(\gamma).
$$

The **direct quantization** uses no counterterm:

$$
D[L]=\lim_{\varepsilon\to0}W\big(P^{H}_{\varepsilon,L},\,I_{\rm hol}+\hbar I^{(1)}_{\rm hol}\big),
$$

with $I^{(1)}_{\rm hol}$ a finite local term needed only if the anomaly cocycle is exact but not zero. $\mathcal Q_{\rm hol}$ is the simplicial set of quantizations in the gauge $\bar\partial^*$.

**Admissible class.** On both sides: translation invariant; invariant under the rotations $U(2)'$ fixing $\xi_0$; of degree zero for the twisted grading ${\rm gh}-R$, which is rational when the $R$-charges are; almost homogeneous of weight four for $w=\Delta'+{\rm tdeg}$ (powers of $\log L$ allowed, no dimensionful constant; couplings of positive dimension are formal parameters with weights). All maps below are homogeneous (`check_paths.py`, P5), commute with translations and with $U(2)'$, so they preserve the class. Statements hold with or without the superscript "adm".

## 2. The transfer at finite scale

Three steps, each acting on $Z=e^{I/\hbar}$.

| step | operator at scale $L$ | exact identities, for all $0<\varepsilon<L$ |
|---|---|---|
| dressing | $\mathcal D_L=\Upsilon_L\,e^{-q/\hbar}$ | $\mathcal D_L\,e^{\hbar\partial_{P_{\varepsilon,L}}}=e^{\hbar\partial_{P_{\varepsilon,L}}}\mathcal D_\varepsilon$, $\ \mathcal D_L(Q_{\rm BV}+\hbar\Delta_L)=(Q_{\rm tw}+\hbar\Delta_L)\mathcal D_L$ |
| change of gauge $G_\xi\to G_{\rm mid}\to G_{\rm split}$ | a family over the interval, generator $Y_t[L]$ | $\nabla_tZ_t[\varepsilon,L]-(Q_{\rm tw}+\hbar\Delta_L)Y_t[\varepsilon,L]=$ flow of the cutoff defects (*Gauge paths*, (4)) |
| pushforward | $\mathcal P_L=R\,e^{\hbar\kappa_L\partial_{h'}}$ | $\mathcal P_L\,e^{\hbar\partial_{P^{\rm split}_{\varepsilon,L}}}=e^{\hbar\partial_{P^H_{\varepsilon,L}}}\mathcal P_\varepsilon$, $\ \mathcal P_L(Q_{\rm tw}+\hbar\Delta_L)=(\bar\partial+\hbar\Delta^H_L)\mathcal P_L$ |

The first and third rows are Lemmas 1–3 of *Twist as specialization* and the Lemma of *Ultralocal pushforward*, read between two positive scales instead of from a renormalized family. In particular the transfer may be applied **to the bare action**: with $J^B(\varepsilon)=\Upsilon_\varepsilon\big(I^{\ge3}-I^{CT}(\varepsilon)\big)$,

$$
e^{\hbar\partial_{P_{\varepsilon,L}}}e^{J^B(\varepsilon)/\hbar}=\mathcal D_L\,Z[\varepsilon,L],\qquad
(Q_{\rm tw}+\hbar\Delta_L)\,\mathcal D_LZ[\varepsilon,L]=e^{\hbar\partial_{P_{\varepsilon,L}}}\mathcal D_\varepsilon\Theta^B(\varepsilon). \tag{2}
$$

The counterterms of the physical theory are carried along; nothing is renormalized a second time. $\Upsilon_\varepsilon-1=O(\varepsilon)$ as an operator, so $J^B(\varepsilon)$ differs from $I^{\ge3}-I^{CT}(\varepsilon)$ by terms that are finite or vanish as $\varepsilon\to0$.

**Definition.** $\tau:\mathcal Q_{\rm phys}\to\mathcal Q_{\rm hol}$ is the composite: dress, transport along the two legs, push forward. On vertices it is determined up to homotopy; the first and last steps are strict maps.

## 3. Theorems

**Theorem A (transfer).** For every classical theory as above:

1. $\tau$ is defined at every order in $\hbar$, and at finite cutoff by the identities of §2;
2. $\tau$ is a weak homotopy equivalence $\mathcal Q^{(n)}_{\rm phys}\to\mathcal Q^{(n)}_{\rm hol}$ for every $n\le\infty$; on tangent and obstruction complexes it is the quasi-isomorphism $\rho:{\rm Def}(\mathcal E,Q_{\rm tw})\to{\rm Def}(\mathcal E_{\rm hol})$ of classical elimination of the acyclic fields;
3. the obstruction to lifting an order-$n$ quantization $I$ and that of $\tau(I)$ correspond under $\rho$;
4. all of this is linear over any nilpotent or pro-nilpotent graded base ring; in particular it holds with sources for local operators.

**Theorem B (existence, H1).** Let $d_{\mathcal R}\in\operatorname{Sym}^3(\mathfrak g^*)^{\mathfrak g}$ be the symmetrized cubic trace over $\mathcal R$.

1. A quantization at $\xi_0$ of the physical theory exists to all orders if and only if $d_{\mathcal R}=0$.
2. If $\mathfrak g$ is semisimple, $d_{\mathcal R}=0$ and (S) below holds, it can be chosen polynomial in $\xi$ and Lorentz invariant, that is, equivariant for the chiral supercharges. If $(\operatorname{Sym}^3\mathfrak g^*)^{\mathfrak g}=0$ this holds without (S), by your *Semisimple induction*.

**Theorem C (comparison).** Assume $d_{\mathcal R}=0$ and let $I$ be an admissible quantization at $\xi_0$.

1. $\tau(I)$ and $D$ have the same classical limit. If they are homotopic modulo $\hbar^n$, the only obstruction to their being homotopic modulo $\hbar^{n+1}$ is a class $j_n\in H^0({\rm Def}^{\rm adm}_{\rm hol})$.
2. If $H^0({\rm Def}^{\rm adm}_{\rm hol})=0$ then $\tau(I)\simeq D$, which means

$$
e^{\tau(I)[L]/\hbar}-e^{D[L]/\hbar}=(\bar\partial+\hbar\Delta^H_L)\,\Lambda[L]\quad\text{for every }L>0, \tag{3}
$$

for a family $\Lambda[L]$ compatible with the flow.

3. Under (S): $H^0({\rm Def}^{\rm adm}_{\rm hol})$ is spanned by marginal deformations of $\bar W$, one has $\tau(I)\simeq D(\bar W(\hbar))$, the direct quantization with an antichiral superpotential $\bar W(\hbar)=\bar W+O(\hbar)$, and (3) holds with $D(\bar W(\hbar))$.

This is "quantize then twist equals twist then quantize": exactly in case 2, and up to a formal redefinition of the antichiral couplings in case 3.

**Corollary (fate of the counterterms).** Let $I^{{\rm hol},B}(\varepsilon)$ be the transfer at scale $\varepsilon$ of the physical bare action. It contains every physical counterterm, yet $\lim_{\varepsilon\to0}W(P^H_{\varepsilon,L},I^{{\rm hol},B}(\varepsilon))=\tau(I)[L]$ exists and, by (3), differs from the counterterm-free $D[L]$ by a BV-exact term. So in the twisted theory the physical counterterms are exact, evanescent, or shifts along $H^0({\rm Def}^{\rm adm}_{\rm hol})$.

## 4. What $H^0$ is, and when the comparison is complete

$H^0({\rm Def}^{\rm adm}_{\rm hol})$ is finite dimensional: marginal deformations of the classical holomorphic theory modulo field redefinitions.

| theory | $H^0({\rm Def}^{\rm adm}_{\rm hol})$ | status |
|---|---|---|
| pure super Yang–Mills | $0$ | computed (Stage 5). The gauge coupling is exact. |
| Wess–Zumino models | — | not needed: $\tau(I)=\bar W+Q_s(\dots)$ exactly (Stage 3) |
| gauge theory with matter | contains the marginal deformations of $\bar W$ modulo $\gamma\mapsto m\gamma$ | not computed in general |

The classes $j_n$ are a formal, scheme-dependent reparametrization of the antichiral couplings. Stage 9 proves (S) for semisimple gauge algebras and computes $H^0$ with matter; I have not shown that the reparametrization is trivial when $H^0\ne0$.

## 5. Inputs

Proved here or in earlier stages: all identities of §2; the paths and the homotopy formula (`check_paths.py`, `check_homotopy.py`); $\rho$ is a quasi-isomorphism (*Torsors and existence*, Lemma 1).

The identification of the transferred classical interaction with the displayed $I_{\rm hol}$ is proved by the weight argument of Stage 4 and machine-checked for pure gauge theory, for adjoint matter with a cubic superpotential (Stage 7) and for a charged multiplet in a background (Stage 6). For a general representation it is the same argument; a superpotential of degree above three was not checked. Theorem A does not use the explicit form: it holds for the transferred classical theory whatever it is. Theorem B(1) uses only that every vertex has at most one leg of type $B$, $\beta$.

Cited as foundations, not re-derived:

- Costello, *Renormalization and effective field theory*: existence and uniqueness of local counterterms for a given scheme (Ch. 2, Thm 9.3.1, with §14 for $\mathbb R^n$); the obstruction is local and closed, and lifts form a torsor (Ch. 5). Costello–Gwilliam II §§7.3–7.5 and Thm 9.3.4.1 for families over a nilpotent base and for the renormalizable class.
- Williams, *Renormalization for holomorphic field theories*: Thm 3.4 (no one-loop counterterm in the gauge $\bar\partial^*$) and Prop. 4.4 (the obstruction is the sum of wheels with three vertices).
- Brandt's classification of anomaly candidates, only for the second sentence of Theorem B.
