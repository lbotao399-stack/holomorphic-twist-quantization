# Twist as specialization at finite scale

Flat Euclidean four-space, perturbation theory, Costello's weight $e^{I/\hbar}$. Gauge ghosts and antifields are quantum BV variables. The only rigid ghost kept is one commuting chiral supersymmetry ghost $\xi$; $\bar\xi=c^\mu=0$. On this locus $Q_{\rm bg}$ acts by zero, and the locus is consistent because $Q_{\rm bg}c^\mu$ is proportional to $\bar\xi$. Functionals are formal power series on Schwartz fields, treated coefficientwise in the number of inputs.

The statement: in a gauge whose gauge fixing operator commutes with the linear chiral supercharge, setting $\xi=\xi_0$ in an equivariant effective family and undoing one explicit linear change of variables gives a Costello quantization of the classical twisted theory, with the same gauge fixing operator, heat kernel and propagator. Nothing is renormalized again.

## Setting

**Free complex.** $(\mathcal E,Q_{\rm BV})$ is a constant-coefficient free BV complex with gauge fixing operator $Q^{\rm GF}$, $(Q^{\rm GF})^2=0$, $[Q_{\rm BV},Q^{\rm GF}]=-\partial^2$ on every component. Write $\kappa_L=e^{L\partial^2}$, $K_L=\kappa_LK_0$ for the BV heat kernel, $\Delta_L$ and $(\ ,\ )_L$ for the scale-$L$ BV Laplacian and bracket, and

$$
C_{L,L'}=\int_L^{L'}e^{t\partial^2}dt=\frac{\kappa_L-\kappa_{L'}}{-\partial^2},\qquad C_L=C_{0,L},\qquad P_{L,L'}=\int_L^{L'}(Q^{\rm GF}\otimes1)K_t\,dt .
$$

A linear operator on linear functionals is identified with the derivation of $\mathcal O(\mathcal E)$ it induces. $Q_{\rm BV}$ denotes $(S_{\rm free},\cdot)$ and $\mathsf G$ the derivation dual to $Q^{\rm GF}$, so $[Q_{\rm BV},\mathsf G]$ multiplies each input by $-\partial^2$. The contraction operator of a propagator is

$$
\partial_{P_{L,L'}}=-\tfrac12\{\mathsf G\,C_{L,L'},\Delta_0\},\qquad [Q_{\rm BV},\partial_{P_{L,L'}}]=\Delta_L-\Delta_{L'} .
$$

**Classical action.** $I_{\rm cl}(\xi)=I_0+\xi^\alpha J_\alpha$ is linear in $\xi$ (off-shell multiplets; $\{Q_\alpha,Q_\beta\}=0$ without a compensating gauge transformation when $\bar\xi=0$). Fix $\xi_0\neq0$ and split $\xi_0^\alpha J_\alpha=q+J^{\ge3}$ with $q$ quadratic. Put $Q_s=(q,\cdot)$.

**Hypotheses.**

- (A1) $(S_{\rm free},q)=0$ and $(q,q)=0$; equivalently $[Q_{\rm BV},Q_s]=0$, $Q_s^2=0$.
- (A2) $[Q_s,\mathsf G]=0$.
- (A3) $\Delta_0q=0$ and $\partial_Pq=0$.

(A1) is the quadratic part of the classical master equation. (A3) holds when antifields do not propagate and $q$ pairs each antifield with a different field. (A2) is the real condition. By Stage 1, R1, all three hold for chiral multiplets with $Q^{\rm GF}=q^2H_0^{-1}$ and for vector multiplets in the half-supersymmetric gauge $\Psi_\xi=c'(\partial\!\cdot\!V+iD)$; they fail in Lorenz–Feynman gauge. Charged matter and non-Abelian structure change only $I_0$ and $J^{\ge3}$.

**Input.** A family $\{I[L]\}_{L>0}$ at $\xi=\xi_0$, with $Z[L]=e^{I[L]/\hbar}$, such that

$$
Z[L']=e^{\hbar\partial_{P_{L,L'}}}Z[L],\qquad (Q_{\rm BV}+\hbar\Delta_L)Z[L]=0,\qquad I_0[L]\to I_{\rm cl}(\xi_0)\ \ (L\downarrow0)
$$

with the usual small-$L$ asymptotic locality. This is the restriction to $\bar\xi=c^\mu=0$, $\xi=\xi_0$ of the equivariant family of *All-order QME*. Its existence is not addressed here.

## Three lemmas

**Lemma 1 (conjugating the QME operator).** For every $L\ge0$,

$$
e^{-q/\hbar}\,(Q_{\rm BV}+\hbar\Delta_L)\,e^{q/\hbar}=Q_{\rm BV}+\kappa_LQ_s+\hbar\Delta_L .
$$

*Proof.* $\Delta_L(qF)=(\Delta_Lq)F+q\Delta_LF+(q,F)_L$ and $Q_{\rm BV}$ is a derivation, so $[Q_{\rm BV}+\hbar\Delta_L,q]=Q_{\rm BV}q+\hbar\Delta_Lq+\hbar(q,\cdot)_L$. The first two terms vanish by (A1), (A3), and $(q,\cdot)_L=\kappa_LQ_s$ because the heat operator commutes with constant-coefficient maps. The next commutator is $[\kappa_LQ_s,q]=(q,q)_L=0$ by (A1). $\square$

The scale-$L$ differential carries the heat-regularized supercharge $\kappa_LQ_s$; it squares to zero and tends to $Q_{\rm BV}+Q_s$.

**Lemma 2 (Wick identity).** Let $P=P_{L,L'}$ and let $B_P$ be the derivation acting on linear functionals by $C_{L,L'}\,\mathsf GQ_s$. Then

$$
[\partial_P,q]=B_P,\qquad[\partial_P,B_P]=0,\qquad B_Pq=0,\qquad\text{hence}\qquad
e^{\hbar\partial_P}\,e^{q/\hbar}=e^{q/\hbar}\,e^{B_P}\,e^{\hbar\partial_P}.
$$

*Proof.* $[\partial_P,q]$ is the first-order operator contracting one leg of $P$ with $dq$, plus the scalar $\partial_Pq=0$ (A3). The second commutator is the contraction operator of the variation of $P$ under $\mathsf GQ_s$; its kernel contains $Q^{\rm GF}Q_sQ^{\rm GF}=-Q_s(Q^{\rm GF})^2=0$ by (A2). The third is the quadratic functional built from $Q_s\,Q^{\rm GF}Q_s=-Q^{\rm GF}Q_s^2=0$. With the first two, $e^{\hbar\partial_P}\hbar^{-1}q\,e^{-\hbar\partial_P}=\hbar^{-1}q+B_P$; with the third the two terms commute and the exponential factorizes. $\square$

This is the argument of *Translation Ward operator* with $J_\mu$ replaced by $q$. There the second commutator vanished because $\partial_\mu$ commutes with $Q^{\rm GF}$; here that is (A2). Since $(\mathsf GQ_s)^2=0$, $e^{B_P}$ is the algebra automorphism acting on linear functionals by $1+C_{L,L'}\mathsf GQ_s$.

**Lemma 3 (dressing).** Let $\Upsilon_L$ be the algebra automorphism acting on linear functionals by $u_L=1-C_L\,\mathsf GQ_s$, with inverse $1+C_L\mathsf GQ_s$. Then

$$
\Upsilon_L\,(Q_{\rm BV}+\kappa_LQ_s)=(Q_{\rm BV}+Q_s)\,\Upsilon_L,\qquad
\Upsilon_L\Delta_{L}=\Delta_{L}\Upsilon_L,\qquad\Upsilon_L\partial_P=\partial_P\Upsilon_L,\qquad
\Upsilon_{L'}\,e^{B_{P_{L,L'}}}=\Upsilon_L .
$$

*Proof.* On linear functionals, $[Q_{\rm BV},\mathsf GQ_s]=[Q_{\rm BV},\mathsf G]Q_s=-\partial^2Q_s$ and $Q_s\mathsf GQ_s=0$, so $u_L(Q_{\rm BV}+\kappa_LQ_s)u_L^{-1}=Q_{\rm BV}+(\kappa_L-\partial^2C_L)Q_s=Q_{\rm BV}+Q_s$. $\mathsf GQ_s$ is an infinitesimal symmetry of the BV pairing ($\mathsf G$ self-adjoint, $Q_s$ skew, anticommuting) and commutes with the heat operator, so $u_L$ preserves $K_L$; it preserves $P$ by the kernel computation of Lemma 2. The last identity is $C_{L'}=C_L+C_{L,L'}$ and $(\mathsf GQ_s)^2=0$. $\square$

## Theorem

Assume (A1)–(A3) and let $\{I[L]\}$ be as in the input. Define

$$
J^{\rm tw}[L]=\Upsilon_L\big(I[L]-q\big),\qquad Z^{\rm tw}[L]=e^{J^{\rm tw}[L]/\hbar}=\Upsilon_L\,e^{-q/\hbar}Z[L].
$$

1. **Flow.** $Z^{\rm tw}[L']=e^{\hbar\partial_{P_{L,L'}}}Z^{\rm tw}[L]$, with the same propagator.
2. **Master equation.** $(Q_{\rm BV}+Q_s+\hbar\Delta_L)Z^{\rm tw}[L]=0$, with the same $\Delta_L$.
3. **Classical limit and locality.** $J^{\rm tw}[L]$ has a small-$L$ asymptotic expansion in local functionals, and $J^{\rm tw}_0[L]\to I_0+J^{\ge3}$.
4. **Bijection.** $J\mapsto q+\Upsilon_L^{-1}J$ is the inverse map. The correspondence is linear over any base ring, so it identifies the simplicial sets of solutions on the two sides.

So $\{J^{\rm tw}[L]\}$ is a quantization, in Costello's sense and for the gauge fixing operator $Q^{\rm GF}$, of the classical twisted theory with free differential $Q_{\rm BV}+Q_s$ and interaction $I_0+J^{\ge3}$.

*Proof.* (1) By Lemma 2, $e^{-q/\hbar}Z[L']=e^{B_P}e^{\hbar\partial_P}e^{-q/\hbar}Z[L]$. Apply $\Upsilon_{L'}$ and use the last and third identities of Lemma 3. (2) By Lemma 1, $(Q_{\rm BV}+\kappa_LQ_s+\hbar\Delta_L)e^{-q/\hbar}Z[L]=0$; apply $\Upsilon_L$ and use the first two identities of Lemma 3. (3) $u_L-1=-C_L\mathsf GQ_s$ and $C_L=L+\tfrac12L^2\partial^2+\dots$ is an asymptotic series of differential operators, so composing with $\Upsilon_L$ preserves asymptotic locality, and $\Upsilon_L\to1$. (4) All maps are invertible and none depends on the family. $\square$

## Remarks

**Linear supersymmetry.** If $J^{\ge3}=0$ (Wess–Zumino models), Lemma 2 gives $I[L](\xi_0)=q+\Upsilon_L^{-1}I[L](0)$, so $J^{\rm tw}[L]=I[L](0)$: the twisted effective interaction is the untwisted one, and the twisted master equation says $Q_sI_n[L](0)=0$ for all $n$.

**Dependence on $\xi$.** The input family is polynomial in $\xi$ coefficientwise by ghost number, with only nonnegative powers. The theorem uses one value $\xi_0$. Conversely a twisted quantization gives a solution at $\xi_0$, and by rescaling fields with their ghost numbers at $t\xi_0$; it extends to $t=0$ iff $J^{\rm tw}[L]$ contains no monomial of positive total untwisted ghost number. This regularity condition is needed for the converse direction and is not analysed here.

**Other rigid ghosts.** For $c^\mu$ the same lemmas hold with $q$ replaced by $c^\mu J_\mu$. For $\bar\xi$ hypothesis (A2) fails in the gauge $\Psi_\xi$.

**Lorenz–Feynman gauge.** The family $\Psi_s=c'(\partial\!\cdot\!V+isD-\tfrac{1-s^2}2B)$ of Stage 1 connects it to $\Psi_\xi$ through gauge fixing operators of the untwisted complex. Transporting an equivariant quantization along it uses Costello–Gwilliam II, Theorem 7.5.0.1 (the maps $\mathcal T^{(n+1)}\to\mathcal T^{(n)}$ are Kan fibrations and $\mathcal T^{(0)}=\mathcal{GF}$, so a path of gauge fixing operators gives an equivalence of the fibres) coefficientwise in the rigid ghosts. That step is cited, not proved here.

## Checks

| What | How | File |
|---|---|---|
| (A1)–(A3), Lemmas 1–3 as operator identities | every identity of order $\le2$ tested on all monomials of degree $\le2$ of the two-mode complexes (545 chiral, 1201 vector), exact Gaussian-rational arithmetic at a generic rational momentum | `check_ops.py` |
| Exponential Wick identity | orders $q^1,q^2$ on random quartics | `check_ops.py` |
| Theorem, parts 1–2 | random closed $Z$, flowed and dressed | `check_ops.py` |
| Control | the same tests in Lorenz–Feynman gauge: Lemma 2, $\Upsilon\Delta=\Delta\Upsilon$ and part 2 fail | `check_ops.py` |
| One loop, interacting | cubic Wess–Zumino model: the one-loop two-point integrand at external momentum $p$, by exact Wick contraction on the modes $\pm p,\pm k,\pm(k+p)$, is $Q_s$-closed and equals $4g\bar g\,C(k)C(k+p)$ times the free kinetic form, for $I_3=g(F\phi^2+\phi\,\psi\psi)+\bar g(\bar F\bar\phi^2+\bar\phi\,\bar\psi\bar\psi)$ | `check_wz_loop.py` |
| Control | doubling the $F$ line breaks both | `check_wz_loop.py` |

An operator of order $\le2$ with polynomial coefficients is determined by its values on monomials of degree $\le2$, so the first row is a proof for the two free complexes at the chosen momentum, not a sample. Vertex coefficients of the cubic model were solved from $Q_s$-invariance, not assumed.

## Proof boundary

Established: the theorem under (A1)–(A3), and (A1)–(A3) for free chiral and Abelian vector multiplets in the stated gauge. The proof is algebraic at positive scales; no ultraviolet limit is taken inside it.

Not established here:

- existence of the input family (the anomaly question of *All-order QME*);
- the transport from Lorenz–Feynman gauge, beyond the citation above;
- the regularity condition for the converse;
- any loop computation with the nonlinear $\xi$-vertices of a gauge theory; the one-loop check is for linear supersymmetry only;
- observables, and the relation to the holomorphic fields (Stages 3–6).
