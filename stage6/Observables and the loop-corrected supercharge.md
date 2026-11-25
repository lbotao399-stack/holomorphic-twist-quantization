# Observables and the loop-corrected supercharge

Notation of Stages 1–5. This note does three things: it extends the chain to observables, it gives the dictionary between physical fields and holomorphic letters, and it tests the whole construction at one loop on the anomaly of a charged chiral multiplet (the Konishi anomaly when the $U(1)$ is a flavour symmetry).

## 1. Observables

At scale $L$ the quantum observables form the complex $\big(\mathcal O(\mathcal E)[[\hbar]],\ Q+\{I[L],\cdot\}_L+\hbar\Delta_L\big)$. Writing an observable as $\mathcal O=O\cdot Z[L]$ turns this into $(Q+\hbar\Delta_L)$ acting on functionals, with the renormalization group map $e^{\hbar\partial_P}$. In this form the three maps of the chain are *linear operators on functionals*, and the identities proved for $Z$ are identities of operators.

**Proposition.**

1. *Dressing.* $\mathcal O\mapsto\Upsilon_L\,e^{-q/\hbar}\mathcal O$ is an isomorphism from the complex of observables of the physical theory at $\xi=\xi_0$, with differential $Q_{\rm BV}+\{I[L](\xi_0),\cdot\}_L+\hbar\Delta_L$, to the observables of the twisted theory. On $O$ it is the algebra automorphism $\Upsilon_L$, so it respects products, and $\Upsilon_L\to1$ as $L\downarrow0$.
2. *Pushforward.* $\mathcal O\mapsto R\,e^{\hbar\kappa_L\partial_{h'}}\mathcal O$ is a chain map from the observables in the split gauge to those of the holomorphic theory, compatible with the flow, and a quasi-isomorphism.
3. *Change of gauge.* Costello–Gwilliam II state that the observables are independent of the gauge fixing up to homotopy; this is cited.

*Proof.* (1) is Lemmas 1 and 3 of *Twist as specialization*, which are operator identities. (2) The chain-map and flow statements are the Lemma of *Ultralocal pushforward*. For the quasi-isomorphism filter by powers of $\hbar$: modulo $\hbar$ the map is the classical elimination of the acyclic variables, a quasi-isomorphism because $[Q_{\rm tw},\mathsf h']=N_{\rm ac}$ holds on all functionals (Lemma 1 of *Rigidity and anomaly matching*, without the locality restriction); the filtration is complete. $\square$

**What "the loop-corrected supercharge" means.** The $\hbar$-adic filtration of the complex of observables gives a spectral sequence. $E_1$ is the classical cohomology, the semi-chiral ring of the physical theory computed with $Q_{\rm BRST}+\xi_0Q$. The differential $d_1$ is the one-loop correction to the supercharge on classically closed operators, $d_2$ the two-loop correction on what survives, and so on. Lifting a classical operator to a quantum observable involves choices (the renormalization of the composite operator); they change representatives, not the pages. Since every map in the chain respects the filtration and is a quasi-isomorphism modulo $\hbar$, the spectral sequences of the physical and holomorphic theories agree from $E_1$ on.

So the answer to the difficulty with composite operators is that the object with invariant meaning is the cohomology of the observable complex with its $\hbar$-filtration, and that object is the same on both sides.

Not shown here: the compatibility with supports and with the factorization product in detail. The dressing is local and multiplicative; the pushforward uses a Gaussian of width $\sqrt L$, so cross-contractions between separated observables vanish as $L\downarrow0$. I have not written this out.

## 2. Dictionary

$\pi'$ sends each linear coordinate to the holomorphic operator it is cohomologous to ($v$ = holomorphic momenta, i.e. $\partial_z$):

| physical | holomorphic | | physical | holomorphic |
|---|---|---|---|---|
| $V_1,V_2,V_3,V_4$ | $A^{0,1}$ (the $(0,1)$ part) | | $\bar\phi,\bar\psi,\bar F$ | $\gamma^{0,0},\gamma^{0,1},\gamma^{0,2}$ |
| $\bar\lambda_{\dot1},\bar\lambda_{\dot2}$ | $\tfrac i2v_2\,c,\ -\tfrac i2v_1\,c$ | | $\phi,\psi_2,F$ | $0$ |
| $D$ | $-(v\!\cdot\!A^{0,1})$ | | $\psi_1$ | $\beta^{2,0}$ |
| $\lambda_2$ | $A^{0,2}$ | | $\bar\phi^+,\bar\psi^+,\bar F^+$ | $\beta^{2,2},\beta^{2,1},\beta^{2,0}$ |
| $\lambda_1,\ c',\ B$ | $0$ | | $\phi^+$ | $v\!\cdot\!\gamma^{0,1}$ |
| $\lambda_2^+,\ c^+$ | $B^{2,0},\ B^{2,2}$ | | $\psi_1^+$ | $-\gamma^{0,2}$ |
| $V^+_\mu$ | $B^{2,1}$ plus $\tfrac v2A^{0,2}$ | | | |

The linear operators annihilated by the differential are $c$ and $B^{2,0}$ (vector) and $\gamma^{0,0}$, $\beta^{2,0}$ (chiral), with their holomorphic derivatives. In particular the gaugino $\bar\lambda$ is a holomorphic derivative of the ghost and $D$ is $-\partial^*\!A$ in cohomology.

## 3. One-loop test: the anomaly of a charged chiral multiplet

**Setting.** A chiral multiplet of unit charge in a background Abelian vector multiplet $(c,V_\mu,\lambda,\bar\lambda,D)$, twisted at $\xi_0=(1,0)$. Twelve cubic couplings were written with unknown coefficients; the twisted master equation, with the background transforming by the twisted differential of the vector multiplet, has a one-dimensional solution space. Besides the minimal couplings it fixes $i\,\bar F^+(\xi\lambda)\bar\phi$, $i\,\bar\phi\lambda\psi$, $i\,D\bar\phi\phi$ and $-2i\,\phi\bar\lambda\bar\psi$. Without the background gaugino there is no solution.

**The defect.** The one-loop failure of the master equation is the transport of $QI+\tfrac12\{I,I\}_\varepsilon$, which by the classical master equation equals $\tfrac12(\{I,I\}_\varepsilon-\{I,I\}_0)$. For three background legs it is a sum of wheels with three vertices and one marked edge carrying $e^{-\varepsilon q^2}-1$:

$$
\Theta=\int\!\frac{d^4q}{(2\pi)^4}\sum_{(X,Y,Z)}N_{XYZ}(q)\,\big(e^{-\varepsilon q^2}-1\big)\,C(q+p_X)\,C(q+p_X+p_Y),\qquad C(k)=\int_\varepsilon^Le^{-tk^2}dt .
$$

The sum runs over the three cyclic orderings of the legs, one for each position of the marked edge; an ordering contains both orientations of the loop. The reversed orderings are the same graphs with the loop momentum reversed and must not be added: the defect contains $\tfrac12\{I,I\}$, that is $\{I_Z,I_X\}$ once. *(Corrected in Stage 11: the first version of this note summed all six orderings and so counted every graph twice. All numbers below are the corrected ones, half of those first reported; the equality of the two sides was never affected.)*

The numerators $N$ were computed exactly, as polynomials in the loop and external momenta, by Wick contraction in the engine with polynomial coefficients. The part of second order in the external momenta reduces to six elementary integrals over $(t,s)$, functions of $\varepsilon/L$, whose limit $\varepsilon/L\to0$ is taken in closed form.

**Two computations of the same component.** Take the component with one ghost and two $A^{0,1}$ legs. Write $a_B,a_C$ for the two gauge legs, $v_A,v_B,v_C$ for the holomorphic momenta, and

$$
X=\epsilon^{ij}\epsilon^{\bar\imath\bar\jmath}\,v^B_iv^C_j\,a^B_{\bar\imath}a^C_{\bar\jmath},\qquad Y=(v_A\!\cdot a_B)(v_A\!\cdot a_C),\qquad \epsilon^{\mu\nu\rho\sigma}\operatorname{tr}(c\,\partial_\mu V_\nu\partial_\rho V_\sigma)\big|_{\rm hol}=2X .
$$

*Holomorphic side:* the $\beta\gamma$ system in the gauge $\bar\partial^*$, vertices restricted by $R$. Each position of the marked edge contributes $\tfrac43X$.

*Physical side:* all matter fields, gauge $q^2H_0^{-1}$; after restriction each position of the marked edge again contributes $\tfrac43X$. By the dictionary the component receives contributions from every background leg whose image contains $c$ or $A^{0,1}$: the ghost or $\bar\lambda$ in the first slot, $V$ or $D$ in the others.

| background legs | physical side, units $1/16\pi^2$ |
|---|---|
| $(c,V,V)$ | $\tfrac43X$ |
| $(c,V,D)$ | $-\big(1+2\log\tfrac32\big)(Y-X)$ |
| $(\bar\lambda,V,V)$ | $Y+\tfrac53X$ |
| $(\bar\lambda,V,D)$ | $2\log\tfrac32\,(Y-X)$ |
| $(c,D,D)$, $(\bar\lambda,D,D)$ | $0$ |
| **total** | $4X$ |
| **holomorphic side** | $4X$ |

The two sides agree exactly; the difference is zero as a polynomial. Logarithms of $\varepsilon/L$ cancel within each row. The regulator-dependent constants $\log\tfrac32$ cancel between rows, as does the structure $Y$, which is not closed by itself.

**Reading.** The familiar consistent gauge anomaly, the row $(c,V,V)$, is one third of the holomorphic anomaly. Since $\epsilon\operatorname{tr}(c\,dV\,dV)$ restricts to $2X$, the row is $\tfrac1{24\pi^2}\,\epsilon\operatorname{tr}(c\,dV\,dV)$: the standard consistent anomaly of one Weyl fermion, the value of *Chiral anomaly*. The other two thirds are the supersymmetric completion, carried by the gaugino and the auxiliary field, which the twist turns into ghost and gauge-field components. With the plain marked edge $e^{-\varepsilon q^2}$ the physical side has a logarithmic divergence in the row $(c,V,D)$; the subtraction $-1$ removes it. If the $U(1)$ is a flavour symmetry with a background ghost, this is the Konishi anomaly, and the statement is that its coefficient computed from the twisted theory equals the one computed from the full multiplet.

This is a test of the main theorem at one loop in a setting with nonlinear supersymmetry, different diagrams on the two sides, and no adjustable normalization.

## Checks

| File | What |
|---|---|
| `check_letters.py` | the dictionary, from $\pi'$ of Stage 1 |
| `matter.py` | twelve couplings, solution space of dimension one; dimension zero without the background gaugino |
| `konishi.py` | exact numerators of the wheels, both sides, all orderings (`wheels.pkl`) |
| `integrate.py` | the six elementary integrals, the limit, the restriction and the comparison |

## Proof boundary

Established: the Proposition, given the cited statement on gauge independence; the dictionary; the equality of the two one-loop anomaly components above, as an exact computation.

Not established here:

- the factorization-algebra structure of the comparison (supports and products);
- (done in Stage 11 for the Konishi operator) a $d_1$ on a specific composite operator; the test above is the anomaly component, which is the coefficient entering such corrections, not the operator computation itself;
- the remaining components of the anomaly cocycle (those with $A^{0,2}$), which Stage 5 shows are tied to the one computed; one of them is computed in Stage 11: the background gaugino $\lambda_2$, whose image is $A^{0,2}$, with two legs from $\{c,\bar\lambda\}$. It is the Konishi anomaly, and its coefficient has, in absolute value, the ratio to the component above that the cocycle requires;
- (resolved in Stage 11) the absolute normalization: with the corrected count the $(c,V,V)$ row is $\tfrac1{24\pi^2}\,\epsilon\operatorname{tr}(c\,dV\,dV)$, in agreement with *Chiral anomaly*; the factor two of the first version was the double count of orderings;
- non-Abelian backgrounds and dynamical gauge fields at loop level.
