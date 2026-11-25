# The Konishi coefficient by a direct loop computation in the physical theory

Stage 10 derived $Q_1^{\rm phys}$ through the transfer. This stage computes one entry directly in the physical theory, with all component fields and the cutoff, and compares.

## Result

For a chiral multiplet in a representation $\mathcal R$, in the conventions of the notes,

$$
Q_1\big(\bar\phi^I\psi_{1I}\big)\;=\;\frac{i\,g^2}{16\pi^2}\operatorname{tr}_{\mathcal R}\big(\partial_ac\;\bar\lambda_{\dot a}\big)\;=\;\frac{g^2}{8\pi^2}\,\epsilon^{\dot\alpha\dot\beta}\operatorname{tr}_{\mathcal R}\big(\bar\lambda_{\dot\alpha}\bar\lambda_{\dot\beta}\big)\;+\;Q_0\Big[\frac{i\,g^2}{16\pi^2}\operatorname{tr}_{\mathcal R}\big(W_a\bar\lambda_{\dot a}\big)\Big]
$$

at the bilinear level, where $\partial_a$ is the holomorphic derivative with symbol $v_a$ and $W_1=i(V_3+iV_4)$, $W_2=i(V_1-iV_2)$ are the holomorphic components of the gauge field. The first expression is what the graphs give; the second is the same class. The coefficient of the gaugino bilinear is $g^2/8\pi^2$, the value obtained through the transfer in Stage 10, with the same sign.

| quantity (units $1/16\pi^2$, coefficient of $\eta\,\epsilon^{ij}v^B_iv^C_j\,c_Bc_C$ after restriction) | value |
|---|---|
| direct, physical theory | $1$ |
| direct, holomorphic theory in the same engine | $1$ |
| prediction of the transfer, $\frac{g^2}{8\pi^2}\epsilon\bar\lambda\bar\lambda$ | $1$ |

## Setting

Stage 6: a chiral multiplet of unit charge in a background Abelian vector multiplet, twisted at $\xi_0=(1,0)$, all matter fields, gauge $q^2H_0^{-1}$. For matter in $\mathcal R$ the two background vertices carry generators and the loop gives $\operatorname{tr}_{\mathcal R}(t_At_B)$; nothing else changes at the bilinear level.

**The operator.** $D\psi_1=-F$ and $D\bar F^+=F$, so $O=\bar\phi(\psi_1+\bar F^+)$ is closed; it is the closed form of the on-shell operator $\bar\phi\psi_1$. In the solved couplings of Stage 6 the background gaugino $\lambda_2$ multiplies exactly $-i\,\bar\phi(\psi_1+\bar F^+)$: the Konishi operator is the operator sourced by the gaugino of a flavour vector multiplet. Since $\rho(\lambda_2)=A^{0,2}$, the computation below is the component $(A^{0,2};c,c)$ of the anomaly cocycle whose component $(c;A^{0,1},A^{0,1})$ was computed in Stage 6.

**The defect.** Couple $O$ to an odd source $\eta$. The $\eta$-linear part of the one-loop failure of the master equation is the sum of the wheels with the three vertices $\eta O$, $I_B$, $I_C$, with one marked edge carrying $e^{-\varepsilon q^2}-1$ and two propagators $C(k)=\int_\varepsilon^Le^{-tk^2}dt$; the marked edge comes from $\{I,\eta O\}_\varepsilon-\{I,\eta O\}_0$ and from $\tfrac12(\{I,I\}_\varepsilon-\{I,I\}_0)$. For an odd source it equals $-\eta\,Q_1O$. The signs were checked in the engine: the explicit bracket is the one derived from the BV Laplacian, the free differential is $\{S_2,\cdot\}$, and $[Q,\partial_P]=q^2\Delta_0$.

**Which legs.** $Q_1O$ has twisted degree 2 and weight 4. The only background coordinates of degree 1 are $c$ and $\bar\lambda$, so the bilinear part has legs in $\{c,\bar\lambda\}$. One-loop counterterms of $O$ are functionals of the background and change the defect by $D$-exact terms only.

**Counting.** The defect is the sum over the three positions of the marked edge. An ordering $(X,Y,Z)$ and its reverse are the same graphs with the loop momentum reversed; the script checks that the two halves are equal and takes one.

## Computation

1. *Numerators* (`konishi_direct.py`): exact polynomials in the loop and external momenta, all orderings, both sides.
2. *Graphs.* On the physical side only the mixed legs $(c,\bar\lambda)$ occur. The graph is: $O$, the Yukawa vertex $\phi\bar\lambda\bar\psi$, and a BRST vertex $\Phi^+c\,\Phi$ attached through the marked edge. There is no graph with two gaugino legs (it would need a contraction of $\bar\psi$ with $\phi$) and none with two ghost legs. The term $\bar\phi\bar F^+$ of the operator contributes nothing on the physical side.
3. *Integrals* (`integrate_direct.py`): three elementary integrals, $J(i,j,n)=\int_1^\infty\!\!\int_1^\infty u^iv^j\big[(1+u+v)^{-n}-(u+v)^{-n}\big]$; they converge, so there is no $\log(\varepsilon/L)$. Every ordering is rational: the constant $\log\tfrac32$ of Stage 6 does not appear.

| legs | physical, $O=\bar\phi\psi_1$ | physical, $O=\bar\phi\bar F^+$ | holomorphic, each of the two terms |
|---|---|---|---|
| $c(B)\,\bar\lambda_{\dot a}(C)$ | $-i\,v^B_a$ | $0$ | — |
| $\bar\lambda_{\dot a}(B)\,c(C)$ | $+i\,v^C_a$ | $0$ | — |
| $c(B)\,c(C)$ | $0$ | $0$ | $\tfrac12\epsilon^{ij}v^B_iv^C_j$ |
| $\bar\lambda\bar\lambda$ | $0$ | $0$ | — |
| restricted, $/\epsilon^{ij}v^B_iv^C_j$ | $1$ | $0$ | $\tfrac12+\tfrac12=1$ |

So the defect is $-\tfrac{i}{16\pi^2}\,\eta\,(\partial_ac)\,\bar\lambda_{\dot a}$, and $Q_1(\bar\phi\psi_1)=\tfrac{i}{16\pi^2}(\partial_ac)\bar\lambda_{\dot a}$.

## The class

In the background complex $Dc=D\bar\lambda=0$ and (`check_class.py`)

$$
DW_1=v_1c-2i\bar\lambda_{\dot2},\qquad DW_2=v_2c+2i\bar\lambda_{\dot1}.
$$

Hence $(\partial_ac)\bar\lambda_{\dot a}=D(W_a\bar\lambda_{\dot a})-2i\,\epsilon^{\dot\alpha\dot\beta}\bar\lambda_{\dot\alpha}\bar\lambda_{\dot\beta}$, and the identity

$$
\text{defect}\;=\;-\,\eta\,\frac{2}{16\pi^2}\,\epsilon^{\dot\alpha\dot\beta}\bar\lambda_{\dot\alpha}\bar\lambda_{\dot\beta}\;+\;D\Big(\eta\,\frac{i}{16\pi^2}\,W_a\bar\lambda_{\dot a}\Big)
$$

holds exactly, polarised on the two legs, as checked in the engine. Reading: the cutoff is not gauge invariant, the bare composite operator needs the finite counterterm $-\tfrac{i\hbar}{16\pi^2}W_a\bar\lambda_{\dot a}$, and for the operator so renormalised the one-loop supercharge gives the gauge-invariant gaugino bilinear with coefficient $g^2/8\pi^2$.

Equivalently, restriction to holomorphic backgrounds ($c\mapsto c$, $\bar\lambda_{\dot1}\mapsto\tfrac i2v_2c$, $\bar\lambda_{\dot2}\mapsto-\tfrac i2v_1c$) is a quasi-isomorphism and sends the defect to $+\tfrac1{16\pi^2}\eta\,\epsilon^{ij}v^B_iv^C_j\,c_Bc_C$, which is the image of $-\eta\,\tfrac1{8\pi^2}\epsilon\bar\lambda\bar\lambda$.

## Two corrections to earlier stages

The check exposed two factors of two that had cancelled in the cross-check of Stage 10. Neither touches a theorem.

1. **Stage 6 counted every graph twice.** It summed the six orderings of the wheel; the reversed orderings are the same graphs. Corrected, the total is $4X$ (not $8X$) on both sides and the row $(c,V,V)$ is $\tfrac43X=\tfrac1{24\pi^2}\epsilon\operatorname{tr}(c\,dV\,dV)$: the standard consistent anomaly, the value of *Chiral anomaly*. This is the factor two left untraced in Stage 6. The equality of the two sides is unchanged.
2. **The loop of `stage10/anomaly_check.py` carried two flavours.** `anomaly_species.py` resolves it: gauge multiplet $0$, each flavour $-\tfrac12$, each placement of the marked edge $-\tfrac16$. So one flavour and one orientation give $\mp\tfrac1{32\pi^2}\epsilon^{kl}\epsilon^{ij}c\,\partial_iA_k\partial_jA_l$ (not $\mp\tfrac1{16\pi^2}$), and the two orientations give $4X$ in the normalization of Stage 6, the corrected total.

Unchanged: Theorem 22 (the formula for $Q_1$ and its prefactor), the rule tables, the dictionary, Theorem 23. They are now tied to the textbook anomaly: the placement value $\tfrac16$ of Theorem 22 gives $4X$ for the three-vertex wheel, which is three times the row $(c,V,V)$, which is $\tfrac1{24\pi^2}$. The component computed here and the component of Stage 6 also have, in absolute value, the ratio required by the cocycle $\int\mathcal A\,\partial\mathcal A\,\partial\mathcal A$: both are $\tfrac12$ in units $1/16\pi^2$.

## Checks

| File | What |
|---|---|
| `konishi_direct.py` | closedness of $O$; exact numerators of the operator wheels, six orderings, both sides (`wheels.pkl`) |
| `integrate_direct.py` | closed forms of the elementary integrals (confirmed numerically); the two halves of the orderings are equal; components; restriction; comparison with the prediction |
| `check_class.py` | sign conventions (a)–(c); the gaugino sources the closed operator; $DW_a$; the exact identity for the class |
| `anomaly_species.py` | the three-vertex wheel of Stage 10 resolved by species |

## Proof boundary

Established, as exact computations: the bilinear part of $Q_1(\bar\phi\psi_1)$ in the physical theory with a background vector multiplet, in the half-supersymmetric gauge with the heat-kernel cutoff; its class; its equality with the holomorphic computation and with the value derived through the transfer, sign included; the two corrections.

Not established here:

- the other entries of the table of $Q_1^{\rm phys}$ (gauge letters, superpotential terms); they need loops of the dynamical vector multiplet, which this engine does not have. *(Done in Stage 12 with a new engine: all sixteen entries agree.)*
- the part of $Q_1(\bar\phi\psi_1)$ with matter legs (graphs with an internal gauge line). It carries no class: there is no cohomology with these quantum numbers for generic $R$-charge;
- the terms of higher order in the background fields, which complete $\epsilon\operatorname{tr}\bar\lambda\bar\lambda$ and the counterterm non-Abelianly; they are fixed by closedness;
- a comparison with a superspace normalization. The number is fixed relative to the standard chiral anomaly, not to a superspace convention;
- the sign of the cocycle ratio in the last remark of the previous section.
