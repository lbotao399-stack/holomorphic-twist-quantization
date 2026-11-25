# The Wess–Zumino model end to end

Ungauged chiral multiplets on flat Euclidean four-space, polynomial superpotential $f(\Phi)=\sum_kg_k\Phi^k/k!$ with all couplings (masses included) treated as formal interaction parameters, off-shell auxiliaries kept. Costello heat-kernel quantization with $Q^{\rm GF}=q^2H_0^{-1}$; one commuting chiral ghost $\xi_0$. Conventions and solved coefficients as in Stage 1.

Write $W=[f(\Phi)]$ for the chiral vertex (the terms $F\,\partial f+\psi\psi\,\partial^2f$) and $\bar W$ for the antichiral one. The classical interaction is $I_{\rm cl}=W+\bar W$.

**Result.** At every scale and to all orders, the twisted physical effective interaction differs from $\bar W$ by an explicit $Q_s$-exact functional. $\bar W$ pushes forward exactly to the potential $\bar f(\gamma)$ of the $\beta\gamma$ system on $\Omega^{0,\bullet}(\mathbb C^2)\oplus\Omega^{2,\bullet}(\mathbb C^2)[1]$, which has no Feynman diagrams. So for this model "quantize then twist" and "twist then quantize" agree through explicit regularized homotopies.

## Step A — twist is specialization

The supersymmetry transformations are linear, so $J^{\ge3}=0$ and by *Twist as specialization* (remark on linear supersymmetry)

$$
J^{\rm tw}[L]=I[L]\big|_{\xi=0},\qquad\text{twisted master equation}\iff Q_sI_n[L]=0\ \ \forall n .
$$

$Q_s$-invariance holds because $[Q_s,\mathsf G]=0$ makes the propagator invariant, the heat kernel is scalar, and singular parts of invariant functionals are invariant. No antifield occurs in $I[L]$, so $Q_{\rm BV}I=0$, $(I,I)_L=0$, $\Delta_LI=0$.

## Step B — the coupling multiplet gives an exact homotopy in $g$

Promote each $g_k$ to a constant chiral multiplet $(g_k,\psi_{g_k},F_{g_k})$ and replace $g_k\Phi^k$ by the $\mathcal F$-term of the product. With $\delta_{\rm ext}g=\xi\psi_g$, $\delta_{\rm ext}\psi_g=\xi F_g$, the classical action is invariant under $\mathcal Q=Q_s+\delta_{\rm ext}$. $\mathcal Q$ is linear, independent of the cutoffs, and commutes with $\partial_P$, so the effective family with invariant subtractions obeys $\mathcal Q\,I[L]=0$. Its coefficient of $\psi_{g}$ (the component paired with $\xi_0$) at $\psi_g=F_g=0$ reads

$$
\partial_{g_k}I[L]=Q_s\Lambda_k[L],\qquad \Lambda_k[L]=\frac{\partial I[L]}{\partial\psi_{g_k}}\Big|_{\psi_g=F_g=0}.
$$

$\Lambda_k[L]$ is the renormalized insertion of the fermionic partner of the coupling; classically $\Lambda_3=-\phi^2\psi_1$ for $f=g\Phi^3$ (the sign and normalization are solved, not assumed). It contains no antifields, so $Q_{\rm BV}\Lambda=(I,\Lambda)_L=\Delta_L\Lambda=0$ and, for $Z=e^{I/\hbar}$,

$$
\partial_{g_k}Z[L]=\hbar^{-1}(Q_{\rm tw}+\hbar\Delta_L)\big(\Lambda_k[L]\,Z[L]\big),\qquad Q_{\rm tw}=Q_{\rm BV}+Q_s .
$$

The pair $(I[L],\,dg\,\Lambda[L])$ is therefore a quantization over $\Omega^\bullet$ of the line of couplings: the twisted theories at different chiral couplings are homotopic, with an explicit regularized homotopy.

## Step C — at $g=0$ nothing contracts

With only antichiral vertices there is no diagram: every propagator of the physical gauge joins a chiral leg to an antichiral one. Hence, with no subtraction,

$$
I[L]\big|_{g=0}=\bar W\qquad\text{for all }L .
$$

Integrating Step B,

$$
I[L]=\bar W+Q_s\,X[L],\qquad X[L]=\int_0^g\Lambda[L](g')\,dg',\qquad
Z[L]=e^{\bar W/\hbar}+(Q_{\rm tw}+\hbar\Delta_L)\int_0^g\hbar^{-1}\Lambda[L]Z[L]\,dg' .
$$

## Step D — change of polarization and pushforward at $g=0$

By Stage 1, R5, $G_{\rm phys}$ and $G_{\rm split}$ anticommute for the chiral multiplet, so $G_s=(1-s)G_{\rm phys}+sG_{\rm split}$ is a path of gauge fixing operators. Over $\Omega^\bullet([0,1])$ the propagator has the components $G_s$ and $ds\,G_{\rm phys}G_{\rm split}$ (up to scalar functions of $q^2$). Neither contracts two antichiral legs, for any $s$. So the constant family $\bar W$ is a quantization along the whole path: at $g=0$ the change of gauge is the identity.

In the split gauge apply *Ultralocal pushforward*. No acyclic contraction joins two antichiral vertices, so

$$
I_{\rm hol}[L]=R\,\bar W=\bar f(\gamma)\big|_{(0,2)}\qquad\text{for all }L,
$$

a constant-coefficient polynomial in the $\gamma$ coordinates alone, with $\gamma^{0,0}=\bar\phi$, $\gamma^{0,1}\sim\bar\psi$, $\gamma^{0,2}\sim\bar F-\psi_1^+$. In the reduced theory the only propagator joins $\gamma$ to $\beta$, so there are no diagrams, $\Delta^H_L\bar f(\gamma)=0$ and $(\bar f,\bar f)_L=0$: this is the unique diagram-free quantization of the $\beta\gamma$ system with potential $\bar f$.

For comparison, at $g\ne0$ the split gauge does contract $\bar F$ with $F$ ultralocally and produces $|\partial f|^2$ on the full field space; it vanishes on restriction because $R\,\phi=0$, and so does the chiral vertex, $R\,W=0$.

## Theorem

For the Wess–Zumino model with polynomial superpotential, heat-kernel quantized in the gauge $q^2H_0^{-1}$:

1. the specialization at $\xi_0$ of the equivariant family is the quantization $J^{\rm tw}[L]=I[L]|_{\xi=0}$ of the twisted theory (Step A);
2. it is joined to the constant family $\bar W$ by the homotopy $\Lambda[L]$ of Step B, and $I[L]=\bar W+Q_sX[L]$ as an identity of functionals at each $L$;
3. $\bar W$ is carried, by a constant family along a path of gauge fixing operators and then by the ultralocal pushforward, to $\bar f(\gamma)$, the diagram-free quantization of the holomorphic theory.

The only renormalized object in the chain is the insertion $\Lambda[L]$.

## Corollary — the Wilsonian superpotential

The same argument with the antichiral supercharge and the conjugate coupling multiplet gives $I[L]=W+\bar Q_s\bar X[L]$. On the test configuration of *Wilsonian superpotential* (constant $\phi^i,\mathcal F^i$, everything else zero) every $\bar Q_s$-variation of a field vanishes, so $\bar Q_s\bar X[L]$ vanishes there and

$$
I[L]\big|_{\rm test}=\mathcal F^i\partial_if(\phi)\qquad\text{at every finite }L,\ \text{at fixed coordinates},
$$

which is the ungauged statement of that note, obtained here in components without superspace graph analysis. $\bar X[L]$ is regular at zero momentum for finite $L$ because the propagator numerator multiplies $(1-e^{-Lq^2})/q^2$. I have not compared normalizations with that note.

## Checks

`check_wz_chain.py`, exact arithmetic on the modes $\pm p,\pm k,\pm(k+p)$ at two generic rational momentum sets, cubic $f$:

| Step | What | Result |
|---|---|---|
| — | vertices fixed by $Q_s$-invariance | $F\phi^2+\phi\,\psi\psi$, $\bar F\bar\phi^2+\bar\phi\,\bar\psi\bar\psi$ |
| B | chiral vertex $=c\,Q_s(\phi\phi\psi_1)$ | $c=-1$ |
| B | one loop, two-point integrand: $\partial_gW_1=Q_s\Lambda_1$ | exact |
| C | physical gauge: no contraction between antichiral vertices | holds |
| D | no pair of antichiral legs contracted by $G_{\rm phys}$, $G_{\rm split}$, $G_{\rm phys}G_{\rm split}$ | holds |
| D | $R\,W=0$; $R\,\bar W\ne0$, $Q_{\rm tw}$-closed, $\gamma$ coordinates only, constant coefficients | holds, same at both momentum sets |
| D | $R\,\partial_{h'}(I_3I_3)=0$ and $R\,\partial_{h'}^2(I_3I_3)=0$ although $\partial_{h'}(I_3I_3)\ne0$ | holds |
| D | reduced vertex: $\Delta=0$, self-bracket $0$, no $\bar\partial^*$ contraction | holds |

The one-loop invariance $Q_sI_1=0$ of Step A was checked in Stage 2 (`check_wz_loop.py`).

## Proof boundary

Established: Steps A–D and the theorem, given Costello's construction of the effective family and its naturality under a linear, cutoff-independent symmetry acting also on constant external parameters. The machine checks are for cubic $f$ and low orders; the propagator statements of Steps C and D do not depend on $f$.

Not established here:

- the change of gauge at $g\ne0$; it was not needed, because Step B is done in the physical gauge;
- the constant-family statement of Step D inside Costello–Gwilliam's formalism for families of gauge fixing operators, beyond the check that none of the three kernels contracts antichiral legs;
- that the pushforward is an equivalence of quantization spaces (Stage 5);
- observables and operator products (Stage 6);
- anything with gauge fields. There the supersymmetry is nonlinear, $J^{\rm tw}\ne I|_{\xi=0}$, and no coupling can be switched off to remove all diagrams.
