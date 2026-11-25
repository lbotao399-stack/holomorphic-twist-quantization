# The one-loop supercharge $Q_1$, holomorphic and physical

Full statements and proofs: Sections 7 and 8 of the article (`article/main.pdf`). This note records the results and what each script does.

## Holomorphic side

Letters: the zero-form components $c=A^{0,0}$, $\gamma=\gamma^{0,0}$, $b=B^{2,0}$, $\beta=\beta^{2,0}$ and their holomorphic derivatives. Classical supercharge: $Q_0c=c^2$, $Q_0\gamma=c\cdot\gamma$, $Q_0\beta=c\cdot\beta+\partial\bar W/\partial\gamma$, $Q_0b=[c,b]+\mu(\gamma,\beta)$.

**Letter model.** With the odd pairing $\Pi$ ($c\leftrightarrow b$, $\gamma\leftrightarrow\beta$) there is a unique cubic function $\mathcal W$ with $Q_0=(\mathcal W,\cdot)_\Pi$; it is the interaction read on zero-forms.

**Formula.** For two letters at $z+a$ and $z+b$,

$$
Q_1\big[X(z+a)Y(z+b)\big]=\frac1{16\pi^2}\int_{0\le s\le t\le1}ds\,dt\;\epsilon^{ij}\,\mathsf T_\Pi\big(XY;\ \partial_i\mathcal W|_{z+a+s(b-a)},\ \partial_j\mathcal W|_{z+a+t(b-a)}\big),
$$

where $\mathsf T_\Pi$ is the triangle contraction of the three functions with $\Pi$. The two inserted letters sit on the straight segment between the two original letters, in order. For letters at the same point the integral is $\tfrac12$.

**Derivation.**

1. Form-degree counting: only wheels with the operator and two interaction vertices contribute on letters.
2. Numerator (`wheel.py`): for each position $c$ of the heat-kernel edge, numerator $=\epsilon^{ij}v_i(k_a)v_j(k_b)\times\mathsf T_\Pi$. Checked by exact Wick contraction for all sixteen ordered pairs of letters, all external monomials, two momentum configurations. The three positions give the same coefficient; six pairs give zero.
3. Gaussian integral: the mean of the holomorphic loop momenta turns the numerator into $x_c\,\epsilon^{ij}v_i(p_1)v_j(p_2)$; the measure on the region where $x_c$ is largest is $dx/x_c$; the three regions tile the simplex with flat measure.

**Rules for matrix letters** (planar, adjacent letters; prefactor $N/16\pi^2$, segment integral, $\epsilon^{ij}\partial_i\cdot\,\partial_j\cdot$ understood; $\bar W=\tfrac\lambda3\operatorname{tr}\gamma^3$):

| pair | result | pair | result |
|---|---|---|---|
| $\gamma\beta$, $\beta\gamma$ | $+cc$ | $bb$ | $-cb+bc-\gamma\beta+\beta\gamma$ |
| $cb$, $bc$ | $-cc$ | $b\beta$, $\beta b$ | $-c\beta-\beta c-\lambda\gamma\gamma$ |
| $\gamma b$, $b\gamma$ | $-c\gamma+\gamma c$ | $\beta\beta$ | $\lambda(-c\gamma+\gamma c)$ |

Examples: $Q_1(\beta_I\gamma^I)=\frac1{32\pi^2}\epsilon^{ij}\operatorname{tr}_{\mathcal R}(\partial_ic\,\partial_jc)$ and $Q_1(b_Ac^A)=-\frac1{32\pi^2}\epsilon^{ij}\operatorname{tr}_{\rm adj}(\partial_ic\,\partial_jc)$.

## Inverse transfer (`dictionary.py`)

| holomorphic letter | closed physical representative | on shell |
|---|---|---|
| $c$ | $c$ | $c$ |
| $\gamma$ | $\bar\phi$ | $\bar\phi$ |
| $\beta$ | $-(\psi_1+\bar F^+)$ | $-\psi_1$ |
| $b$ | $-i(\lambda_2^++f)$, $f=\tfrac12[\partial_1(V_1-iV_2)-\partial_2(V_3+iV_4)]$ | $-if$ |
| $\partial_1c,\ \partial_2c$ | | $-2i\bar\lambda_{\dot2},\ 2i\bar\lambda_{\dot1}$ |

The ghost is normalized by $Q_0c=c^2$ (minus the ghost of the earlier notes). Pairings: $\Pi(\rho\bar\phi,\rho\psi_1)=-\tfrac12$, $\Pi(c,\rho\lambda_2^+)=i$.

## Physical side

$Q_1^{\rm phys}=\sigma\circ Q_1\circ\rho$ on classical cohomology. On the on-shell letters $c,\bar\phi,\psi_1,f$:

| pair | result | pair | result |
|---|---|---|---|
| $\bar\phi\psi_1$, $\psi_1\bar\phi$ | $-cc$ | $ff$ | $-icf+ifc-\bar\phi\psi_1+\psi_1\bar\phi$ |
| $cf$, $fc$ | $-icc$ | $f\psi_1$, $\psi_1f$ | $-i(c\psi_1+\psi_1c)+i\lambda\bar\phi\bar\phi$ |
| $\bar\phi f$, $f\bar\phi$ | $-ic\bar\phi+i\bar\phi c$ | $\psi_1\psi_1$ | $\lambda(-c\bar\phi+\bar\phi c)$ |

Konishi anomaly: $Q_1(\bar\phi^I\psi_{1I})\simeq\dfrac{g^2}{8\pi^2}\,\epsilon^{\dot\alpha\dot\beta}\operatorname{tr}_{\mathcal R}(\bar\lambda_{\dot\alpha}\bar\lambda_{\dot\beta})$, with $Q_0(\bar\phi^I\psi_{1I})=-\bar\phi^I\partial\bar W/\partial\bar\phi^I$.

## Proof boundary

- Derived through the transfer. Every entry is confirmed by a direct one-loop computation in the physical theory: the Konishi operator in closed form (Stage 11), and all sixteen pairs with a dynamical gauge multiplet and up to two derivatives on the letters (Stage 12).
- Signs and coefficients of the rules: machine-verified in the matrix setting; the general formula is the same identity, multilinear in the vertex tensors.
- Normalization: tied to the standard chiral anomaly $\tfrac1{24\pi^2}\epsilon\operatorname{tr}(c\,dV\,dV)$ through the corrected Stage 6 computation and the species-resolved wheel of Stage 11 (one flavour, one orientation: $\mp\tfrac1{32\pi^2}\epsilon^{kl}\epsilon^{ij}c\,\partial_iA_k\partial_jA_l$). The first version of the cross-check `anomaly_check.py` quoted twice this value on both sides: its loop carried two flavours, and Stage 6 counted the orderings twice. Not compared with a superspace normalization or with Budzik–Gaiotto–Kulp–Williams–Wu–Yu.
- The passage from the ghost letter complex to gauge-invariant operators with covariant derivatives is the standard one, not written out.
- $Q_2$ is not computed.
