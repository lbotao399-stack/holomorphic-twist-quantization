# The BV canonical transformation in BMHV

[Paper I, action and bracket](../papers/I_dr_axiomatic/sections/s02_axioms.tex) · [Matter](../papers/I_dr_axiomatic/sections/s09_general.tex) · [Paper III, component action](../papers/III_twist_axiomatic/sections/s02_axioms.tex) · [Classical twist](../papers/III_twist_axiomatic/sections/s04_twistmap.tex) · [Component generator](../papers/III_twist/supp_twist.tex). The calculation uses commit `7f1191e`.

## 1. Undo the gauge fixing before shifting antifields

Use Paper I's bare Batalin–Vilkovisky (BV) action $S_0$ in Breitenlohner–Maison–’t Hooft–Veltman dimensional regularization (BMHV), $d=4-2\epsilon$. The single regulator is $\epsilon=(4-d)/2$. Here $M=(\mu,m)$ splits a vector into its Euclidean four-dimensional and evanescent components. The barred components are $\mu=0,1,2,3$. The hat metric has $\hat g^m{}_m=-2\epsilon$. The invariant form $\kappa_{AB}$ pairs adjoint slots. For fields and ghosts $\Phi^\Lambda$ with antifields $\Phi^\ddagger_\Lambda$, the BV bracket has $\{\Phi^\ddagger_\Lambda,\Phi^\Sigma\}_d=\delta^\Sigma{}_\Lambda$ with the position delta function understood. The antifield occurs on the right.

Fix the constant supersymmetry ghost $\xi=\xi_0\otimes u$ selecting $Q_-$, with $\xi_0{}^a=\delta^a{}_{-}$, $a=+,-$, and the commuting hat spinor $u^{\mathsf T}\hat C u=1$. The Weyl slots are $a,\dot a$, the Dirac slots $\alpha=1,2,3,4$, and a hatted spinor slot belongs to the formal hat Clifford factor. The charge conjugation matrix is $C=\operatorname{diag}(\varepsilon^{ab},\varepsilon_{\dot a\dot b})$, with $\varepsilon^{+-}=\varepsilon^{\dot+\dot-}=1=-\varepsilon_{+-}=-\varepsilon_{\dot+\dot-}$. Thus

$$
\begin{aligned}
(\xi_0)_\alpha&=(-1,0,0,0)_\alpha,&
\bar\xi_0{}^\alpha&=(\xi_0)_\beta C^{\beta\alpha}=(0,-1,0,0)^\alpha,\\
\bar\xi\gamma^\mu\xi&=0,&
\bar\xi\hat\gamma^m\xi&=(\bar\xi_0\gamma_5\xi_0)u^{\mathsf T}\hat C\Gamma^m u=0 .
\end{aligned}
$$

Here $\gamma^\mu=\bar\gamma^\mu\otimes 1$, $\hat\gamma^m=\gamma_5\otimes\Gamma^m$, $\gamma_5=\operatorname{diag}(1,1,-1,-1)$ and $\hat C\Gamma^m$ is antisymmetric. The translation ghost can be set to zero. The fixed ghosts are parameters in the remaining BV bracket.

Restore the multiplier $B'^A$ and its antifield before undoing the Lorenz–Feynman shift. With gauge potential $V_M{}^A$ and antighost $\mathfrak c'_A$,

$$
\begin{aligned}
\Psi_{\rm LF}&=-\int d^dx\,\mathfrak c'_A
  \left(\partial^M V_M{}^A+\tfrac12 B'^A\right),\\
B'^A\left(\mathfrak c'^\ddagger_A-\partial^M V_{MA}\right)-\tfrac12 B'^A B'_A
&=\tfrac12(\partial^M V_M-\mathfrak c'^\ddagger)^2
-\tfrac12(B'+\partial^M V_M-\mathfrak c'^\ddagger)^2 .
\end{aligned}
$$

The squares use $\kappa$. Setting $B'^\ddagger=0$ and integrating $B'$ reproduces Paper I, including $\tilde V^{M\ddagger}{}_A=V^{M\ddagger}{}_A+\partial^M\mathfrak c'_A$. On the extended space the inverse shift acts on every functional by $\exp(-\{-,\Psi_{\rm LF}\}_d)$. It leaves $B'^A\mathfrak c'^\ddagger_A$. Below $S_0$ and insertions are in these unshifted coordinates. The elimination of $B'$ was a Gaussian integral.

## 2. The term that survives in four dimensions

For any spinor $\chi$ the lift of its physical component and the dual lift are

$$
\chi_\alpha^\sharp=\chi_{(\alpha,\hat\alpha)}\hat C^{\hat\alpha\hat\beta}u_{\hat\beta},
\qquad
\chi^{\ddagger\alpha\sharp}=\chi^{\ddagger(\alpha,\hat\alpha)}u_{\hat\alpha}.
$$

Use the multiplicative lift on fields and their barred derivatives, integrating the lifted density over $d^dx$. A bracket of two lifts contracts $u^{\mathsf T}\hat C u=1$. Hence $\{X^\sharp,Y^\sharp\}_d=\{X,Y\}^\sharp$. No projection of an arbitrary internal BV contraction is needed.

For the chiral multiplet in representation $\mathcal R$ with slots $I,J$, the scalar, fermion and auxiliary field are $\phi^I,\psi_a{}^I,F^I$. Paper I uses $\Psi^I=(i\psi_a{}^I,-i\delta^{IJ}\bar\psi^{\dot a}{}_J)$, $P_L=(1+\gamma_5)/2$. Its fixed pairing $\delta_{IJ}$ enters the Majorana continuation. For $\sigma^\mu=(i1_2,\sigma_1,\sigma_2,\sigma_3)$ with the Pauli matrices and $\bar\sigma^\mu=(i1_2,-\sigma_1,-\sigma_2,-\sigma_3)$, $\bar\gamma^\mu=-i\left(\begin{smallmatrix}0&\sigma^\mu\\\bar\sigma^\mu&0\end{smallmatrix}\right)$. At $d=4$ the terms of `s09:eq:var` give

$$
\begin{aligned}
-\sqrt2\,\bar\xi_0P_L\Psi^I&=+i\sqrt2\,\psi_-{}^I,\\
\sqrt2(P_L\xi_0)_+F^I/i&=+i\sqrt2 F^I,\\
\sqrt2\,(\bar\gamma^\mu P_L\xi_0)^{\dot a}/(-i)
 &=-\sqrt2\,(\bar\sigma^\mu)^{\dot a+},\\
-\sqrt2\,\delta_{IJ}\bar\xi_0P_L\bar\gamma^\mu(\nabla_\mu\Psi)^J
 &=-\sqrt2(\nabla_{-\dot a}\bar\psi^{\dot a})_I,\\
2ig\,\bar\phi_J(t_A)^J{}_I\,\bar\xi_0P_L\lambda^A
 &=-2ig\,\bar\phi_J(t_A)^J{}_I\lambda_-{}^A .
\end{aligned}
$$

Here $g$ is the gauge coupling, $t_A$ acts on $\mathcal R$, $\lambda$ is the gaugino, $D$ the vector auxiliary field, $\nabla_{a\dot a}=(\sigma^\mu)_{a\dot a}\nabla_\mu$, $\lambda=(\lambda_a,-\bar\lambda^{\dot a})$, $\nabla_\mu\phi=\partial_\mu\phi-igV_\mu{}^A t_A\phi$ and the dual connection acts on $\bar\phi$. Paper III, `s02:eq:components`, gives $-i\sqrt2\psi_-$ on $\phi$, $+\sqrt2\nabla_{-\dot a}\bar\phi$ on $\bar\psi_{\dot a}$ and $+2g\bar\phi t_A\lambda_-{}^A$ in $Q_-\bar F$.

**Neutral chiral test.** At $g=0$ and on constant jets, $W',W''$ are the first two derivatives of the superpotential of one neutral multiplet. Since $\psi^a\psi_a=-2\psi_+\psi_-$ and $Q_-\psi_-=0$, Paper I as printed gives

$$
\begin{aligned}
\mathcal L_W &=-FW'-W''\psi_+\psi_-,\\
Q_-\mathcal L_W&=-i\sqrt2\,FW''\psi_- -i\sqrt2\,W''F\psi_-
=-2i\sqrt2\,FW''\psi_-,\\
\mathcal L_W+Q_-\left(-\tfrac i{\sqrt2}\psi_+ W'\right)
&=-2 W''\psi_+\psi_- .
\end{aligned}
$$

The first variation is the $W$ contribution to the antifield-independent density of $\tfrac12\{S_0,S_0\}_d|_{d=4}$. A canonical transformation transports it. It cannot turn it into an evanescent term.

Use $S_0'$ for the continuation with Paper III's physical variations and Paper I's hat terms unchanged. The **exact difference** in the original fields is

$$
\begin{aligned}
S_0-S_0'=\int d^dx\,\Big[&
2i\sqrt2\,\psi_-{}^I\phi^\ddagger_I
-2\sqrt2\,(\nabla_{-\dot a}\bar\phi)_I\,\bar\psi^{\ddagger\dot a I}\\
&-2(1+i)g\,\bar\phi_J(t_A)^J{}_I\lambda_-{}^A\,\bar F^{\ddagger I}
\Big]^\sharp .
\end{aligned}
$$

This difference vanishes in pure super Yang–Mills. For matter it vanishes on the original Lorenz–Feynman graph at zero external antifields, but changes the four-dimensional BV variations. It is fixed here by matching III while keeping every complement term unchanged. To recover the literal I calculation at any stage, transport $S_0-S_0'$ by the same map. The corresponding change of master defect is

$$
\tfrac12\{S_0,S_0\}_d-\tfrac12\{S_0',S_0'\}_d
=\{S_0',S_0-S_0'\}_d+\tfrac12\{S_0-S_0',S_0-S_0'\}_d .
$$

## 3. Shift the full action

Let $S_{\rm cl}=S_0'|_{d=4}$, $s_0=\{S_{\rm cl},-\}$ and $\mathcal E=S_0'-S_{\rm cl}^\sharp$. The curvature of $V$ is $F_{MN}{}^A=\partial_M V_N{}^A-\partial_N V_M{}^A+gC^A{}_{BC}V_M{}^B V_N{}^C$ with $[t_B,t_C]=iC^A{}_{BC}t_A$. Write $f_{\mu\nu}=F_{\mu\nu}$, $S^{MN}=-i[\gamma^M,\gamma^N]/4$ and $f_{ab}=-i(S_L^{\mu\nu})_a{}^c\varepsilon_{bc}f_{\mu\nu}$ using its left Weyl block. In the following four-dimensional component calculation the lift is understood on both sides.

Let $\varphi$ collect the dynamical fields and ghosts. For dimensionless canonical parameter $0\le t\le1$ the odd generator and the canonical substitution are

$$
\begin{aligned}
\Psi_{\rm tw}^\sharp=\int d^dx\,\Big[&
 \tfrac i2\kappa_{AB}f_{++}{}^A\lambda_-{}^B
 -\tfrac12\kappa_{AB}(D^A+i f_{+-}{}^A)\lambda_+{}^B\\
 &-\tfrac1{\sqrt2}\phi^I(\nabla_{+\dot a}\bar\psi^{\dot a})_I
 +g\bar\phi_J(t_A)^J{}_I\phi^I\lambda_+{}^A\\
 &-\tfrac i{\sqrt2}\bar F_I\psi_+{}^I
 -\tfrac i{\sqrt2}\psi_+{}^I\partial_IW
 \Big]^\sharp ,\\
T_t X&=e^{t\{-,\Psi_{\rm tw}^\sharp\}_d}X
 =X\left(\varphi,\varphi^\ddagger_{\rm new}
       +t\,\frac{\delta_l\Psi_{\rm tw}^\sharp}{\delta\varphi}\right).
\end{aligned}
$$

Here $\partial_I W=\partial W/\partial\phi^I$. The right and left derivatives obey $\delta X=\delta\varphi^\Lambda\,\delta_l X/\delta\varphi^\Lambda=(\delta_r X/\delta\varphi^\Lambda)\delta\varphi^\Lambda$. Graded symmetry of the Hessian gives $\{T_t\varphi^\ddagger_\Lambda,T_t\varphi^\ddagger_\Sigma\}_d=0$. The mixed bracket is unchanged and the triangular Jacobian has Berezinian one.

The unshifted action is affine in antifields. The BRST variation of $\Psi_{\rm tw}$ vanishes by gauge invariance. For the vector part, $Q_-\lambda_+=-D+i f_{+-}$, $Q_-\lambda_-=i f_{--}$, $Q_- V_{+\dot a}=-2\bar\lambda_{\dot a}$ and $Q_-V_{-\dot a}=0$. Thus

$$
\begin{aligned}
Q_-f_{++}&=-2\nabla_{+\dot a}\bar\lambda^{\dot a},&
Q_-(D+i f_{+-})&=-2i\nabla_{-\dot a}\bar\lambda^{\dot a},\\
Q_-\left[\tfrac i2 f_{++}{}^A\lambda_{-A}
-\tfrac12(D^A+i f_{+-}{}^A)\lambda_{+A}\right]
&=\tfrac12 D^AD_A-\tfrac12(f_{++}{}^Af_{--A}-f_{+-}{}^Af_{+-A})\\
&\quad-i(\nabla_{+\dot a}\bar\lambda^{\dot a})^A\lambda_{-A}
 +i(\nabla_{-\dot a}\bar\lambda^{\dot a})^A\lambda_{+A}.
\end{aligned}
$$

Integrating the last line by parts cancels the gaugino kinetic term. With $\varepsilon^{0123}=1$ the remaining curvature density is

$$
\frac14 f_{\mu\nu}{}^A f^{\mu\nu}_A
-\frac12(f_{++}{}^Af_{--A}-f_{+-}{}^Af_{+-A})
=-\frac18\varepsilon^{\mu\nu\rho\sigma} f_{\mu\nu}{}^A f_{\rho\sigma A}.
$$

For matter use $\partial^I\bar W=\partial\bar W/\partial\bar\phi_I$. In the next identities equality of densities is modulo barred total derivatives. Paper III gives

$$
\begin{aligned}
Q_-\left[-\tfrac1{\sqrt2}\phi^I(\nabla_{+\dot a}\bar\psi^{\dot a})_I\right]
&=i\psi_-{}^I(\nabla_{+\dot a}\bar\psi^{\dot a})_I
 -(\nabla_\mu\bar\phi)_I(\nabla^\mu\phi)^I\\
&\quad-ig f_{+-}{}^A\bar\phi_J(t_A)^J{}_I\phi^I
 +i\sqrt2 g\,\bar\psi_{\dot aJ}(t_A)^J{}_I\bar\lambda^{\dot aA}\phi^I,\\
Q_-\left[g\bar\phi_J(t_A)^J{}_I\phi^I\lambda_+{}^A\right]
&=g\bar\phi_J(t_A)^J{}_I
 \left[i\sqrt2\,\lambda_+{}^A\psi_-{}^I
 +\phi^I(-D^A+i f_{+-}{}^A)\right],\\
Q_-\left[-\tfrac i{\sqrt2}\bar F_I\psi_+{}^I\right]
&=\bar F_IF^I+i(\nabla_{-\dot a}\bar\psi^{\dot a})_I\psi_+{}^I
 -i\sqrt2 g\bar\phi_J(t_A)^J{}_I\lambda_-{}^A\psi_+{}^I,\\
Q_-\left[-\tfrac i{\sqrt2}\psi_+{}^I\partial_I W\right]
&=F^I\partial_I W+\psi_+{}^I\psi_-{}^J\partial_I\partial_J W .
\end{aligned}
$$

In the first line the symmetric part of $(\sigma^\mu)_{+\dot a}\varepsilon^{\dot a\dot b}(\sigma^\nu)_{-\dot b}$ is $-\delta^{\mu\nu}$. Its contraction with $f_{\mu\nu}/2$ is $f_{+-}$. The dual commutator is $[\nabla_\mu,\nabla_\nu]\bar\phi=ig f_{\mu\nu}{}^A\bar\phi t_A$.

Consequently, with $S_{\rm phys}$ the antifield-independent physical action and $\mathcal L_{\bar W}=-\bar F_I\partial^I\bar W+\tfrac12\bar\psi_{\dot a I}\bar\psi^{\dot a}{}_J\partial^I\partial^J\bar W$,

$$
\begin{aligned}
T_t S_0'={}&(1-t)S_{\rm phys}^\sharp
 +t\int d^dx\left[\mathcal L_{\bar W}
 -\tfrac18\varepsilon^{\mu\nu\rho\sigma}f_{\mu\nu}{}^A f_{\rho\sigma A}\right]^\sharp\\
 &+\int d^dx\,[(s_0\varphi^\Lambda)\varphi^\ddagger_{\Lambda,\rm new}]^\sharp
 +\mathcal E+t\{\mathcal E,\Psi_{\rm tw}^\sharp\}_d .
\end{aligned}
$$

The Pontryagin integral is retained here. In the rest of the calculation take the perturbative sector with compact support in the barred directions, where its integral vanishes slice by slice. The last two terms are evaluated below.

## 4. The complete local remainder

For a projected field $X$, Paper I's lift defect is $\mathfrak E_\sharp(X)=\{S_0',X^\sharp\}_d-(s_0X)^\sharp$. The only nonzero field defects among the physical components are

$$
\begin{aligned}
\mathfrak E_\sharp(D^A)
&=\bar\xi\gamma_5\hat\gamma^m(\hat\nabla_m\lambda)^A
=-u^{\mathsf T}\hat C\Gamma^m(\hat\nabla_m\lambda_-)^A,\\
\mathfrak E_\sharp(\bar F_I)
&=-\sqrt2\,\delta_{IJ}\bar\xi P_L\hat\gamma^m\hat\partial_m\Psi^J .
\end{aligned}
$$

Indeed $u^{\mathsf T}\hat C\Gamma^m u=u^{\mathsf T}\hat C\Gamma^{[m}\Gamma^{n]}u=0$ by antisymmetry. This removes the mixed and hat curvatures from the **projected** gaugino variation. The hat derivative of $\Psi$ in $Q_-\bar F$ is ordinary, as in I, `s09:eq:var`. The kinetic term uses $\hat\nabla_m\Psi=\hat\partial_m\Psi-ig V_m{}^A\mathcal T_A\Psi$ with $\mathcal T_A=t_AP_L-\delta t_A^{\mathsf T}\delta P_R$, $P_R=1-P_L$.

In spinor slots a restriction to $u^\perp$ below means substitution of the full column minus $\chi^\sharp\otimes u$ and of the full antifield minus $\chi^{\ddagger\sharp}\otimes(\hat C u)$. Keep the constant ghost $\xi$ fixed. For instance, for a barred kinetic matrix or vertex $M$ acting trivially on the hat space,

$$
\bar\chi M\eta-\overline{\chi^\sharp}M\eta^\sharp
=\overline{(\chi-\chi^\sharp\otimes u)}\,M\,(\eta-\eta^\sharp\otimes u).
$$

The antifield-independent part of $\mathcal E$ is the following integral. The last line uses [the density of I](../papers/I_dr_axiomatic/sections/s09_general.tex) including both Yukawa terms and both superpotentials. The instruction $(\lambda,\Psi)=0$ acts on that line alone.

$$
\begin{aligned}
\mathcal E\big|_{\varphi^\ddagger=0}
=\int d^dx\Big[&
 \tfrac12 F_{\mu m}{}^A F^{\mu m}_A+\tfrac14 F_{mn}{}^A F^{mn}_A
 +(\hat\nabla_m\bar\phi)_I(\hat\nabla^m\phi)^I\\
&+\tfrac12\bar\lambda_A\hat\gamma^m(\hat\nabla_m\lambda)^A
 -\tfrac12\delta_{IJ}\bar\Psi^I\hat\gamma^m(\hat\nabla_m\Psi)^J\\
&+\left.\tfrac12\bar\lambda_A\bar\gamma^\mu(\nabla_\mu\lambda)^A\right|_{u^\perp}\\
&+\left.\left(\mathcal L_d-\mathcal L_d\big|_{(\lambda,\Psi)=0}\right)
  \right|_{\hat\partial=V_m=0,\ u^\perp}\Big].
\end{aligned}
$$

In particular the hat gauge coupling here is $ig(\delta t_A-t_A^{\mathsf T}\delta)_{IJ}\bar\Psi^I\hat\gamma^m V_m{}^A\Psi^J/4$. Setting it to zero would change the continuation.

For gauge ghost $\mathfrak c$ the BRST variations are $s_{\rm BRST}V_M=-\nabla_M\mathfrak c$, $s_{\rm BRST}\mathfrak c^A=gC^A{}_{BC}\mathfrak c^B\mathfrak c^C/2$. With $\mathcal A=(\alpha,\hat\alpha)$ a full spinor slot, the remaining terms, **including the entire shift**, are

$$
\begin{aligned}
T_t\mathcal E-\mathcal E|_{\varphi^\ddagger=0}
=\int d^dx\,\Big[&
 \big(-(\hat\nabla_m\mathfrak c)^A-i\bar\xi\hat\gamma_m\lambda^A\big)V^{m\ddagger}{}_A\\
&+\left.\Big(gC^A{}_{BC}\mathfrak c^B\lambda^C
 -2S^{\mu m}\xi F_{\mu m}{}^A-S^{mn}\xi F_{mn}{}^A\Big)_{\mathcal A}
 \lambda^{\ddagger\mathcal A}{}_A\right|_{u^\perp}\\
&+\left.\Big(-ig\mathfrak c^A\mathcal T_A\Psi
 \Big)^I_{\mathcal A}\Psi^{\ddagger\mathcal A}{}_I\right|_{u^\perp}\\
&+\left.\sqrt2\,\delta^{IJ}(\hat\gamma^mP_L\xi)_{\mathcal A}
 (\hat\nabla_m\bar\phi)_J\Psi^{\ddagger\mathcal A}{}_I\right|_{u^\perp}\\
&+\mathfrak E_\sharp(D^A)
 \left(D^\ddagger_{A,\rm new}-\tfrac t2\kappa_{AB}\lambda_+{}^{B\sharp}\right)\\
&+\mathfrak E_\sharp(\bar F_I)
 \left(\bar F^{\ddagger I}_{\rm new}-\tfrac{it}{\sqrt2}\psi_+{}^{I\sharp}\right)\Big].
\end{aligned}
$$

In particular, directly differentiating the shift gives

$$
\frac{d}{dt}T_t\mathcal E=\mathfrak E_\sharp(\Psi_{\rm tw})
=-\int d^dx\left[
 \tfrac12\mathfrak E_\sharp(D^A)\kappa_{AB}\lambda_+{}^{B\sharp}
 +\tfrac i{\sqrt2}\mathfrak E_\sharp(\bar F_I)\psi_+{}^{I\sharp}
 \right].
$$

## 5. The triangular field change and its cotangent lift

Set $t=1$. The symbol $u$ in a pair $(u,v)$ is the first field of that pair, distinct from the fixed hat spinor. The primed coordinates in [III](../papers/III_twist_axiomatic/sections/s04_twistmap.tex) mean

$$
\begin{aligned}
\bar\lambda'_{\dot a}{}^A&=\bar\lambda_{\dot a}{}^A+\tfrac12(\nabla_{+\dot a}\mathfrak c)^A,&
s_0 V_{+\dot a}{}^A&=-2\bar\lambda'_{\dot a}{}^A,\\
D'^A&=D^A-gC^A{}_{BC}\mathfrak c^B\lambda_+{}^C-i f_{+-}{}^A,&
s_0\lambda_+{}^A&=-D'^A,\\
\psi'_-{}^I&=\psi_-{}^I+\tfrac g{\sqrt2}\mathfrak c^A(t_A)^I{}_J\phi^J,&
s_0\phi^I&=-i\sqrt2\psi'_-{}^I,\\
F'^I&=F^I-\tfrac g{\sqrt2}\mathfrak c^A(t_A)^I{}_J\psi_+{}^J,&
s_0\psi_+{}^I&=i\sqrt2 F'^I .
\end{aligned}
$$

The nonminimal pair obeys $s_0\mathfrak c'_A=B'_A$. All substitutions above act on the projected slots. The full $u^\perp$ coordinates and $V_m$ stay fixed. To verify the second arrows, $Q_- f_{+-}=-\nabla_{-\dot a}\bar\lambda^{\dot a}$ gives $Q_-^2\lambda_+=0$, while

$$
Q_-^2\bar F_I=-2(\nabla_{-\dot a}\nabla_-{}^{\dot a}\bar\phi)_I
+2ig f_{--}{}^A\bar\phi_J(t_A)^J{}_I=0.
$$

For the auxiliary $D$, $Q_-$ annihilates $\nabla_{-\dot a}\bar\lambda^{\dot a}$. The remaining squares vanish since $Q_-$ annihilates $V_-,\bar\lambda,\psi_-,F,\bar\phi$. Gauge covariance gives $s_0^2=0$ on fields, hence $s_0v=0$ for each displayed pair. The antichiral interaction is invariant by integration by parts, symmetry of its Hessian and $\bar\phi_J(t_A)^J{}_I\partial^I\bar W=0$.

For the full change use the odd Hamiltonian $\Psi$ (without a matter index)

$$
\begin{aligned}
\Psi=\int d^dx\,\Big[&
 \tfrac12(\nabla_{+\dot a}\mathfrak c)^A\bar\lambda^{\ddagger\dot a}{}_A
 -\big(gC^A{}_{BC}\mathfrak c^B\lambda_+{}^C+i f_{+-}{}^A\big)D^\ddagger_A\\
 &+\tfrac g{\sqrt2}\mathfrak c^A(t_A)^I{}_J
  \left(\phi^J\psi^{\ddagger-}{}_I-\psi_+{}^J F^\ddagger_I\right)\Big]^\sharp .
\end{aligned}
$$

Each coefficient is independent of the four partner fields. The Hamiltonian flow on coordinates therefore stops after its first derivative. For an old coordinate expressed in the new ones, at parameter $\tau\in[0,1]$,

$$
\begin{aligned}
e^{\tau\{-,\Psi\}_d}\varphi^\Lambda
 &=\varphi^\Lambda-\tau\frac{\delta_l\Psi}{\delta\varphi^\ddagger_\Lambda},&
e^{\tau\{-,\Psi\}_d}\varphi^\ddagger_\Lambda
 &=\varphi^\ddagger_\Lambda+\tau\frac{\delta_l\Psi}{\delta\varphi^\Lambda},\\
\int d^dx\,\delta\varphi^\Lambda_{\rm old}\varphi^\ddagger_{\Lambda,\rm old}
 &=\int d^dx\,\delta\varphi^\Lambda_{\rm new}\varphi^\ddagger_{\Lambda,\rm new}.
\end{aligned}
$$

For instance the $F'$ term adds $+(g/\sqrt2)\mathfrak c^A(t_A)^I{}_J F^\ddagger_I$ to the old $\psi^{\ddagger+}{}_J$ at $\tau=1$. The $\mathfrak c$ derivative of the same term gives $-(g/\sqrt2)(t_A)^I{}_J\psi_+{}^J F^\ddagger_I$. Functional derivatives include integration by parts on $\partial\mathfrak c$ and $f_{+-}$. The field Jacobian is triangular with unit diagonal. Both Hamiltonians have zero BV Laplacian. For $T=e^{\{-,\Psi\}_d}T_1$,

$$
\begin{aligned}
T S_0'&=S_{\rm tw,red}^\sharp+S_{\mathcal T}^\sharp+T\mathcal E,\\
T S_0&=S_{\rm tw,red}^\sharp+S_{\mathcal T}^\sharp+T\mathcal E+T(S_0-S_0'),\\
S_{\mathcal T}^\sharp&=\int d^dx\!
\sum_{\substack{(u,v)\in\mathcal T\\\mathrm{contractible\ pairs\ of}\ s_0}}
 [a_{uv}v\,u^\ddagger_{\rm new}]^\sharp,\qquad s_0u=a_{uv}v .
\end{aligned}
$$

To obtain $T\mathcal E$ in §4, set $t=1$, replace the four old partners by the inverse substitutions above and $D^\ddagger_{\rm new}$ by $D'^\ddagger$. No other momentum in §4 changes. In particular $V_m^\ddagger$ stays fixed because the generator uses barred derivatives.

The retained action $S_{\rm tw,red}$ is obtained directly from the remaining six variations. Here all antifields are final coordinates. In the first line $\nabla_{-\dot a}$ uses $V_{-\dot a}$ alone.

$$
\begin{aligned}
S_{\rm tw,red}=\int d^4x\,\Big[&
 \tfrac g2 C^A{}_{BC}\mathfrak c^B\mathfrak c^C\mathfrak c^\ddagger_A
 -(\nabla_{-\dot a}\mathfrak c)^A V^{\ddagger-\dot a}{}_A\\
 &+\left(i f_{--}{}^A+g C^A{}_{BC}\mathfrak c^B\lambda_-{}^C\right)
 \lambda^{\ddagger-}{}_A\\
 &+ig\mathfrak c^A\bar\phi_J(t_A)^J{}_I\bar\phi^{\ddagger I}\\
 &+\left(\sqrt2(\nabla_{-\dot a}\bar\phi)_I+
 ig\mathfrak c^A\bar\psi_{\dot aJ}(t_A)^J{}_I\right)\bar\psi^{\ddagger\dot a I}\\
 &+\left(-\sqrt2(\nabla_{-\dot a}\bar\psi^{\dot a})_I+
 2g\lambda_-{}^A\bar\phi_J(t_A)^J{}_I
 +ig\mathfrak c^A\bar F_J(t_A)^J{}_I\right)\bar F^{\ddagger I}
 +\mathcal L_{\bar W}\Big].
\end{aligned}
$$

Neither this action nor $S_{\mathcal T}$ contains a variable conjugate to one in the other action. Consequently $\{S_{\rm tw,red},S_{\mathcal T}\}=0$. The $\sharp$ on an integrated four-dimensional action means the lifted density with measure $d^dx$.

## 6. Test the Dolbeault assembly before identifying the actions

For the completed letters $\tilde f_{++A}=\kappa_{AB}f_{++}{}^B+2i\lambda^{\ddagger-}{}_A$ and $\tilde\psi_+{}^I=\psi_+{}^I-i\sqrt2\bar F^{\ddagger I}$, the two bottom components follow from the original antifields since the triangular generator contains neither $\lambda_-$ nor $\bar F$:

$$
\begin{aligned}
\mathfrak b^{(0)}_A
&=-\tfrac i2\lambda^{\ddagger-}_{A,\rm new}
 =-\tfrac i2\lambda^{\ddagger-}_A-\tfrac14\kappa_{AB} f_{++}{}^B
 =-\tfrac14\tilde f_{++A},\\
\beta^{(0)I}
&=-\bar F^{\ddagger I}_{\rm new}
 =-\bar F^{\ddagger I}-\tfrac i{\sqrt2}\psi_+{}^I
 =\frac{\tilde\psi_+{}^I}{i\sqrt2}.
\end{aligned}
$$

Use III's $dx^-_{\dot a}=\varepsilon_{\dot a\dot b}dx^{-\dot b}$, $d^2x^-=dx^{-\dot+}\wedge dx^{-\dot-}$ and $\bar\partial=-\tfrac12dx^{-\dot a}\partial_{-\dot a}$. The holomorphic volume form is $\Omega=2dx^{+\dot+}\wedge dx^{+\dot-}$, oriented so $\int\Omega\wedge d^2x^-\,X=-8\int d^4x\,X$. Put forms on the left. An odd coefficient anticommutes with each one-form. With the printed assembly `s04:eq:assembly` and action `eq:Shol`, two comparisons are necessary:

$$
\begin{aligned}
-8\left[\tfrac14 dx^-_{\dot a}V^{\ddagger-\dot a}{}_A
 \left(-\tfrac12 dx^{-\dot b}(\nabla_{-\dot b}\mathfrak c)^A\right)\right]_{d^2x^-}
 &=+(\nabla_{-\dot a}\mathfrak c)^A V^{\ddagger-\dot a}{}_A,\\
\gamma_I&=\bar\phi_I-\tfrac1{2\sqrt2}dx^-_{\dot a}\bar\psi^{\dot a}{}_I
 +\tfrac18d^2x^-\,\bar F_I,\\
8[\bar W(\gamma)]_{d^2x^-}
 &=\bar F_I\partial^I\bar W
 -\tfrac12\partial^I\partial^J\bar W\,\bar\psi_{\dot a I}\bar\psi^{\dot a}{}_J
 =-\mathcal L_{\bar W}.
\end{aligned}
$$

Brackets with subscript $d^2x^-$ extract that coefficient. In particular the $\bar F$ sign follows even with all odd matter fields set to zero. Expanding the other components gives

$$
S_{\rm hol}\big|_{\mathrm{printed\ assembly}}-S_{\rm tw,red}
=2\int d^4x\,\left[(\nabla_{-\dot a}\mathfrak c)^A V^{\ddagger-\dot a}{}_A-\mathcal L_{\bar W}\right].
$$

With the specified multiplication, the component action of §5 has the following Dolbeault expression. The one-form coefficient of $\mathfrak b$ and the sign of $\bar W$ are displayed explicitly:

$$
\begin{aligned}
\mathfrak c^A
 &=\mathfrak c^{(0)A}+\tfrac12 dx^-_{\dot a}V_-{}^{\dot a A}
 -\tfrac i4 d^2x^-\,\lambda_-{}^A,\\
\mathfrak b_A
 &=\mathfrak b^{(0)}_A-\tfrac14 dx^-_{\dot a}V^{\ddagger-\dot a}{}_A
 -\tfrac18 d^2x^-\,\mathfrak c^\ddagger_A,\\
\beta^I
 &=\beta^{(0)I}-\tfrac1{2\sqrt2}dx^-_{\dot a}\bar\psi^{\ddagger\dot a I}
 -\tfrac18 d^2x^-\,\bar\phi^{\ddagger I},\\
S_{\rm tw,red}
 &=\int_{\mathbb C^2}\Omega\wedge\Big[
 \mathfrak b_A\bar\partial\mathfrak c^A+(\bar\partial\gamma_I)\beta^I
 +\tfrac g2 C^A{}_{BC}\mathfrak b_A\mathfrak c^B\mathfrak c^C\\
 &\hspace{38mm}+ig\mathfrak c^A(t_A)^J{}_I\gamma_J\beta^I
 +\bar W(\gamma)\Big]_{(0,2)}.
\end{aligned}
$$

Here $\mathfrak c^{(0)}$ is the ghost and $(0,2)$ selects antiholomorphic form degree two. The bracket is the one induced by the six component pairs of §5.

## 7. The master defect and the operator defect at each step

Write $\Delta_0=\tfrac12\{S_0',S_0'\}_d$ for the master defect of the matched continuation. At the unshifted point,

$$
\Delta_0=\{S_{\rm cl}^\sharp,\mathcal E\}_d+\tfrac12\{\mathcal E,\mathcal E\}_d,
\qquad
\mathfrak E_\sharp(X)=\{\mathcal E,X^\sharp\}_d .
$$

After undoing the initial gauge shift, let $T_t$ denote any partial composition of the canonical transformations in §§3 and 5. Each preserves the bracket. The exact equations after any such step are

$$
\begin{aligned}
\tfrac12\{T_t S_0',T_t S_0'\}_d
 &=T_t\Delta_0
 =\{T_t S_{\rm cl}^\sharp,T_t\mathcal E\}_d
 +\tfrac12\{T_t\mathcal E,T_t\mathcal E\}_d,\\
\{T_t S_0',T_t X^\sharp\}_d-T_t(s_0X)^\sharp
 &=T_t\mathfrak E_\sharp(X),\\
\{T_t S_0',T_t\mathfrak E_\sharp(X)\}_d
 +T_t\mathfrak E_\sharp(s_0 X)
 &=\{T_t\Delta_0,T_t X^\sharp\}_d .
\end{aligned}
$$

The last line follows by expanding twice and using the graded Jacobi identity. Thus the error of a second variation includes the action of the first variation on the first error.

**A failed doublet.** In the old coordinates at the matched action, with the lift implicit on the left,

$$
\begin{aligned}
\{S_0',\lambda_+{}^{A\sharp}\}_d&=-D'^{A\sharp},\\
\{S_0',D'^{A\sharp}\}_d
 &=\mathfrak E_\sharp(D^A)=-u^{\mathsf T}\hat C\Gamma^m(\hat\nabla_m\lambda_-)^A,\\
\{\Delta_0,\lambda_+{}^{A\sharp}\}_d
 &=u^{\mathsf T}\hat C\Gamma^m(\hat\nabla_m\lambda_-)^A .
\end{aligned}
$$

The other four primed partners, counting $B'$, have zero variation. For instance $\bar\lambda'$ depends on the projected $\bar\lambda$, $V_+$ and $\mathfrak c$, all with zero lift defect. This distinguishes the acyclic summand of the reference action from its coupling to the regulator in §4.

**The completed curvature.** Varying $\lambda_-{}^\sharp$ gives $C^{-\beta}(\gamma_5)_\beta{}^\delta=-\delta_+{}^\delta$. Varying $\bar F$ gives $F^I+\partial^I\bar W$ in $\{S_0',\bar F^{\ddagger I}\}_d$ in addition to its gauge rotation. Thus in §6's original variables,

$$
\begin{aligned}
\mathfrak E_\sharp(\mathfrak c)
 &=\mathfrak E_\sharp(\bar\phi)=\mathfrak E_\sharp(\tilde\psi_+)=0,\\
\{S_0',\tilde\psi_+{}^{I\sharp}\}_d
 &=-ig\mathfrak c^A(t_A)^I{}_J\tilde\psi_+{}^{J\sharp}
 -i\sqrt2\,\partial^I\bar W,\\
\{S_0',\tilde f_{++A}^\sharp\}_d
 &=gC^C{}_{AB}\mathfrak c^B\tilde f_{++C}^\sharp
 -2\sqrt2g\bar\phi_J(t_A)^J{}_I\tilde\psi_+{}^{I\sharp}\\
 &\quad-2i\,u^{\mathsf T}\hat C\Gamma^m(\hat\nabla_m\lambda_+)_A,\\
\mathfrak E_\sharp(\mathfrak b^{(0)}_A)
 &=\tfrac i2\,u^{\mathsf T}\hat C\Gamma^m(\hat\nabla_m\lambda_+)_A .
\end{aligned}
$$

For the literal matter action of I, the $\lambda_-$ derivative of §2 restores a further term before restriction to the gauge graph:

$$
\{S_0-S_0',\tilde f_{++A}^\sharp\}_d
=4(1-i)g\,\bar\phi_J(t_A)^J{}_I\bar F^{\ddagger I}.
$$

The next variation for $S_0'$ is calculable without setting the hat derivatives to zero. Antisymmetrization of two gamma matrices includes $1/2$. With $C_{ABC}=\kappa_{AE}C^E{}_{BC}$, the terms in the rigid variation are

$$
\begin{aligned}
Q_\xi V_m{}^A&=i\,u^{\mathsf T}\hat C\Gamma_m\lambda_-{}^A,\\
Q_\xi\lambda_+{}^A
 &=(-D^A+i f_{+-}{}^A)u
 -\tfrac i2\Gamma^{[m}\Gamma^{n]}u F_{mn}{}^A,\\
u^{\mathsf T}\hat C\Gamma^r\Gamma^{[m}\Gamma^{n]}u\,(\hat\nabla_r F_{mn})^A
 &=u^{\mathsf T}\hat C\Gamma^{[r}\Gamma^m\Gamma^{n]}u\,
   (\hat\nabla_{[r}F_{mn]})^A=0 .
\end{aligned}
$$

The single-gamma contractions vanish and the last equality is the Bianchi identity. The derivative of the gauge rotation cancels the gauge rotation of the error. The matter contribution vanishes by $\bar\phi_J(t_A)^J{}_I\partial^I\bar W=0$. The connection variation gives

$$
\boxed{\displaystyle
\{\Delta_0,\tilde f_{++A}^\sharp\}_d
=2gC_{ABC}
 \big(u^{\mathsf T}\hat C\Gamma_m\lambda_-{}^B\big)
 \big(u^{\mathsf T}\hat C\Gamma^m\lambda_+{}^C\big) .}
$$

This term would be lost by replacing $\hat\nabla_m$ by $\hat\partial_m$ in the curvature error. The two odd factors are in the displayed order.

## 8. The dimensionally regularized insertion

Include both pole and finite counterterms of [I](../papers/I_dr_axiomatic/sections/s03_definitions.tex). With $\hbar$ counting loops, $\Delta_d$ the BV Laplacian and $[\mathcal O]$ the renormalized insertion,

$$
\begin{aligned}
S_{\rm tot}&=S_0'+
\sum_{\substack{n\ge1\\\mathrm{loop\ orders}}}
 \hbar^n(S^{\rm CT}_{n,\rm sing}+S_n),\\
[\mathcal O]&=\mathcal O^\sharp+
\sum_{\substack{n\ge1\\\mathrm{loop\ orders}}}
 \hbar^n(\mathcal O^{\rm CT}_{n,\rm sing}+(\delta_n\mathcal O)^\sharp),\\
\sigma_\epsilon X&=\{S_{\rm tot},X\}_d-\hbar\Delta_d X,&
D_\epsilon&=\tfrac12\{S_{\rm tot},S_{\rm tot}\}_d-\hbar\Delta_d S_{\rm tot}.
\end{aligned}
$$

The counterterms for the matched matter continuation must be evaluated with its own vertices. Pole terms in the action and insertion carry the superscript $\mathrm{CT}$ and subscript $\mathrm{sing}$. The other terms at each loop order are the finite choices. For an odd generator $\Psi$ the BV product rule gives $\partial_t S_t=\{S_t,\Psi\}_d-\hbar\Delta_d\Psi$ and $\partial_t D_\epsilon(t)=\{D_\epsilon(t),\Psi\}_d$. The three changes above have $\Delta_d\Psi=0$. Consequently

$$
\begin{aligned}
D_\epsilon(T S_{\rm tot})&=T D_\epsilon,&
\sigma_\epsilon^2 X&=\{D_\epsilon,X\}_d,& \sigma_\epsilon D_\epsilon&=0,\\
-\hbar\Delta_d(e^{-S_{\rm tot}/\hbar} X)
 &=e^{-S_{\rm tot}/\hbar}
 \left(\sigma_\epsilon X-\hbar^{-1}D_\epsilon X\right).
\end{aligned}
$$

The regulated Ward insertion, with $\Delta_0$ as in §7, is exactly

$$
\begin{aligned}
&(\sigma_\epsilon-\hbar^{-1}D_\epsilon)[\mathcal O]-[s_0\mathcal O]\\
&=\mathfrak E_\sharp(\mathcal O)-\hbar^{-1}\Delta_0\mathcal O^\sharp\\
&\quad+\{S_{\rm tot}-S_0',[\mathcal O]\}_d
 +\{S_0',[\mathcal O]-\mathcal O^\sharp\}_d
 -\big([s_0\mathcal O]-(s_0\mathcal O)^\sharp\big)-\hbar\Delta_d[\mathcal O]\\
&\quad-\hbar^{-1}\big[(D_\epsilon-\Delta_0)[\mathcal O]
          +\Delta_0([\mathcal O]-\mathcal O^\sharp)\big].
\end{aligned}
$$

The second line gives the operator and defect cuts. The other lines retain the action and operator counterterms and their products with the defect. Apply $T$ to the entire equality. At fixed $d$, the product rule also gives, for homogeneous parity $|X|$,

$$
\mathfrak E_\sharp(XY)
=\mathfrak E_\sharp(X)Y^\sharp+(-1)^{|X|}X^\sharp\mathfrak E_\sharp(Y)
$$

at tree level. In a product the bulk insertion $-\hbar^{-1}D_\epsilon$ occurs once.

## 9. Transport the original Lorenz–Feynman gauge

Write $\varphi_{\rm old}$ in terms of $\varphi_{\rm new}$ by the inverse substitutions of §5. The original gauge is the graph of $\delta_l\Psi_{\rm LF}$. The shift subtracts $\delta_l\Psi_{\rm tw}^\sharp$ from the old momentum. Pulling the resulting one-form through the field substitution gives the exact graph

$$
\boxed{\displaystyle
\varphi^\ddagger_{\Lambda,\rm new}
 =\frac{\delta_l}{\delta\varphi^\Lambda_{\rm new}}
 \Big[(\Psi_{\rm LF}-\Psi_{\rm tw}^\sharp)
       (\varphi_{\rm old}(\varphi_{\rm new}))\Big].}
$$

At partial parameter $t$ use $t\Psi_{\rm tw}^\sharp$, and for a partial triangular substitution use its inverse at $\tau$. Inserting the graph gives, for every $X$,

$$
(TX)\big|_{\rm transported\ graph}
 =\left(X\big|_{\varphi^\ddagger=\delta_l\Psi_{\rm LF}/\delta\varphi}\right)
       (\varphi_{\rm old}(\varphi_{\rm new})).
$$

This is an identity of local functionals before Wick contraction. In particular it applies to $S_{\rm tot}$, $D_\epsilon$, $[\mathcal O]$ and their products. The unit field Jacobian gives equality of the dimensionally regularized integrals by change of variables. No gauge independence at finite $\epsilon$ was used. The graph has no $\lambda_-$ or $\bar F$ derivative from $\Psi_{\rm LF}$. Thus at zero external antifields, to every order in $g$ in the bare coordinate map,

$$
\begin{aligned}
\mathfrak b^{(0)}_A&=-\tfrac14\kappa_{AB} f_{++}{}^B,&
\beta^{(0)I}&=-\tfrac i{\sqrt2}\psi_+{}^{I\sharp},\\
\bar\psi^{\ddagger\dot a I}_{\rm new}
 &=\tfrac1{\sqrt2}(\nabla_+{}^{\dot a}\phi)^I,&
\beta^{(1)\dot a I}&=-\tfrac14(\nabla_+{}^{\dot a}\phi)^I .
\end{aligned}
$$

The order of operations matters. Evaluate the antibracket **before** this restriction. For example the variation of $\mathfrak b^{(0)}$ contains the $\lambda^{\ddagger-}$ contribution even though the old $\lambda^{\ddagger-}$ vanishes on the graph.

For the vector one-form use $D^A=D'^A+gC^A{}_{BC}\mathfrak c^B\lambda_+{}^C+i f_{+-}{}^A$ in the projected fields. In the gauge generator the terms involving $D$ become

$$
\tfrac12\kappa_{AB}\left(D'^A+gC^A{}_{CE}\mathfrak c^C\lambda_+{}^E
 +2i f_{+-}{}^A\right)\lambda_+{}^B .
$$

Under variation of $V_-$ alone, $\delta f_{+-}{}^A=\tfrac12(\nabla_{+\dot a}\delta V_-{}^{\dot a})^A$. Integrating by parts and varying the gauge generator therefore gives

$$
\begin{aligned}
-\tfrac12(\bar\sigma_\mu)^{\dot a-}\partial^\mu\mathfrak c'_A
 &=\tfrac12\partial_+{}^{\dot a}\mathfrak c'_A,\\
\frac{\delta_l}{\delta V_{-\dot a}{}^A}
  \int d^dx\,i f_{+-}{}^B\kappa_{BC}\lambda_+{}^{C\sharp}
 &=\tfrac i2(\nabla_+{}^{\dot a}\lambda_+^\sharp)_A,\\
V^{\ddagger-\dot a}_{A,\rm new}
 &=\tfrac12\partial_+{}^{\dot a}\mathfrak c'_A
 +\tfrac i2(\nabla_+{}^{\dot a}\lambda_+^\sharp)_A,\\
\mathfrak b_A^{(1)\dot a}
 &=-\tfrac18\left[\partial_+{}^{\dot a}\mathfrak c'_A
    +i(\nabla_+{}^{\dot a}\lambda_+^\sharp)_A\right].
\end{aligned}
$$

The $\mathfrak c$ and $\bar\phi$ derivatives give the two degree-two components. Both start at order $g$:

$$
\begin{aligned}
\mathfrak c^\ddagger_{A,\rm new}
 &=\tfrac g2 C_{BAC}\lambda_+{}^{C\sharp}\lambda_+{}^{B\sharp},&
\mathfrak b_A^{(2)}
 &=-\tfrac g{16} C_{ABC}\lambda_+{}^{B\sharp}\lambda_+{}^{C\sharp},\\
\bar\phi^{\ddagger I}_{\rm new}
 &=-g(t_A)^I{}_J\phi^J\lambda_+{}^{A\sharp},&
\beta^{(2)I}
 &=\tfrac g8(t_A)^I{}_J\phi^J\lambda_+{}^{A\sharp}.
\end{aligned}
$$

## 10. Invert the BMHV quadratic form

Use $e^{iq\cdot x}$, $q^2=\bar q^2+\hat q^2$, $k_{a\dot a}=i(\sigma^\mu)_{a\dot a}\bar q_\mu$. Clifford multiplication is $\not q=\gamma^M q_M$ and $C_d=C\otimes\hat C$. Take the massless free part, treating $W,\bar W$ as vertices. The ordered antighost term is

$$
\begin{aligned}
\int d^dx\,[-\partial_M\mathfrak c^A-i\bar\xi\gamma_M\lambda^A]\partial^M\mathfrak c'_A
 =\int\frac{d^dq}{(2\pi)^d}\,
  \mathfrak c'_A(-q)\,[q^2\mathfrak c^A(q)+\bar\xi\not q\,\lambda^A(q)] .
\end{aligned}
$$

Suppress the invariant color pairing in the following matrix calculation. In the order $(\lambda,\mathfrak c,\mathfrak c')$, the quadratic matrix $K(q)$ has the first field at $-q$ and the second at $q$. The relation $(\bar\xi\not q)^{\mathsf T}=C_d\not q\,\xi$ follows from symmetry of $C_d\gamma^M$. Consequently

$$
\begin{aligned}
K(q)&=\begin{pmatrix}
i C_d\not q&0&(\bar\xi\not q)^{\mathsf T}\\
0&0&-q^2\\
\bar\xi\not q&q^2&0
\end{pmatrix}
=-K(-q)^{\mathsf T},\\
K(q)^{-1}&=\frac1{q^2}\begin{pmatrix}
-i\not q\,C_d^{-1}&-i\xi&0\\
i\xi^{\mathsf T}&0&1\\
0&-1&0
\end{pmatrix},\\
\bar\xi\not q(-i\not q C_d^{-1})+i q^2\xi^{\mathsf T}
 &=0,\qquad \bar\xi\not q\,\xi=0 .
\end{aligned}
$$

The covariance at arguments $(q,-q)$ is $\hbar K(q)^{-1}$. In particular $\langle\mathfrak c^A(q)\lambda_{\mathcal A}{}^B(-q)\rangle_{0,d}=i\hbar\kappa^{AB}\xi_{\mathcal A}/q^2$. The remaining free entries, with the momentum delta function stripped, are

$$
\begin{aligned}
\langle V_M{}^A(q)V_N{}^B(-q)\rangle_{0,d}
 &=\hbar\kappa^{AB}g_{MN}/q^2,&
\langle D^A(q)D^B(-q)\rangle_{0,d}&=-\hbar\kappa^{AB},\\
\langle\phi^I(q)\bar\phi_J(-q)\rangle_{0,d}
 &=\hbar\delta^I{}_J/q^2,&
\langle F^I(q)\bar F_J(-q)\rangle_{0,d}&=-\hbar\delta^I{}_J,\\
\langle\Psi^I(q)\Psi^{J\mathsf T}(-q)\rangle_{0,d}
 &=i\hbar\delta^{IJ}\not q\, C_d^{-1}/q^2 .
\end{aligned}
$$

Here $\langle-\rangle_{0,d}$ denotes a free contraction and $B'$ has been integrated out. The last matrix is the inverse of $-i\delta_{IJ}C_d\not q$ from the kinetic term. The inverse charge form has **lower** indices. This specifies the sign independently of matrix shorthand.

For the four retained lines use §6's order of forms and coefficients. Restoring the color and matter slots gives

$$
\begin{aligned}
\langle V_{-\dot a}{}^A(q)V_+{}^{\dot b B}(-q)\rangle_{0,d}
 &=\tfrac{2\hbar}{q^2}\kappa^{AB}\delta^{\dot b}{}_{\dot a},\\
\langle\mathfrak c^A(q)(\mathfrak c'_B+i\lambda_{+B}^\sharp)(-q)\rangle_{0,d}
 &=\tfrac{\hbar}{q^2}(1-i^2)\delta^A{}_B,\\
\langle\bar\psi^{\dot a\sharp}{}_I(q)\,\psi_+{}^{J\sharp}(-q)\rangle_{0,d}
 &=\tfrac{i\hbar}{q^2}k_+{}^{\dot a}\delta^J{}_I .
\end{aligned}
$$

The derivative on the second endpoint contributes $-k_+{}^{\dot a}$. With both fields on the same transported gauge graph,

$$
\begin{aligned}
\langle\mathfrak c^{(0)A}(q)\mathfrak b^{(1)\dot a}_B(-q)\rangle_{0,d}
 &=\tfrac18(1+1)\,\frac{\hbar k_+{}^{\dot a}}{q^2}\delta^A{}_B,\\
\langle\mathfrak c^{(1)\dot a A}(q)\mathfrak b^{(0)}_B(-q)\rangle_{0,d}
 &=\tfrac12\cdot\tfrac14\cdot2\,\frac{\hbar k_+{}^{\dot a}}{q^2}\delta^A{}_B,\\
\langle\gamma_I^{(0)}(q)\beta^{(1)\dot a J}(-q)\rangle_{0,d}
 &=\tfrac14\,\frac{\hbar k_+{}^{\dot a}}{q^2}\delta^J{}_I,\\
\langle\gamma_I^{(1)\dot a}(q)\beta^{(0)J}(-q)\rangle_{0,d}
 &=\tfrac i4\cdot i\,\frac{\hbar k_+{}^{\dot a}}{q^2}\delta^J{}_I .
\end{aligned}
$$

The pair and complement fields still propagate. For arbitrary new linear coordinates, substitute their linear expressions in §5 and §9 on both ends of these original covariances. Products in the nonlinear substitution are composite insertions. In particular, $k_{+\dot a}k_-{}^{\dot a}=\bar q^2$ gives the exact contraction

$$
\frac{k_{+\dot a}k_-{}^{\dot a}}{q^2}
=1-\frac{\hat q^2}{q^2}.
$$

## 11. Two checks before taking the physical limit

First, in the free theory $D'=D-i f_{+-}^{(1)}$. The sigma matrices give $f_{+-}^{(1)}=-i(f_{03}^{(1)}+f_{12}^{(1)})$ and the mixed $03,12$ covariance is zero. Thus

$$
\begin{aligned}
\langle f_{+-}^{(1)A}(q) f_{+-}^{(1)B}(-q)\rangle_{0,d}
 &=-\hbar\kappa^{AB}\frac{\bar q^2}{q^2},\\
\langle D'^A(q)D'^B(-q)\rangle_{0,d}
 &=-\hbar\kappa^{AB}\left(1-\frac{\bar q^2}{q^2}\right)
 =-\hbar\kappa^{AB}\frac{\hat q^2}{q^2}.
\end{aligned}
$$

Using $\Gamma^m\Gamma^n+\Gamma^n\Gamma^m=2\hat g^{mn}$ and $(\hat C\Gamma^m)^{\mathsf T}=-\hat C\Gamma^m$, the $+,-$ block of the gaugino propagator is $i\hbar\kappa^{AB}\hat q_m\Gamma^m\hat C^{-1}/q^2$. Consequently

$$
\begin{aligned}
\langle\lambda_+{}^{A\sharp}(q)\,\mathfrak E_\sharp(D^B)(-q)\rangle_{0,d}
 &=-\frac{\hbar\kappa^{AB}}{q^2}\hat q_m\hat q_n\,
 u^{\mathsf T}\hat C\Gamma^m\hat C^{-1}(\Gamma^n)^{\mathsf T}\hat C u\\
 &=+\hbar\kappa^{AB}\frac{\hat q^2}{q^2},\\
\big\langle\{S_0',\lambda_+{}^{A\sharp}(q)D'^B(-q)\}_d\big\rangle_{0,d}
 &=-\langle D'^A(q)D'^B(-q)\rangle_{0,d}
   -\langle\lambda_+{}^{A\sharp}(q)\mathfrak E_\sharp(D^B)(-q)\rangle_{0,d}=0 .
\end{aligned}
$$

Second, $f^{(1)}_{++}=k_{+\dot a}V_+{}^{\dot a}$ and $f^{(1)}_{--}=k_{-\dot a}V_-{}^{\dot a}$ in momentum space. Hence

$$
\begin{aligned}
\langle f^{(1)}_{++A}(q) f^{(1)B}_{--}(-q)\rangle_{0,d}
 &=2\hbar\delta_A{}^B\,\bar q^2/q^2,\\
\langle\mathfrak E_\sharp(\tilde f_{++A})(q)\lambda_-{}^{B\sharp}(-q)\rangle_{0,d}
 &=\frac{2i\hbar}{q^2}\delta_A{}^B\,
 \hat q_m\hat q_n u^{\mathsf T}\hat C\Gamma^m\Gamma^n u\\
 &=2i\hbar\delta_A{}^B\,\hat q^2/q^2 .
\end{aligned}
$$

With $\mathfrak b^{(0)}_A=-\tilde f_{++A}^\sharp/4$ in the original coordinates, the variation of the product gives

$$
\begin{aligned}
\left\langle\{S_0',\mathfrak b_A^{(0)}(q)\lambda_-{}^{B\sharp}(-q)\}_d\right\rangle_{0,d}
 &=-\frac{i\hbar}{2}\delta_A{}^B
 \left(\frac{\hat q^2}{q^2}+\frac{\bar q^2}{q^2}\right)\\
 &=-\frac{i\hbar}{2}\delta_A{}^B
 =\hbar\{\mathfrak b_A^{(0)},\lambda_-{}^{B\sharp}\}_d .
\end{aligned}
$$

In the last equality the same momentum delta function is stripped. The term from the lifted operator restores the entire missing part of the canonical contact. In the free massless vector sector the master defect is linear in the original gaugino antifield and vanishes on this graph. These two tests use no cancellation assumption about the interacting master defect.

## 12. Retain the operator error through dimensional integration

The full Clifford contraction on an internal fermion is

$$
\frac{\hat{\not q}\not q}{q^2}
=\frac{\hat q^2}{q^2}1+\frac{\hat{\not q}\bar{\not q}}{q^2},\qquad
\left(\frac{\hat{\not q}\bar{\not q}}{q^2}\right)^2
=-\frac{\hat q^2\bar q^2}{(q^2)^2}1 ,
$$

where $\hat{\not q}=\hat\gamma^m\hat q_m$ and $\bar{\not q}=\bar\gamma^\mu\bar q_\mu$. Even when a single mixed term vanishes after projection, two such factors need not vanish.

For a finite-coefficient test, take three massless denominators with nonexceptional Euclidean momenta $p_1,p_2$ kept $d$-dimensional until the last step. For Feynman parameters $x,y\ge0,\ x+y\le1$, set

$$
\Delta=x p_1^2+y p_2^2-(x p_1+y p_2)^2 .
$$

Translate $\ell$ by $x p_1+y p_2$. The odd numerator integrates to zero. For the remaining radial integral, contract the isotropic tensor integral with $\hat g$ before expanding in $\epsilon$:

$$
\begin{aligned}
\int\frac{d^d\ell}{(2\pi)^d}\frac{\hat\ell^2}{(\ell^2+\Delta)^3}
 &=\frac{d-4}{d}\int\frac{d^d\ell}{(2\pi)^d}
 \frac{\ell^2}{(\ell^2+\Delta)^3}\\
 &=\frac{d-4}{d}\frac{\Delta^{d/2-2}}{(4\pi)^{d/2}}
 \frac{\Gamma(1+d/2)\Gamma(2-d/2)}{\Gamma(d/2)\Gamma(3)}\\
 &=-\frac{\epsilon\Gamma(\epsilon)\Delta^{-\epsilon}}{2(4\pi)^{2-\epsilon}} .
\end{aligned}
$$

Here $\Gamma$ is the Euler gamma function. Thus the complete shifted numerator gives

$$
\begin{aligned}
&\int\frac{d^d\ell}{(2\pi)^d}
 \frac{\hat\ell^2}{\ell^2(\ell+p_1)^2(\ell+p_2)^2}\\
&=\frac{\Gamma(1+\epsilon)}{(4\pi)^{2-\epsilon}}
 \int_0^1 dx\int_0^{1-x}dy\,
 \left[-\Delta^{-\epsilon}
 +(x\hat p_1+y\hat p_2)^2\Delta^{-1-\epsilon}\right].
\end{aligned}
$$

For nonexceptional momenta $\Delta$ vanishes linearly at the three corners. The second term has no pole near $d=4$. Restricting the constant Laurent coefficient to four-dimensional external data, the operation $\operatorname{Fin}$ of Paper I, gives

$$
\operatorname{Fin}\int\frac{d^d\ell}{(2\pi)^d}
 \frac{\hat\ell^2}{\ell^2(\ell+p_1)^2(\ell+p_2)^2}
 =-\frac{1}{16\pi^2}\int_0^1 dx\,(1-x)
 =-\frac{1}{32\pi^2}.
$$

This is the scalar integral for a single numerator. For a graph with subdivergences the pole subtractions precede $\operatorname{Fin}$. An interacting reduction to the retained fields alone still requires summing the transformed pair and complement contractions, both cuts and the counterterms of §8.

## Exact checks

Run from the repository root with Python 3 and SymPy 1.14.

```sh
python3 stage40/verify_bv.py
python3 stage40/verify_bmhv.py
```

[Graded polynomials](verify_bv.py) check the neutral superpotential, its BV shear, a nonlinear cotangent lift, the component cancellation after covariant integration by parts, and the exterior expansion in each vertex channel. [Clifford and propagator checks](verify_bmhv.py) use symbolic momenta. A direct derivative of the cubic master defect checks 16 ordered coefficients of §7. The finite representation tests three hat directions. The analytic calculation uses the formal BMHV algebra and $\hat g^m{}_m=-2\epsilon$.
