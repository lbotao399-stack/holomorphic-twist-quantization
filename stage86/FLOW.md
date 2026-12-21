# Compute a projection and a homotopy by the same flow

[Free physical and retained pairs](../stage85/JETS.md) · [Cut calculation](HEAT.md) · [Evaluation](flow.py)

## 1. Reverse the free arrows without dividing by their count

Let $d$ be a free derivation and $h,i,p$ the count contraction of [Stage 85](../stage85/JETS.md). On paired generators $u\mapsto v$ write $R$ for the **undivided** odd derivation taking $v$ to $u$ and killing the remaining generators. Write $N=[d,R]$ for their counting derivation. All brackets here are graded operator commutators. Thus
$$
 R^2=0,\qquad R=Nh=hN,\qquad hR=Rh=0,\qquad pR=Ri=0 .
$$
Take $D=d+\delta$ square zero and killing the unit. Use the same completed filtrations as [the physical and retained rows](../stage85/JETS.md). Denote the corrected projection, section, homotopy and differential by $P,J,H,d_{\rm out}$ as in equation (1) there. Now evolve by an auxiliary dimensionless parameter $t$:
$$
 E_t=\exp(-t[D,R]),\qquad [D,R]=N+[\delta,R].
$$
This parameter counts discarded coordinates. It is independent of the momentum heat times on Feynman lines. By the contraction formulas,
$$
 RJ=PR=HR=RH=0,\qquad [D,R]J=P[D,R]=0,\qquad H[D,R]=R.
$$
For the last equation use $HD=1-JP-DH$. The commutators of $[D,R]$ with $D$ and $R$ are zero. In particular the identity on the retained directions is stationary even if $d_{\rm out}$ is nonzero.

The solution on $\ker P$ decays coefficientwise. Indeed $Jp+(1-JP)(1-ip)$ takes the free splitting to the perturbed splitting and has invertible leading term. On the free complement the conjugated generator starts with $N$ of strictly positive integer spectrum. At each successive order the time-convolution formula uses only products of a polynomial in $t$ with $e^{-kt}$, $k$ a positive integer. Equal rates just add powers of $t$. At the physical endpoint perform the argument with formal $\xi^-$ first. The net ghost bound then permits $\xi^-=1$ at each fixed order. Hence
$$
 \boxed{\begin{aligned}
 E_\infty&=JP,& P&=pE_\infty,& J&=E_\infty i,\\
 H&=\int_0^\infty R E_t\,dt,& d_{\rm out}&=pD E_\infty i .
 \end{aligned}}                                                       \tag{1}
$$
Here $pJ=Pi=1$ by the side conditions. The integral follows from $-\partial_t HE_t=R E_t$ and $HJ=0$. In particular $E_t-dt\,R E_t$ is a homotopy from the identity to $JP$. There is no unknown inverse of an interacting kinetic operator in (1). The only time integrals after expansion are
$$
 \int_0^\infty t^j e^{-kt}\,dt=\frac{j!}{k^{j+1}}\quad(k>0).
$$
For example for an input of free count $r$ and an output of free count $s$, a single insertion of $-[\delta,R]$ has scalar time factor
$$
 \int_0^t e^{-s(t-v)}e^{-rv}\,dv
 =\begin{cases}
 (e^{-rt}-e^{-st})/(s-r),&r\ne s,\\
 t e^{-rt},&r=s.
 \end{cases}
$$

## 2. Why the flow preserves the number of active slots

Suppose the coefficient $D_n$ has differential order at most $n+1$ on polynomials, in the sense of [the commutator test](README.md#2-higher-powers-from-the-same-data-structure). Commutation with a derivation preserves the bound. Indeed each commutator with multiplication through $R$ replaces a multiplication by another multiplication. By induction the same number of commutators still kills the result. Thus $S_{[D,R]}$ has nonnegative powers.

For the connected series $W_{E_t}(X)=\hbar\log E_t(e^{X/\hbar})$ solve
$$
 \partial_t W_{E_t}(X)=-S_{[D,R]}(W_{E_t}(X)),\qquad W_{E_0}(X)=X .
$$
No negative power can enter this equation. The limit in (1) preserves the bound, as do $p$ and $i$, which are free algebra substitutions. This proves the estimate simultaneously for $P,J$. For the transferred differential use $DJ=Jd_{\rm out}$, hence
$$
 S_{d_{\rm out}}(X)=p\,S_D(W_J(X)).
$$
To see this, differentiate $p W_J(X)=X$ and apply $p$ to $S_D(W_J)=d(W_J)_X S_{d_{\rm out}}$. The multiplication property of $p$ is essential. The same argument applies to $Q$ on the physical gauge classes before taking its cohomology. One uses $D=\mathbf D(1)$, or works first at variable rigid ghost and selects the linear term. A homotopy by itself need not have bounded differential order. The **family** $E_t-dt\,R E_t$ has the connected bound because the coefficient of $dt$ in its logarithm is $-R W_{E_t}$.

An alternative computation of the section uses only a stationary equation. Since $RJ=0$ and $R$ is a derivation, $R W_J=0$. Apply $R$ to $S_D(W_J)=d(W_J)_X S_{d_{\rm out}}$ and use $[d,R]=N$. This gives
$$
 \boxed{\displaystyle W_J(X)=iX-h\big(S_D(W_J(X))-d W_J(X)\big).}          \tag{2}
$$
Here $d W_J(X)$ means the free derivation acting on its **output**, distinct from the derivative $d(W_J)_X$. The equation converges in the perturbation filtration. At leading order $h$ divides only the positive complementary count. Even nonlinear composite sections therefore use the same free reversals.

## 3. The prescribed graph projection

In the split step the physical graph determines a projection $p_{\rm graph}$, not necessarily $P$ in (1). Use $d=M+i_w$, $i,p$ the inclusion and projection of the free retained algebra, and $R$ the reversed acyclic arrows there. The anticommutator with $i_w$ is zero. Apply (1) to the split differential $D$. The chain map $B=p_{\rm graph}J$ between the two retained differentials has leading term one. The section $j$ and homotopy $H_{\rm graph}$ of [Stage 81](../stage81/HOMOTOPY.md) are
$$
 j=JB^{-1},\qquad H_{\rm graph}=(1-jp_{\rm graph})H .                  \tag{3}
$$
Indeed $hj=0$, $p_{\rm graph}j=1$ and $hDj=0$. Thus $(i p_{\rm graph}+dh+hD)j=i$. Likewise $hH_{\rm graph}=p_{\rm graph}H_{\rm graph}=0$ and $hD H_{\rm graph}=h$, the last by $DH=1-JP-HD$ and $hJ=hH=0$. This gives exactly the two columns of the inverse in Stage 81. The bound on $p_{\rm graph}$ is [the point heat argument](HEAT.md#4-local-graph-projection-including-the-short-tail). The composition and inverse rules now prove it for the graph section. The same inverse rule handles $FG$ for the strict section in [Stage 85 §3](../stage85/README.md#3-a-strict-section-keeping-the-graph-projection-fixed).

## 4. Open colour

The proofs on invariant algebras suffice for invariant factors. A more useful computation keeps the factors open and contracts the invariant tensor last. Here is a precise extension for that operation.

Use the original equivariant polynomial rules on all slots. The shifted master identity has square $R_w$, the constant rotation, on the full space. At zero gauge coupling this vanishes. The order estimates for the heat tangent in [HEAT §3](HEAT.md#3-order-of-the-local-master-field) only differentiate its sourced identity once, so do not use vanishing of this square on coloured inputs. Likewise (1) can be computed on open slots. In fact its projection and section formulas require **no equation on the square**.

Keep $J=(1+h\delta)^{-1}i$, $P=p(1+\delta h)^{-1}$ and $H=h(1+\delta h)^{-1}$. Then $pJ=Pi=PJ=1$, $hJ=Ph=Hh=hH=0$ by the free side conditions. Use $hd+dh=1-ip$:
$$
 \begin{aligned}
 hDJ&=(1-ip-dh)J+h\delta J=J-i+h\delta J=0,\\
 PDh&=P(1-ip-hd)+P\delta h=P-p+P\delta h=0,\\
 HDR&=(1+h\delta)^{-1}(hd+h\delta)R=R .
 \end{aligned}
$$
Consequently $[D,R]J=P[D,R]=0$ and $H[D,R]=R$. The decaying-complement proof of (1) applies unchanged. Moreover $PDJ=pDJ$ because $hDJ=0$. Directly by multiplicativity of $p$ and $pJ=1$,
$$
 S_{pDJ}(X)=p\, S_D(W_J(X)).
$$
These identities prove exactly the order estimates required on the full tensor algebra before taking invariants. All entries are equivariant and restrict to the previous formulas. For the graph section use the open expression $J(p_{\rm graph}J)^{-1}$, which restricts to (3). In the strict version the free composite $FG$ is the identity even before taking colour invariants, since the free rotation term is zero. At nonzero coupling use the chain identities **on invariants only**.

## 5. If the variation squares to a defect

For an odd $D$ with curvature $D^2$, let $d_{\rm out}=PDJ$. The open calculation gives the full defect in these coordinates:
$$
 \boxed{\begin{aligned}
 1-JP&=DH+HD-HD^2H,\\
 DJ-Jd_{\rm out}&=HD^2J,\qquad
 PD-d_{\rm out}P=PD^2H,\\
 d_{\rm out}^{\,2}&=PD^2J .
 \end{aligned}}
$$
To verify the first line multiply by $1+h\delta$ on the left and $1+\delta h$ on the right. The difference of the first two terms on the right from the left is $h(d\delta+\delta d+\delta^2)h$. The next two identities follow by multiplying the first by $DJ$ or $PD$, since $HDJ=PDH=0$. Multiplying the second on the left by $PD$ proves the last. These are operator equalities. In particular the failure at a lifted source is obtained by inserting the curvature **before** the complementary propagator. The result needs the actual regulated or restored input $D$ and does not assert that an evanescent defect vanishes after subtraction.
