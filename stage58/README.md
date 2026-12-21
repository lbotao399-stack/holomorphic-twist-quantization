# Stage 58. The Konishi pair with the whole Wilson line

[Physical chains](CHAIN.md) · [Both restoring identities](WARD.md) · [Individual ordered amplitudes](rings.json) · [Three and four fields](rigid.log) · [Face terms](gauge.log) · [Path check](ordered.log)

This computes the derivative graphs left open in [Stage 36](../stage36/ch3_1_4/README.md) and the higher-letter curvature terms omitted from the two-letter quotient of [Stage 41](../stage41/README.md). It concerns the **one-loop pure gauge output** of the Konishi pair in BMHV. Use massless matter at the zero vacuum, no superpotential insertions, the chiral Majorana continuations A or H, physical plus backgrounds, and the [finite source prescription](WARD.md). Keep arbitrary open matrices. Gauge-invariant physical charges require anomaly cancellation. The result holds at every gauge degree on the indicated component.

## 1. Two independent covariant jets

Use the spinors $\alpha,\beta$ of [Stage 52](../stage52/README.md). Suppress the common spacetime origin. In the engine convention $\nabla=\partial+gV^E\rho_E$ with $t_E=i\rho_E$ in [Paper I](../papers/I_dr_axiomatic/sections/s09_general.tex#L188-L227). Write $U(x',x'')$ for straight parallel transport **from** $x''$ **to** $x'$. The integration starts at $x'$ and the first matrix sits on the left. Its linear term is
$$
 g\int_0^1 ds\,(x''-x')^{\dot a}V_{+\dot a}{}^E(x'+s(x''-x'))\rho_E .
$$
The order-$m$ term uses $0<s_1<\cdots<s_m<1$ in this same order. Equivalently $U(x,x+\beta)X(x+\beta)=e^{\beta\cdot\nabla}X(x)$ for a column, by differentiation along the ray. For a row, reverse the transport. Thus the source factors are
$$
 (\bar\phi(\alpha) U(\alpha,0))_I,
 \qquad
 (U(0,\beta)\hat\psi_+(\beta))^J.
$$
The hat on the physical letter includes its auxiliary antifield as in Paper I. The hat on loop momentum below denotes its evanescent component.

On the ordered triangle $0<t_D<t_C<1$ put the gaugino with gauge index $C$ at $x_1=\beta+t_C(\alpha-\beta)$ and that with index $D$ at $x_2=\beta+t_D(\alpha-\beta)$. The names on $t_C,t_D$ are **position labels**. A repeated gauge index contracts only between a field and its generator. With the dotted pairing of the engine the answer is
$$
\begin{aligned}
&s_1\left[(e^{\alpha\cdot\nabla}\bar\phi)_I
                 (e^{\beta\cdot\nabla}\hat\psi_+)^J\right]
 \big|_{\bar\lambda\bar\lambda,\,V_+}
\\
&=\frac{-2i\sqrt2\,g^2}{16\pi^2}
 \int_0^1dt_C\int_0^{t_C}dt_D\,
 \bar\lambda_{\dot a}{}^C(x_1)\bar\lambda^{\dot a D}(x_2)
\\
&\qquad\times\left[
 U(0,\beta) U(\beta,x_2)\rho_D U(x_2,x_1)\rho_C
 U(x_1,\alpha)U(\alpha,0)
 \right]^J{}_I .
\end{aligned}
$$
This is an identity of jet series. Each Taylor coefficient is a local composite. It makes no assertion of ultraviolet convergence of a separated finite-length Wilson operator.

The factor $1/2$ at coincidence gives $+i\sqrt2\,g^2(t_Dt_C)^J{}_I/(16\pi^2)$ multiplying the gaugino product. For a derivative on the first input the two translation weights are
$$
 \int_0^1dt_C\int_0^{t_C}dt_D\,(t_C,t_D)=(1/3,1/6).
$$
An order-$g^3$ vector on the central segment has the three matrix orders $\rho_E\rho_D\rho_C$, $\rho_D\rho_E\rho_C$, $\rho_D\rho_C\rho_E$. At zero external momenta each carries $(\alpha-\beta)\cdot V^E/6$. The outside terms have weights $\beta\cdot V^E/2$ on the left and $-\alpha\cdot V^E/2$ on the right. These five terms are the linear connection expansion of the displayed matrix.

For one derivative on the first input, the vector coefficient after removing the common prefactor is
$$
 \tfrac16\rho_E\rho_D\rho_C
 +\tfrac16\rho_D\rho_E\rho_C
 -\tfrac13\rho_D\rho_C\rho_E
 =
 \tfrac13\rho_D[\rho_E,\rho_C]+\tfrac16[\rho_E,\rho_D]\rho_C .
$$
This is precisely the connection part of the two translated gauginos. The corresponding check for a derivative on the second input exchanges the two weights. Higher coefficients use the full ordered product.

## 2. The straight bilocal and the first curvature term

For $\bar\phi(x')U(x',x'')\hat\psi_+(x'')$, put the origin at $x'$, set $\alpha=0$, $\beta=x''-x'$ and contract the matter indices. The order-$g^2$ colour factor under the integral, with its transport kept, becomes
$$
 \operatorname{tr}_{\mathcal R}
 \left(\rho_D U(x_2,x_1)\rho_C U(x_1,x_2)\right).
$$
This follows by composition along the same straight segment. In an Abelian theory both lines cancel. In a non-Abelian theory the intervening adjoint transport remains.

For the two jets of §1 with independent $\alpha,\beta$, the contour is instead $0\to\beta\to\alpha\to0$ in matrix order. Choose radial gauge about the origin. From $x^{\dot a}V_{+\dot a}=0$ and $[\nabla_{+\dot b},\nabla_{+\dot a}]=gF_{+\dot b,+\dot a}{}^E\rho_E$,
$$
 \frac{d}{ds}\big(sV_{+\dot a}(sx)\big)=s x^{\dot b}F_{+\dot b,+\dot a}(sx).
$$
Both outside transporters become the identity. The part of total displacement degree two of the remaining line integrand is
$$
 \tfrac12(\alpha-\beta)^{\dot a}
    (\beta+t(\alpha-\beta))^{\dot b}F_{+\dot b,+\dot a}(0)
 =\tfrac12\beta^{\dot b}\alpha^{\dot a}F_{+\dot b,+\dot a}(0).
$$
The difference from separate radial translations at this degree therefore contains
$$
 \frac{-i\sqrt2\,g^3}{6(16\pi^2)}\,
 \beta^{\dot b}\alpha^{\dot a}F_{+\dot b,+\dot a}{}^E\,
 \bar\lambda_{\dot c}{}^C\bar\lambda^{\dot c D}
 \big(\rho_E\rho_D\rho_C+\rho_D\rho_E\rho_C+\rho_D\rho_C\rho_E\big)^J{}_I .
$$
The curvature includes its commutator. The coefficient at strictly $g^3$ uses its linear part. In an anomaly-free Abelian pair of charges $+1,-1$, select only the $+1$ Konishi source. Then $\rho=-i$ and the multiplier of $\beta^{\dot b}\alpha^{\dot a}F_{+\dot b,+\dot a}\bar\lambda_{\dot c}\bar\lambda^{\dot c}$ is $\sqrt2\,g^3/(32\pi^2)$. For the sum of the two sources it vanishes. This is a coefficient before the supersymmetry quotient. A derivative Konishi input need not be a classical cycle.

## 3. Replay

Run `python3 stage58/check.py` from the repository root. [wilson.py](wilson.py) uses the Stage 52 angular rule with three or four independent physical momenta. [chain.py](chain.py) separately multiplies the spin matrices. [vertices58.py](vertices58.py) checks the local cancellations before the angular rule. [ordered.py](ordered.py) compares the straddling cuts with the direct cycles. [rigid.py](rigid.py) and [gauge.py](gauge.py) vary the unmarked answer and check the actual marked diagrams.

In [rings.json](rings.json) uppercase letters denote generators and lowercase their reference transposes. `region` lists the slots in **decreasing** $t$ order. In a source term with `D[phib]` or `D[psi+]` the missing vector is at $s\alpha$ or $s\beta$ with $0<s<1$. `L` is the barred gaugino, `c` the ghost, and `V` the connection. The ordered external slots are `C,D,E,F`. Their momenta are $b,c,p,q$. The field label distinguishes a ghost from the second momentum. `oriented` retains both graph orientations, including their factor $1/2$. `combined` sums the orientations with the same external data. The unmarked table stores the part from the hatted trace before the real-frame subtraction. The projected answer uses the finite change on **both** source inputs.
