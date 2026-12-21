# The gaugino contact from the Ward identity on the connection

[Free fields](../stage81/DRESS.md) · [Gauge and matter couplings](../stage89/DEGREE.md) · [Counterterms](../stage82/CUT.md) · [Both homotopies](../stage85/README.md) · [Run the calculation](check.py)

## 1. A single physical end

Use the unshifted BV complex before taking constant gauge invariants, with the selected supersymmetry ghost set to one. Use [Stage 23 signs](../stage81/DRESS.md#1-coordinates-used-in-the-calculation), canonical kinetic terms, an invariant metric $\kappa$, any unitary representation and invariant polynomial potentials as in [Stage 89](../stage89/README.md). The gauge Lie algebra has bracket $f_{AB}{}^C$, with abstract adjoint slots $A,B,C$. In the two dotted components $\dot\alpha=\dot0,\dot1$, the linear differential $M$, contraction $h$, acyclic line $A$ and BV pairing $K$ of [Stage 81](../stage81/README.md) obey
$$
\begin{aligned}
 M V_{+\dot\alpha}&=\partial_{+\dot\alpha}\mathfrak c-2\bar\lambda_{\dot\alpha},
 &h\bar\lambda_{\dot\alpha}&=-V_{+\dot\alpha}/2,\\
 hV_{+\dot\alpha}&=\Pi V_{+\dot\alpha}=0,
 &A(\bar\lambda_{\dot\alpha},-)&=\tfrac12 K(V_{+\dot\alpha},-).
\end{aligned}
$$
Here $\Pi$ is the linear projector. The last line follows from $A=-K(h\,\cdot,\cdot)$. Thus this contact reads precisely the antifield of the plus connection. [Both components](check.log) follow from the original free matrices.

Let $P_H$ here denote the projection on insertions of [Stage 85](../stage85/README.md), through gauge transport and split elimination, before independent finite matching. Use translationally invariant minimal subtraction in both theories and keep the prescribed local one-loop action $I_{\rm std}^{(1)}$. Write $s_{\rm std}$ for the restored BV differential at the standard endpoint. For this calculation evaluate the final answer on bottom jets. The tree projection there is $\pi_\infty$. Because every split line on $V_+$ vanishes and the primitive transport kills affine sources,
$$
 P_H^{(0)}V_+=P_H^{(1)}V_+=0,\qquad
 P_H^{(0)}\mathfrak c=\mathfrak c,\qquad P_H^{(1)}\mathfrak c=0 .
$$
Indeed both $V_+$ and $\mathfrak c$ have zero acyclic response and zero insertion Hessian. A split ring opened on $V_+\mathfrak c$ also vanishes at the $V_+$ end. For $U_1$ the positive integrated gauge generator, the remaining term is
$$
 P_H^{(1)}[V_+,\mathfrak c]=-\pi_\infty U_1[V_+,\mathfrak c].
$$

Apply $P_Hs_{\rm std}=s_{\rm ret}P_H$ to $V_+$, using $s_{\rm std}^{(0)}V_+=\partial_+\mathfrak c+g[V_+,\mathfrak c]-2\bar\lambda$ from [the action](../stage23/manuscript_cubic.py#L132-L141). The new primitive odd cut also kills a linear field. Therefore
$$
\begin{aligned}
 P_H^{(0)}\bar\lambda_{\dot\alpha}&=\tfrac12\partial_{+\dot\alpha}\mathfrak c,\\
 2P_H^{(1)}\bar\lambda_{\dot\alpha}
 &=\pi_\infty\{I_{\rm std}^{(1)},V_{+\dot\alpha}\}_K
   -g\pi_\infty U_1[V_{+\dot\alpha},\mathfrak c].
\end{aligned}
$$
This calculation uses the Ward identity on the open adjoint slot. Restrict to invariants only after contracting the outputs. The same equation on the split side has the transported $I_S^{(1)}$ and zero gauge path.

## 2. Evaluation of the connection term

Take $p$ to be the output plus symbol, $q$ the input on the vector, $p-q$ that on the ghost. In the order $V^A_{+\dot\alpha},\mathfrak c^B$ remove $g\kappa^{AD}\kappa^{BE} f_{DEC}\mathfrak c^C$ with $f_{DEC}=f_{DE}{}^J\kappa_{JC}$. The short boundary and double marks of [Stage 88](../stage88/CUTS.md#4-physical-two-line-responses) give
$$
\begin{array}{c|rrrr}
 &\mathrm{RP}&\mathrm{PR}&\mathrm{KB}&\mathrm{BK}\\\hline
 &-2(p-q)_{\dot\alpha}&-2q_{\dot\alpha}&-2(p-q)_{\dot\alpha}&-2q_{\dot\alpha}.
\end{array}
$$
For $q=up$ the two terms on $1/2<u<1$ give $(1-u)+u=1$ and those on $0<u<1/2$ give $u+(1-u)=1$, after removing $-2p_{\dot\alpha}$. The zero-time numerator vanishes on the double marks. For any input jet polynomial $J(q)$ the stripped integral in units $1/(16\pi^2)$ is $-2p_{\dot\alpha}\int_0^1J(up)\,du$.

With $C_{\rm ad}=-\kappa^{AB}\operatorname{ad}_A\operatorname{ad}_B$, invariance gives $f_{AB}{}^J\kappa^{AD}\kappa^{BE} f_{DEC}=(C_{\rm ad})^J{}_C$. Hence
$$
\boxed{\displaystyle
 P_H^{(1)}\bar\lambda_{\dot\alpha}
 =\tfrac12\pi_\infty\{I_{\rm std}^{(1)},V_{+\dot\alpha}\}_K
 +\frac{g^2}{16\pi^2}C_{\rm ad}\,\partial_{+\dot\alpha}\mathfrak c .}
$$
The second term vanishes on the centre. For a specified one-loop insertion add its own tree image. For an independent finite change of prescription include [the tangent of the finite counterterm](../stage82/CUT.md#1-which-cut-remains-after-the-subtraction). This single-end result uses the indicated physical BV source. The [gauge-class lift](../stage85/LOOP.md#1-physical-lift-and-current) and connected pairs must still be applied on products.

## 3. Every ordered open pair of ten end types

[graded.py](graded.py) appends the two physical gauginos, $\psi_+$ and $\lambda_-^\ddagger$ to the six [Stage 88 ends](../stage88/CUTS.md#2-a-finite-termination-argument-at-arbitrary-coupling-degree). Their codes are respectively `u,v,p,d`. The new ends have tree images $\partial_{+\dot0}\mathfrak c/2,\partial_{+\dot1}\mathfrak c/2,\Psi/3,\mathfrak b$. Keep the **actual** ends in the Hessian. In particular the open gaugino pair is not obtained by substituting these images before differentiation.

For $n$ background Hessians every leading path must have transverse degree $n-1$ on the family one-form or $n-2$ on the ordinary contact. The [backward bound](../stage89/DEGREE.md#3-a-finite-certificate-for-all-path-lengths) is attained exactly at the allowed threshold or the prefix is discarded. The code checks that the surviving transition layers empty without a repeated layer. Exact multiplication then gives the following numbers of nonzero marked numerators before integration of heat times.

| Column | $n=1$ | $2$ | $3$ | $4$ | $5$ | $n>5$ |
|---|---:|---:|---:|---:|---:|---:|
| First interval, one-form | 138 | 670 | 780 | 272 | 0 | 0 |
| Second interval, one-form | 0 | 0 | 0 | 0 | 0 | 0 |
| Standard, ordinary | 0 | 320 | 800 | 740 | 264 | 0 |
| Split, ordinary | 0 | 208 | 0 | 0 | 0 | 0 |

For plus loop symbols $x,y$, minus symbols $l,m$ and total heat time $T$, the maximal covariance term for any polynomial $F$ is
$$
 l^i m^j F(x,y)\ \longmapsto\
 T^{-i-j}(-1)^i\partial_y^i\partial_x^j F(\bar q).
$$
The argument $\bar q$ is the heat-weighted mean of the line shifts. Every minus symbol pairs once. This formula includes all derivatives on the input and vertex numerators. The [ordinary integral](../stage90/PERIOD.md) applies unchanged to a double mark by multiplying its polynomial by $\alpha_k=t_k/T$ for the one-form time $t_k$, evaluated at **both** cut times.

For a single short boundary on line $j$, the other $n$ barycentric fractions have $\alpha_i\ge\alpha_j$. Put $\alpha_j=z$ and $\alpha_i=z+(1-(n+1)z)u_i$ with $u$ on the unit simplex. The density is $(1-(n+1)z)^{n-1}dz\,d^{n-1}u$. On a monomial of powers $a_i$ on the other lines, write $d$ for its total degree and $|b|$ for the total of the binomial powers of $u_i$. Simplex and beta integration give
$$
 \sum_{\substack{0\le b_i\le a_i\\\mathrm{binomial\ expansion}}}
 \frac{(d-|b|)!\prod_{i\ne j}\binom{a_i}{b_i}b_i!}
 {(n+d)!(n+1)^{1+d-|b|}} .
$$

Run `python3 -B research.py check 91`. In [contacts.py](contacts.py), `jet('uv', (0,), (1,))` gives the one-form terms with one derivative at each end. Use `form=False` for the ordinary contact and `leg=1` for the second interval or split endpoint. Restore [the ordered tensors](../stage90/COLOUR.md), treating `u,v,d` as adjoint and `p` as a matter slot. These are the two opened gauge kernels. For arbitrary BV sources the remaining split response and the reverse and homotopy terms are [Stage 85 (1)–(3)](../stage85/LOOP.md).
