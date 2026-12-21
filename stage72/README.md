# Stage 72. The first curvature derivative in ordinary BMHV

[Two-site symbols](two_site.py) · [Connection](CONNECTION.md) · [Exact colour tests](trees.py) · [Numerical erratum](RANK.md)

Use the [Stage 38 insertion](../stage38/deriv_g3/lib38.py), physical external fields, one power of the supersymmetry ghost and zero antifields after the variation. Take the two open curvature letters of pure four-dimensional super Yang–Mills. In the following polynomials suppress the common $1/(16\pi^2)$ and restore $g^j$ on $j$ output fields. The [engine letter](../stage25/model.py#L109-L132) has field projection $\mathfrak f=i\widehat f/2$, so the pair carries the factor $-1/4$ relative to two manuscript curvatures. Write $f$ for $\widehat f$ on this projection. In the [component convention](../stage36/ch3_2_3_5/ops36.py), $\partial_{\dot a}$ and $V_{\dot a}$ below are the plus components $\partial_{+\dot a}$ and $V_{+\dot a}$. With $\varepsilon^{\dot0\dot1}=1$ and $\bar\lambda_{\dot a}=-Q V_{\dot a}/2$,
$$
 f=\partial_{\dot0}V_{\dot1}-\partial_{\dot1}V_{\dot0}
      +g[V_{\dot0},V_{\dot1}],\qquad
 E=\nabla_{\dot a}\bar\lambda^{\dot a},\qquad
 \nabla_{\dot a}=\partial_{\dot a}+g[V_{\dot a},\,\cdot\,].
$$

Run `python3 -B stage72/check.py` from the repository root. The graph comparison and polynomial tests are separate.

## 1. Fix the two-field answer first

Use $D$ for the connected two-site graph polynomial before finite changes. Words $0,A,B$ have no derivative, $\partial_{\dot b}$ on the first input, $\partial_{\dot b}$ on the second input, respectively. The capital labels also indicate the two open colours. With the supplied invariant trace form $\langle\, ,\,\rangle$, the [two colour tensors](../stage38/deriv_g3/basis38.py#L26-L34) are
$$
 c_4(x,y)=\langle[A,x],[B,y]\rangle,\qquad c_5(x,y)=c_4(y,x).
$$
In the following formulas each displayed product inside $c_4$ or $c_5$ retains its written slot order. The zero-jet lift is
$$
 \mathrm{lift}_0=-\tfrac12 c_4(\nabla_{\dot a}f,\bar\lambda^{\dot a})
                 +\tfrac12 c_4(\bar\lambda_{\dot a},\nabla^{\dot a}f).
$$
The derivative weights $(w_1,w_2)$ are $(1/3,1/6)$ for $A$, $(1/6,1/3)$ for $B$. They are the integrals of $1-r_1,r_1$ over $0\le r_1\le 1$, $0\le r_2\le 1-r_1$, in the two orders. Parentheses on dotted indices average the two orders. Thus
$$
\begin{aligned}
 \mathrm{lift}={}&-w_1 c_4(\nabla_{(\dot b}\nabla_{\dot a)}f,\bar\lambda^{\dot a})
 -w_2\varepsilon^{\dot a\dot c}c_4(\nabla_{\dot a}f,\nabla_{(\dot b}\bar\lambda_{\dot c)})\\
 &+w_1\varepsilon^{\dot a\dot c}c_4(\nabla_{(\dot b}\bar\lambda_{\dot a)},\nabla_{\dot c}f)
 +w_2\varepsilon^{\dot a\dot c}c_4(\bar\lambda_{\dot a},\nabla_{(\dot b}\nabla_{\dot c)}f).
\end{aligned}
$$
For an $E$ insertion take leg 0 to carry $\bar\lambda$, leg 1 to carry $V$. Derivatives act by $ip$. In the polynomial ring of independent momenta the linear equation has symbol
$$
 E_{\rm lin}=i(p_{0,+\dot0}\bar\lambda_{\dot1}-p_{0,+\dot1}\bar\lambda_{\dot0}).
$$
The two-field coefficient of $D-\mathrm{lift}$ is divisible by $E_{\rm lin}$. The quotient is unique since this polynomial is a nonzero divisor. [Solving the coefficient equations](two_site.py) gives the following coefficients in the order
$$
 (\nabla_{\dot b} f)E,\qquad f\nabla_{\dot b}E,\qquad
 V_{\dot a}\nabla^{\dot a}\nabla_{\dot b}E,\qquad
 (\partial_{\dot b}V_{\dot a})\nabla^{\dot a}E .
$$

| Word | Colour | First | Second | Third | Fourth |
|---|---|---:|---:|---:|---:|
| $A$ | $c_4$ | $-13/24$ | $-11/48$ | $1/24$ | $1/16$ |
| $A$ | $c_5$ | $-3/8$ | $-7/16$ | $1/24$ | $1/48$ |
| $B$ | $c_4$ | $-3/8$ | $-7/16$ | $1/24$ | $1/48$ |
| $B$ | $c_5$ | $-13/24$ | $-11/48$ | $1/24$ | $1/16$ |

For $0$ the ordered basis $fE,V_{\dot a}\nabla^{\dot a} E$ has coefficients $-2/3,1/12$ for each colour. Subtract the **three-field expansion of the same expressions** next. For example the last two terms include derivatives acting on $[V_{\dot a},\bar\lambda^{\dot a}]$. Omitting these terms changes the test below.

## 2. An exact obstruction test

Use the [pair rule](../stage38/deriv_g3/ghost/ghost38.py#L1-L20). At $g^2$, the vanishing external-ghost channel forces a two-vector primitive $Y_2$ to vanish upon replacing either polarization by its momentum. Over a polynomial ring, $p_{\dot0}u^{\dot0}+p_{\dot1}u^{\dot1}=0$ implies $(u^{\dot0},u^{\dot1})=v(-p_{\dot1},p_{\dot0})$ by coprimality. Applying it twice gives one linear curl per slot. Completing the curls and derivatives covariantly leaves $E$ terms, $f[\bar\lambda_{\dot b},f]$ with either placement, and a free cubic vector primitive $Y_3$. This uses the allowed local redefinitions of Stage 38.

Take the three-field symbol on legs $(\bar\lambda,V,V)$ with external colours $(C,D,E)$, where the final colour label is independent of the equation $E$. Set $p_0=p_1=0$, $p_{2,+\dot b}=1$ and every other momentum component to zero. For $\dot c$ the other component, take the first row minus the second. Each listed polarization component is one, all others zero.

| Row | Gaugino | First vector | Second vector | Colour order |
|---|---|---|---|---|
| 1 | $\bar\lambda_{\dot c}$ | $V_{\dot b}$ | $V_{\dot c}$ | $C,D,E$ |
| 2 | $\bar\lambda_{\dot b}$ | $V_{\dot c}$ | $V_{\dot c}$ | $D,C,E$ |

* The linear variation of $Y_3$ inserts $-2\bar\lambda$ in its symmetric three-vector polarization. The two evaluations coincide, for every colour tensor.
* A remaining $X_2 E_{\rm lin}$ contains $p_0$. Each $f[\bar\lambda_{\dot b},f]$ contains $p_1$. A free $(c,\partial f)$ pair $Z$ contains one derivative inside the pair and another on the spectator vector. All vanish.
* The known $(c,f)$ pair $P$ **does** contribute through the differentiated spectator. Use its [two rotations](../stage38/deriv_g3/ghost/ghost38.py#L181-L200) with colour `FF_ue_Xd` and unit Lorentz term $V_{\dot a}\bar\lambda^{\dot a}$. On word $0$ the two-row test gives a nonzero vector for the rotations. The subtracted data give precisely $1/4$ of that vector. This fixes the scalar in this pair prescription.

For $x=V,y=\bar\lambda,z=f$, the six Stage 38 chains in permutation order $xyz,xzy,yxz,yzx,zxy,zyx$ use
$$
 T(p,q,m)=\langle[m,[A,p]],[B,q]\rangle .
$$
Expanding in commutators with $A$ at the root gives $[p,[[B,q],m]]$. The only word ending in $B$ is $pmqB$ with coefficient one. The test on $L8=V_{\dot b}\bar\lambda_{\dot a}\partial^{\dot a} f$ gives the chain itself. Indeed the first row has $i^2\varepsilon^{\dot c\dot b}\varepsilon^{\dot b\dot c}=1$ for the fixed distinct components, and the second row vanishes. Thus the six coefficients can be read directly. For any compact nonabelian algebra restrict to a root $\mathfrak{su}(2)$ and an orthonormal triple. After extracting the common cube of $F_{012}$, the six evaluations with $(A,B,x,y,z)$ equal to $00012,00102,00120,01002,01020,01200$ give
$$
 \det\begin{pmatrix}
 0&0&0&1&0&-1\\0&1&0&0&-1&0\\1&0&-1&0&0&0\\
 0&0&0&0&1&1\\0&0&1&1&0&0\\1&1&0&0&0&0
 \end{pmatrix}=2 .
$$
The scalar products here use the positive invariant form of the compact real algebra, complexified for the spinors. On an abelian factor the brackets vanish.

## 3. Reconstruct the full residual

After the two-field subtraction and $P/4$, the entries on $L8$ are
$$
 \begin{array}{c|rrrrrr}
 &xyz&xzy&yxz&yzx&zxy&zyx\\\hline
 A&1/2&1/2&0&0&0&0\\
 B&0&0&-1/2&0&-1/2&0
 \end{array}
$$
For word $A$ the corresponding operator equals $-[V_{\dot b},\mathrm{lift}_0]$ acting on the first open index. For $B$ it acts on the second. This equality follows by expanding the two commutators in `rotation_op` and comparing all 24 words, before evaluating momenta.

For the remaining terms choose the pair $Z$ in the same colour as $P$, in the engine pair units of `ghost38.py`,
$$
 Z=\tfrac1{12}(\partial_{\dot b}V_{\dot a})\bar\lambda^{\dot a}
    +\tfrac16 V_{\dot a}\partial_{\dot b}\bar\lambda^{\dot a}
    +\tfrac12(\partial_{\dot a}V^{\dot a})\bar\lambda_{\dot b}.
$$
Equivalently the coefficients in the ordered `Zlb_lorentz` rows $(V,d),(V,V),(L,d)$ are $-5/12,1/2,1/6$. Subtract `pairs_Z` and, with the upper sign for $A$ and the lower sign for $B$,
$$
 \pm\tfrac16\big\{c_4(f,[\bar\lambda_{\dot b},f])-c_4([\bar\lambda_{\dot b},f],f)\big\}.
$$
The latter are the covariant variations of $f\nabla_{\dot b} f$ with the corresponding placements, modulo $E$. Division of **each** remaining coefficient by $E_{\rm lin}$ has zero remainder. The quotients contain one power of each vector polarization and one momentum. The external-ghost graph sums vanish and these choices introduce no external ghost on the indicated field projection. This proves both membership after the connection correction and nonmembership before it, at $g^2,g^3$.

[completion.py](completion.py) also checks word $0$ through $g^4$. In addition to the two completed $E$ terms in §1, include $V_{\dot a}V^{\dot a}E$ with chain coefficients $(0,1,0,-1,-1,1)/16$. The identity $D=\mathrm{lift}_0+\mathrm{pairs}_P/4+\text{equation terms}$ holds on every free associative word. The three inputs have 14, 110 and 588 graph labels. Four vector or spinor legs exhaust the degree for this zero-jet channel.

The calculation uses the local BMHV insertion, before passage to gauge-invariant cohomology. It does not identify the open-colour remainder with a new physical anomaly. See [Stage 43](../stage43/OPERATORS.md) for the projection to $Q_1$.
