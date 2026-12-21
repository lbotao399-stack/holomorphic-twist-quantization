# Ordered matter line in the physical BMHV integral

[Result](README.md) · [Local components](vertices58.log) · [Open-chain calculation](chain.py) · [Individual graphs](rings.json) · [Gauge and rigid restoration](WARD.md)

## 1. Restriction of the one-loop graph

Take the order-$m$ input Taylor coefficient in [§1](README.md#1-two-independent-covariant-jets). It has dimension $5/2+m$ and left weight $(m+1)/2$. In the rigid output with two barred gauginos there are $m$ vector or derivative slots and weight $m/2$. In the ordinary insertion with one barred gaugino, or its gauge variation with one additional ghost, there are $m+1$ such slots and weight $(m+1)/2$. The weights force every slot to be plus. The independent physical momenta used below determine these local components.

At a connected one-particle irreducible one-loop graph the internal degree of each vertex is two. Both matter slots of the source must be internal. Every vertex reached by a matter line has at least two matter slots. With no matter output the next line is again a matter line. Thus the whole ring consists of matter propagators. Every connection from the source exponentials is external. Their factors are the two outside transporters of the result. There is no internal gauge field, gauge-fixing mixing or ghost. This argument uses the pure gauge coefficient with no superpotential or mass insertions.

The unmarked ring with one external $\bar\lambda$ has a single $Y_2$ of [the physical action](../stage26/chiral/cmodel.py#L118-L128). Traversing from the scalar source, one sees scalar vertices, then $Y_2$, then fermion vertices. The scalar seagull has a zero contraction of two plus vectors. Neither $F$ nor $D$ can propagate around this ring. The gaugino emitted at $Y_1$ is unbarred.

For the rigid mark the quadratic variation vanishes [component by component](../stage56/chiral.log). The projection of the complete cubic and quartic variations is small enough to give explicitly. [vertices58.py](vertices58.py) takes the incoming momenta of the matter pair to be $q,-q-p$, with $q$ unrestricted and $p$ the momentum of the gauge leg. It projects only the gauge legs and keeps the spin indices of both internal ends.

| Variation | Two internal fields | Nonzero primitive terms | Result |
|---|---|---|---|
| Quartic | all seven eligible choices | 0 | 0 |
| Cubic | $\bar\phi,\Psi$ | $Q\bar\psi$ in the fermion vertex and both scalar derivative terms | 0 |
| Cubic | $\bar\phi,\phi$ | both scalar derivative terms and $Q\bar\psi$ in $Y_2$ | 0 |
| Cubic | $\Psi,\Psi$ | $QV$ in the fermion vertex and $Q\phi$ in $Y_2$ | opposite barred tensors |

The last line involves **different contractions in the hat spin space**. The gauge vertex connects the two matter spinors. The Yukawa variation pairs each with a fixed spinor. For the [Stage 25 prescription](../stage25/bmhv.py#L49-L101), the fixed-spinor matrix element of a single hatted gamma is zero. The other two cubic cancellations use one and the same spin pairing. There are 27 eligible cubic terms, eight with nonzero arrays after projection. These counts and the tensor cancellations are [reproduced here](vertices58.log). Terms in the explicit hatted gluon coupling vanish on these backgrounds. For a gauge mark the cubic breaking is [Stage 56](../stage56/README.md#1-three-field-gauge-breaking) with $\hat\partial c=0$. The quartic gauge breaking requires an external hatted vector.

## 2. Why the simplex is ordered

Temporarily remove the two outside transporters. Write $n$ for the number of bulk vertices and label their positions $1,\ldots,n$ traversing from the scalar to the spinor. The $n+1$ denominators have momenta, up to reversal,
$$
 k,\quad k+p_1,\quad\ldots,\quad
 k+\sum_{\substack{1\le j\le n\\\mathrm{bulk\ positions}}}p_j .
$$
The scalar source carries $-k$. With Feynman parameters $x_0,\ldots,x_n$ summing to one, the shift in the [Stage 52 pole formula](../stage52/POLE.md) is
$$
 K=\sum_{\substack{1\le j\le n\\\mathrm{bulk\ positions}}}t_j p_j,
 \qquad t_j=\sum_{\substack{j\le l\le n\\\mathrm{denominators}}}x_l.
$$
Hence $x_0=1-t_1$, $x_j=t_j-t_{j+1}$ for $j<n$, $x_n=t_n$. The absolute determinant is one. The external phase and integration region are
$$
 \exp\left(i\sum_{\substack{1\le j\le n\\\mathrm{bulk\ positions}}}
 [\beta+t_j(\alpha-\beta)]\cdot p_j\right),
 \qquad 1>t_1>\cdots>t_n>0 .
$$
The two Wick orientations remove the overall $1/2$. All factorials for repeated vertices have been removed by the assignment to ordered slots.

In the ordinary and rigid graphs there are $n$ powers of loop or external momentum in the numerator before the exponential. Each scalar vertex contributes one and each fermion propagator contributes one. Let $r$ count hat momenta. For a hatted trace there must be at least two. The radial equation requires $n-1-r/2$ minus momenta and there are at most $n-r$ available. Thus $r=2$ and all remaining numerator momenta are minus. All external momenta have zero minus component. In particular no denominator shift remains in the prefactor. For the rigid mark the terms with no hat momentum cancel in §1.

The two hats give the same result in the two contractions of §1 if they lie on the same side of the mark, since $(\hat k_m\Gamma^m)^2=-\hat k^2$. If they straddle it only the connected spin chain remains. The Clifford minus, $2^{-1}$ in the radial equation and $-2$ in $d-4=-2\epsilon$ give $+1$ multiplying the two four-dimensional propagator matrices with their hat generators removed.

## 3. Open Majorana chain

Let $d_1,d_2$ here denote the two components of $\alpha-\beta$ as in [chain.py](chain.py). They are independent of the continued spacetime dimension. For lower dotted components use the engine pairing $M\wedge L=M_1L_2-M_2L_1$ and $d\cdot M=d_1M_1+d_2M_2$ with the source components dual to them. $L$ denotes the polarization of the gaugino at $Y_2$, $M,N$ the physical plus vector polarizations. They are commuting test coefficients after the external odd ordering has been fixed.

Starting at the spinor source and heading towards $Y_2$, the unshifted loop coefficient is $+1$. The exponential before shifting has loop factor $e^{-i(\alpha-\beta)\cdot k}$. By the two off-diagonal spinor contractions of [Stage 52](../stage52/POLE.md#2-radial-equation), substitute $k_{-\dot1}=-i d_2$, $k_{-\dot2}=i d_1$. The scalar insertion becomes $2i k\cdot M=d\cdot M$ in the physical metric. For the fermion propagator $P$ denotes its barred numerator after this substitution and $H$ the numerator of the hat branch with $\hat k_m\Gamma^m$ removed. The gauge vertex $B(M)$ has the right-left block of $C_4\gamma\cdot M$. With [Stage 25 matrices](../stage25/conventions.py#L28-L71),
$$
\begin{aligned}
 P&=\begin{pmatrix}0&0&0&0\\0&0&i d_2&-i d_1\\0&i d_2&0&0\\0&-i d_1&0&0\end{pmatrix},
 &H&=\begin{pmatrix}0&i&0&0\\-i&0&0&0\\0&0&0&-i\\0&0&i&0\end{pmatrix},\\
 B(M)&=\begin{pmatrix}0&0&0&0\\0&0&0&0\\0&-iM_2&0&0\\0&iM_1&0&0\end{pmatrix}.
\end{aligned}
$$
The reversed gauge vertex is $-B(M)^T$ with the generator also transposed, the minus coming from the two odd fields. The source selects the first row. The Yukawa column with $g\sqrt2$ suppressed is $(0,0,-L_2,L_1)^T$.

The first row of $P$ is zero. Hence the propagator next to the spinor source must be hatted. From that end the nonzero vertices have transposed generators until the other hat, then ordinary generators. Indeed
$$
 -B(M)^TP=-(d\cdot M)\operatorname{diag}(0,1,0,0),\qquad
 PB(M)=(d\cdot M)\operatorname{diag}(0,1,0,0).
$$
The first row of $H(-B(M)^T)H$ is $(0,0,iM_1,iM_2)$. Against the Yukawa column it gives $-i M\wedge L$. Against $B(N)P$ followed by that column it gives $i(N\wedge M)d\cdot L$. These are the two possible transitions. [The matrix check](chain.log) keeps both source components independent.

## 4. Individual answers and their sum

Let $j$ be the position of $Y_2$ in **decreasing** time order. Let $a>j$ be the start of the transposed suffix and $r=n-a+1$ its length, now counting vertices. In the word $\rho_n^T\cdots\rho_a^T\rho_{a-1}\cdots\rho_1$ the subscripts name ordered external generators. The corresponding polarization at $j$ is $L$ and the others are $V_i$. The unmarked finite hat contribution in units of $g^n/(16\pi^2)$, before the real-frame subtraction, is
$$
 i\sqrt2(-1)^r
 \begin{cases}
 (V_a\wedge L)\displaystyle\prod_{i\ne j,a}d\cdot V_i,& a=j+1,\\[3pt]
 -(V_{a-1}\wedge V_a)(d\cdot L)
 \displaystyle\prod_{i\ne j,a-1,a}d\cdot V_i,& a>j+1 .
 \end{cases}
$$
Products range over $1,\ldots,n$. These follow by the two projectors and the two rows in §3. At degree two there is just $-i\sqrt2(V_2\wedge L)\rho_2^T\rho_1$.

For the rigid mark at position $l>j$, replace $V_l$ by the second barred gaugino, multiply by $2$ and keep exactly $j<a\le l$. The $2$ is the product of $-2$ in the gauge-field variation with the sign of the odd source. Put the external odd fields in order after this substitution. This prescription is the straddling condition of §2. It gives [2, 8 and 40 nonzero entries](ordered.log) for two, three and four bulk slots.

In the covariantly paired representation $\rho^T=-\rho$, so the suffix sign cancels. Sum the first line with the next transition using
$$
 (M\wedge L)(d\cdot N)-(M\wedge N)(d\cdot L)
 =(N\wedge L)(d\cdot M).
$$
Induction replaces $V_{j+1}$ by $V_l$ in the wedge, leaving $d\cdot V_i$ on every other vector. The result is
$$
 -2i\sqrt2\,(L\wedge V_l)\,
 \rho_n\cdots\rho_1
 \prod_{i\ne j,l} d\cdot V_i.
$$
With §2 the three strings of vectors are precisely the three ordered transports between $\beta$, the two gauginos and $\alpha$. Multiplying by the two source transports gives [the formula](README.md). For arbitrary chiral generators the same result in the matched prescription follows from [the unmarked subtraction](WARD.md).
