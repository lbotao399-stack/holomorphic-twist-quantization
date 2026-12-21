# Inverting the graph map without choosing representatives individually

[Projection by heat lines](README.md#3-local-output-including-overlapping-subtractions) · [Earlier contact construction](../stage43/CONTACTS.md) · [Test](fibre.py)

## 1. A single change of variables at every source degree

Translate both master fields to the solutions of [equation (1)](README.md#3-local-output-including-overlapping-subtractions). For a source perturbation $X$ on the full split complex put
$$
 D(X)=D^S(I+X),\qquad
 T(X)=\mathcal T(I+X)-\mathcal T(I),\qquad
 D_{\rm ret}(Y)=D^H(\mathcal T(I)+Y).
$$
Thus $D(0)=0,\ dD_XD(X)=0,\ dT_XD(X)=D_{\rm ret}(T(X))$. A derivative such as $dT_X$ acts on source directions. Write $d$ alone for the free differential $M$ on the complementary summand of monomials of positive acyclic count, extended by zero on count zero.

On a monomial of acyclic count $r>0$ apply the generator homotopy $h$ as an odd derivation divided by $r$, zero on the retained summand. Here coordinates have first been split by $\Pi$, including duals and every derivative. The anticommutator with $M$ counts $r$, so $dh+hd=1-\iota\pi,\ h^2=0$. These operations commute with total derivatives and are defined on densities modulo integration by parts, including tests.

The required coordinates are
$$
 \boxed{\displaystyle F(X)=\big(T(X),\,dhX+hD(X)\big).}                    \tag{2}
$$
Indeed, in the second coordinate,
$$
 d(dhX+hD(X))=dhD(X),\qquad
 dF_X D(X)=\big(D_{\rm ret}(T(X)),dhD(X)+h\,dD_XD(X)\big).
$$
Thus $F$ takes $D$ to $(D_{\rm ret},d)$. At linear source degree, zero loops and zero bulk interactions the two entries of $F$ are $(\pi X,(1-\iota\pi)X)$. Write the pair as one vector by including its first entry with $\iota$. For input $(Y,Z)$ iterate
$$
 X\longleftarrow\iota Y+Z-\big(\iota T(X)+dhX+hD(X)-X\big)
$$
starting at $\iota Y+Z$. Every replacement of the error raises the total formal order in bulk insertions, loops or sources after the leading linear factor has been removed. This proves uniqueness and computes the inverse on any finite coefficient. The construction needs the graph projection and the actual split differential. It does not solve for a primitive separately on each closed source.

## 2. Homotopy for all contacts and one operator

For a retained perturbation $Y$ take $F^{-1}(Y,0)$ as the section. On the interval $0\le t\le1$ with $dt$ on the left, apply
$$
 (Y,Z)\longmapsto (Y,t Z+dt\,h Z)
$$
between $F$ and $F^{-1}$. This intertwines the source master fields over the interval. In fact on the second entry
$$
 (dt\,\partial_t+d)(tZ+dt\,hZ)=t\,dZ+dt\,(Z-dhZ)=t\,dZ+dt\,h\,dZ .
$$
On the first entry nothing moves. At $t=0$ this is the projection followed by the section, at $t=1$ the identity. Evaluating $F^{-1}$ with the $dt$ coefficient retained differentiates all its nonlinear terms. Thus the homotopy also acts on a prescribed product of labelled sources, with its collision counterterms.

For the linear operator map put $s=dD_0$, $p=dT_0$, and write $F_1$ for the tangent of (2), with its two outputs included in the original space. Then
$$
\begin{aligned}
 F_1&=\iota p+dh+hs=1+\iota(p-\pi)+h(s-M),\\
 j&=F_1^{-1}\iota,\qquad H=F_1^{-1} h F_1=F_1^{-1}h .
\end{aligned}
$$
The last equality uses $h\iota=h^2=0$ and $hdh=h$. By conjugating the direct sum,
$$
 pj=1,\quad sj=j\,d(D_{\rm ret})_0,\quad
 1-jp=sH+Hs,\qquad H^2=Hj=pH=0 .
$$
For a nonclosed input $\mathcal O$, the exact identity is
$$
 \mathcal O=j(p\mathcal O)+s(H\mathcal O)+H(s\mathcal O).
$$
For a closed input the last term vanishes. At one loop write superscripts in parentheses for coefficients of $\hbar$. With the entire classical background in $F_1^{(0)}$, ordinary inversion gives
$$
\begin{aligned}
 j^{(0)}&=(F_1^{(0)})^{-1}\iota,& H^{(0)}&=(F_1^{(0)})^{-1}h,\\
 j^{(1)}&=-\big(j^{(0)}p^{(1)}+H^{(0)}s^{(1)}\big)j^{(0)},&
 H^{(1)}&=-\big(j^{(0)}p^{(1)}+H^{(0)}s^{(1)}\big)H^{(0)} .
\end{aligned}
$$
These identities also apply at fixed $L>0$ on the effective functionals with smooth contractions, taking the logarithm of $p_L$ on exponentials in (2) and the scale master field for $D$. All formulas are connected or derivatives of connected expressions. No negative power of $\hbar$ occurs in the inverse or homotopy. The operations here stop at the full retained Dolbeault complex. Retraction to bottom jets is a separate point operation.

## 3. Check including positive-loop vertices

Use zero momentum in the chiral block. Let $v=F$, $z=(1-\Pi)\bar F$, $u=h v$ and $w=h z$ on linear functions. Then $du=v,\ dw=z$, $u,w$ are odd and $v,z$ even. In this subspace the only Wick line is $A(v,z)=-1/3$. Its differential is
$$
 [d,-\tfrac13\partial_v\partial_z]
   =\tfrac13(\partial_u\partial_z+\partial_w\partial_v).
$$
For a scalar test parameter $b$ use the even interaction
$$
 I=b(v^2/2+2z^2+v z^2+3z)+\hbar b(v^2+vz).
$$
Both $dI$ and its BV self-pairing vanish. The resulting differential on the polynomial algebra is
$$
 s=d+\tfrac13\big((\partial_z I)\partial_u+(\partial_v I)\partial_w\big)
       +\tfrac{\hbar}3(\partial_u\partial_z+\partial_w\partial_v).
$$
Compute $p$ independently by substituting $v^i z^j\mapsto\delta_{ij} i!(-\hbar/3)^i$ in the numerator and denominator in the split formula. Here $i,j$ count powers. Monomials with odd variables have zero expectation. For example $[b]p(v)=-1$ at tree level. The [script](fibre.py) checks both inverse identities, both chain identities, the homotopy and its side conditions on all 61 monomials through field degree five and interaction order three, including all loop powers there. This finite algebra tests the signs of the contraction. The local heat limit is the argument in [§3](README.md#3-local-output-including-overlapping-subtractions).
