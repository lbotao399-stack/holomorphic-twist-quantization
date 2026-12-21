# Moving a projected interaction between the charge and the source

[Density ideal](RELATIONS.md) · [Periods](../stage42/eft/PERIOD.md) · [Loop operator](flow.py) · [Checks](source.py)

## 1. From the two spinors to one gauge variation

In the [retained coordinates](../stage43/EXTENSIONS.md#2-antichiral-field-strength) write $w_{\dot a}{}^A=-\partial_{+\dot a}\mathfrak c^A/2$ and use the tree gauge differential $s_g$,
$$
 s_g\gamma_I=ig\mathfrak c^A\gamma_J(t_A)^J{}_I,\qquad
 s_g\mathfrak c^A=\tfrac g2 C^A{}_{BC}\mathfrak c^B\mathfrak c^C .
$$
Use the graded Leibniz rule and commute $s_g$ with both holomorphic derivatives. Once the homogeneous gauge rotations are removed the two inhomogeneous terms are
$$
 \begin{aligned}
 s_g\!\left(\tfrac i2\partial_{+\dot a}\gamma_I\right)
     -ig\mathfrak c^A\tfrac i2(\partial_{+\dot a}\gamma_J)(t_A)^J{}_I
 &=g\gamma_J(t_A)^J{}_I w_{\dot a}{}^A,\\
 s_g\!\left(\tfrac14\partial_{+\dot a}\partial_{+\dot b}\mathfrak c^A\right)
     -\tfrac g4 C^A{}_{BC}\mathfrak c^B
                      \partial_{+\dot a}\partial_{+\dot b}\mathfrak c^C
 &=g C^A{}_{BC}w_{\dot a}{}^B w_{\dot b}{}^C.
 \end{aligned}
$$
In an even invariant density $P$ belonging to [the ideal](RELATIONS.md#1-the-exact-ideal), replace one generator in each summand by the corresponding argument of $s_g$. Include the sign of the preceding odd factors. Choose invariant coefficient tensors by averaging over the compact gauge group. The homogeneous terms cancel by invariance and the untouched factors transform homogeneously. The resulting odd density $G$ satisfies
$$
 P=s_gG.
$$
This also holds for the assembled superfields with the exterior spacetime differential integrated out. Both densities have only $\gamma$ and differentiated $\mathfrak c$ slots. All brackets among them and the other field-only potentials vanish.

## 2. Compute the finite change on point operators

Let $t$ be an even coefficient and $dt$ its odd differential. Couple $tP+dt\,G$, with $dt$ on the left, and use $d_t=dt\,\partial_t$. The extra master terms are $dt P-dt\,s_gG=0$. In the [retained BMHV calculation](../stage42/eft/REDUCTION.md#2-why-opening-gives-exactly-one-spoke-per-vertex), derivatives at $G$ contribute equally to the available degree and to the number of unpaired holomorphic momenta. There is no fluctuation pairing between two such derivatives. In a connected bulk loop with a potential vertex one has $e\le v-1$ since only the other vertices can emit lines, at most one each. This excludes that loop. The gauge triangle is unchanged and its symmetric trace must vanish.

Write $Q$ for the undeformed matched charge, including any other potentials, and $D_P$ for the change per unit $t$. The rooted graph has at most one potential. At loop $n$ it uses $n+1$ inputs and $n$ ordinary gauge vertices if a potential is present. The resulting extended differential on words is
$$
 d_t+Q(t)+dt\,R,\qquad Q(t)=Q+t D_P.
$$
For the loop coefficient $R_n$ use [the derivative slot rule](../stage43/EXTENSIONS.md#3-all-degrees-in-the-kinetic-function) on $dt\,G$. Cross the left Euler derivative over $dt$ when applicable. At the end move the surviving $dt$ to the left and remove it. In [flow.py](flow.py) a constant odd letter of colour $-1$ implements $dt$. It has no gauge action or contractions. Terms that differentiate it are discarded.

If a summand of $G$ has $k$ slots and $d$ derivatives, $R_n$ replaces $n+1$ slots of type $\mathfrak b,\beta$ by $k-1$ slots of type $\mathfrak c,\gamma$ with $2n+d$ extra derivatives. Indeed every spoke from the source on an ordinary vertex must enter a receiving slot, since that vertex emits its only outgoing line along the rail to the centre. Every free tip is a receiving slot. The root consumes a slot of $G$ directly. The same statements hold for $D_P$ with the length and derivative count of $P$. Composing these maps uses disjoint input sets, so $[D_P,R]=0$ by graded symmetry. In particular this argument applies if the displaced source has spectators. Squaring the extended differential gives
$$
 0=dt\left(D_P-[Q(t),R]\right),\qquad
 Q(t)=e^{-tR}Qe^{tR},\qquad Q e^{tR}= e^{tR}Q(t).
$$
The Ward identity used here is the sourced identity including lower insertions. The square in the retained words follows from that identity and injectivity of their zero-form inclusion. Equivalently apply the [gauge comparison with a parameter differential](../stage45/README.md) to the interaction family. No division by the gauge coupling is used.

If the input has $m$ letters of type $\mathfrak b,\beta$, then for loop order $n$
$$
 [\hbar^n]e^{tR}=
 \delta_{n0}\,\mathrm{id}
 +\sum_{\substack{1\le j\le m-n\\\text{generator insertions}}}
 \frac{t^j}{j!}
 \sum_{\substack{n_1+\cdots+n_j=n,\ n_i\ge0\\\text{ordered loop partitions}}}
 R_{n_1}\cdots R_{n_j}.
$$
Each insertion consumes $1+n_i$ letters of the two specified types and returns none. This proves termination. The map from $t$-words to zero-parameter words is $e^{tR}$. The inverse uses $-t$. For the physical representative compose with [the old inclusion and projection](../stage43/OPERATORS.md#3-which-composite-represents-a-holomorphic-word) and transport the physical action and sources to the requested endpoint. For example, when $\Pi_{\rm comp,\hbar}$ maps to the old physical complex and $T$ transports that complex to the new one, the composed representative is $T\Pi_{\rm comp,\hbar}e^{tR}$. The tree letters use $\widetilde f_{++}=-4\mathfrak b$, $\widetilde\psi_+=i\sqrt2\beta$. The loop factor $(32\pi^2)^{-n}$ is omitted in the code. For a fixed physical subtraction apply the [comparison of the regulated insertions](../stage43/SOURCES.md#3-what-to-insert-in-bmhv) at both endpoints. Products with coincident sources require the [higher contacts](../stage43/CONTACTS.md).

## 3. All derivative distributions for a charged pair

Take charges $+1,-1$ for $U(1)$. In the subscripts of a field let $(p,q)$ following its label indicate $p$ applications of $\partial_{+\dot+}$ and $q$ of $\partial_{+\dot-}$, without factorials. Then
$$
 \begin{aligned}
 G&=\tfrac12\gamma_2
 \big(\gamma_{1,1,0}\mathfrak c_{0,1}
              -\gamma_{1,0,1}\mathfrak c_{1,0}\big),\\
 P&=s_gG=ig\,\gamma_1\gamma_2\mathfrak c_{1,0}\mathfrak c_{0,1}.
 \end{aligned}
$$
Thus $2ig\,t=\bar\tau$ for [the kinetic function](../stage43/EXTENSIONS.md#4-exact-physical-coefficient-at-every-order). This is a change within the formal coupling ring when $\bar\tau$ is divisible by $g$.

In $R_n(\mathfrak b^{n+1})$ only the differentiated ghost can be the root. The two scalar arms have lengths $a,b$ with $a+b=n$. Use the [current fractions](../stage42/eft/PERIOD.md#1-the-variables) and take $\beta_{i0}=1$ on an empty arm. For outgoing scalar momenta $p_1,p_2$,
$$
 y_{AB}^{\rm red}=\beta_{10}p_1+\beta_{20}p_2,\qquad
 q_{t_0}=\alpha_0 y_{AB}^{\rm red},\qquad
 q_{u_{11}}=-a_1 y_{AB}^{\rm red}+\beta_{10}p_1 .
$$
Here $a_1$ is the sum of first-arm spoke fractions, zero if empty, in which case the last momentum is $p_1$. The central Euler derivative brings two minus signs, one from $dt$ and one from the differentiated input. The antisymmetric multiplier is
$$
 q_{u_{11},+\dot a} q_{t_0,+}{}^{\dot a}
 =\alpha_0\beta_{10}\beta_{20}\,p_{1,+\dot a}p_{2,+}{}^{\dot a}.
$$
Arm one gives $-ig$ per step and its determinant is $-\beta_{20} p_{1,+\dot a}p_{2,+}{}^{\dot a}$. Arm two gives $ig$ and $\beta_{10}p_{1,+\dot a}p_{2,+}{}^{\dot a}$. Hence the extra fraction monomial is $\alpha_0\beta_{10}^{b+1}\beta_{20}^{a+1}$. Include also $\alpha_0$ in the central measure. By [the ordered integration](../stage42/eft/PERIOD.md#4-exact-derivatives-of-every-order), after removing the momentum determinant to power $n+1$ and $(ig)^n/(32\pi^2)^n$, the answer per length is
$$
 \frac{(n+1)!}{2}\,\frac{2}{(n+2)!}
 \frac{(b+1)!}{a!(n+1)!}\frac{(a+1)!}{b!(n+1)!}.
$$
Here $(n+1)!$ counts the root and ordered spoke assignments. The length sum of $(a+1)(b+1)$ is $\binom{n+3}{3}$ by the coefficient of $x^n$ in $(1-x)^{-4}$. Expanding the determinant now gives the whole output
$$
 \boxed{\displaystyle
 R_n(\mathfrak b^{n+1})=
 \frac{(ig)^n}{(32\pi^2)^n}
 \frac{n+3}{6n!(n+1)!}
 \sum_{\substack{0\le j\le n+1\\\text{dotted derivative distributions}}}
 (-1)^j\binom{n+1}{j}
 \gamma_{1,n+1-j,j}\gamma_{2,j,n+1-j}.}
$$
At $n=0$ the coefficient is $1/2$. Integration by parts of $G$ in the left ghost derivative gives the same two terms.

## 4. The three contributions to the change of the charge

Keep $\mathfrak c_{0,1}\gamma_{1,n+1,0}\gamma_{2,0,n}$ in $[\hbar^n][Q,R]\mathfrak b^{n+1}$ with gauge vertices only in $Q$. Remove $(ig)^{n+1}/(32\pi^2)^n$.

* In $Q_0 R_n$ the second scalar must supply the ghost. Its $n+1$ possible positions and negative charge give $-(n+3)/(6(n!)^2)$.
* In $Q_j R_{n-j}$ for $j>0$ all remaining $\mathfrak b$ letters must be consumed. There are $j$ of them. The other input is a scalar. Each of the two output momenta of the fan carries at least $j$ derivatives, one from each determinant. Thus $j=1$. The untouched scalar has $n$ derivatives and must be the second scalar. For the differentiated first scalar the [two-spoke coefficient](../stage42/eft/COEFFICIENTS.md#2-slot-algorithm) of $\mathfrak c_{0,1}\gamma_{1,n+1,0}$ in $Q_1(\mathfrak b\gamma_{1,n,0})$ is
$$
 \int_0^1 d\alpha\int_0^\alpha d\beta\,\beta^n=\frac1{(n+1)(n+2)}.
$$
Indeed the ghost comes entirely from the determinant and the fraction on the first scalar is the smaller of the two ordered fan fractions. Choosing the one remaining $\mathfrak b$ gives
$$
 (n+1)\frac{n+2}{6(n-1)!n!}\frac1{(n+1)(n+2)}=\frac{n}{6(n!)^2}
$$
for $n\ge1$, zero for $n=0$.
* In $R_{n-j}Q_j$ the spectator scalar from $Q_j$ has exactly $j$ derivatives, hence is the second scalar with $j=n$. The fan volume is $1/(j!(j+1)!)$ before $(j+1)!$ assignments. The oriented matter chain at charge $-1$ gives $-1/(n!)^2$ for $\beta^2_{n,0}\gamma_{2,0,n}$, where the superscript $2$ labels the second multiplet. On $\beta^2$ the central coefficient of $\mathfrak c_{0,1}\gamma_{1,1,0}$ from $R_0$ is $-1/2$. All $n$ derivatives hit the scalar. The reversed composition enters with a minus sign.

The sum is
$$
 \frac{n-(n+3)-3}{6(n!)^2}=-\frac1{(n!)^2}.
$$
For $n=5$, [direct enumeration](full.log) gives $1/17280-1/10800-1/28800=-1/14400$. This reproduces the direct kinetic vertex at every loop. On $\widetilde f_{++}^{\,n+1}$ the coefficient linear in $t$ of the corresponding physical output with $\bar\lambda_{\dot-}$ is $2(-4)^{n+1}(ig)^{n+1}/((32\pi^2)^n(n!)^2)$.

## 5. A nonabelian check

With $C_{ABC}$ lowered by the invariant metric on $SU(2)$ use
$$
 G=C_{ABC}
 (\partial_{+\dot a}\partial_{+\dot b}\mathfrak c^A)
 (\partial_+{}^{\dot a}\mathfrak c^B)
 (\partial_+{}^{\dot b}\mathfrak c^C).
$$
Only the cross term in the second derivative of the ghost bracket survives,
$$
 P=g C_{ABC}C^A{}_{DE}
 (\partial_{+\dot a}\mathfrak c^D)(\partial_{+\dot b}\mathfrak c^E)
 (\partial_+{}^{\dot a}\mathfrak c^B)(\partial_+{}^{\dot b}\mathfrak c^C).
$$
With $C_{012}=1$ in the ordered orthonormal test basis, the three sorted monomials each have coefficient $-12g$. On $(\partial_{+\dot+}\mathfrak b_0)(\partial_{+\dot-}\mathfrak b_1)\mathfrak b_2\mathfrak b_1$ the three-loop contribution to $R$ has 19 terms, and [the two calculations](source.py) of the change agree on all 590 terms. The direct calculation uses $P$ alone. The commutator calculation uses $G$ and the ordinary gauge vertices.
