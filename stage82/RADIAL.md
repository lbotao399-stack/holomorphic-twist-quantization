# Evaluate a cut or a mixed ring without a proper-time sector sum

[Implementation](radial.py) · [Physical components and shifted integrals](moments.py) · [Gauge cut](CUT.md) · [Acyclic projection](PUSH.md)

## 1. Exact short-distance coefficient

Use the momentum measure $d^4q/(2\pi)^4$ of the physical theory. At fixed coupling and field degree expand the two background inverses as ordered matrix products, or compute their symbols by
$$
 (a\# b)(x,q)=
 \sum_{\substack{\alpha\\\text{multi-indices of derivatives}}}
 \frac{(-i)^{|\alpha|}}{\alpha!}
 (\partial_q^\alpha a)(x,q)(\partial_x^\alpha b)(x,q).
$$
This is the expansion of $a(x,q-i\partial_x)b(x,q)$ after removing the plane wave on the left. Equivalently route the background momenta as shifts of $q$. Expand derivatives of the **entire** operator and of the action in the same variables. Matrix products keep the order of the vertices.

Use the Taylor coefficients in external momenta of the local output. Each monomial of the numerator, including factors of $i$ from derivatives, gives an integral of the form
$$
 \int\frac{d^4q}{(2\pi)^4}\,
 \varepsilon^b N_j(q)
 \prod_{\substack{e\\\mathrm{lines}}}
 \frac{\exp(-a_e\varepsilon(q+p_e)^2)}
      {((q+p_e)^2)^{d_e}} .                                             \tag{1}
$$
Here $N_j$ has homogeneous degree $j$ in $q$ only. The shift $p_e$ can vanish. $d_e$ counts denominator powers, $b$ explicit powers of $\varepsilon$ and $a_e$ short heat profiles. For example the ordinary integrated heat factor has $d_e=1$ and the additional $\ell$ of $B_t$ gives the sum with $(d_e,b)=(2,0),(1,1)$ at its lower endpoint. Count the numerator of $G_t\dot G_t$ in both. $-R_t(\varepsilon)$ has an extra $\varepsilon$. Keep the rate-zero partner of $K_\varepsilon-K$ or $A_\varepsilon-A$. The entire cycle still has positive rate.

Why only the lower endpoint? At fixed $L$ insert a smooth momentum cutoff away from infinity first. On bounded loop momenta the original heat interval is smooth with all external derivatives. Each mixed difference or gauge cut difference tends to zero there, as do the explicit short-boundary terms. In the large-momentum region a term containing the upper profile is rapidly decreasing and still has the short difference or the explicit short factor. Its Taylor coefficients tend to zero by domination. Thus only the lower endpoint contributes to the finite coefficient there. For a pure short heat ring or the undifferenced single $\widetilde K_\varepsilon$ tadpole there is no integrated upper endpoint. Treat such polynomial Gaussian integrals on all momenta.

Put $z=\sqrt\varepsilon$, change integration variable to $q/z$ and extract Taylor order
$$
 k=4+j-2b-2\sum_{\substack{e\\\mathrm{lines}}}d_e
$$
in the shifted factors with momenta $q+zp_e$. Negative $k$ gives zero. With $r=q^2$ in the scaled variables, average directions on the unit three-sphere. Odd powers vanish. For even component powers $2n_\mu$ write $n$ for their total half-degree. The angular factor is
$$
 \frac{\prod_{\substack{\mu\\\mathrm{four\ orthonormal\ axes}}}(2n_\mu-1)!!}
      {2^n(n+1)!}
$$
by division of the Cartesian and radial Gaussian moments. The radial measure is $r\,dr/(16\pi^2)$. At order $k$, the radial power including the measure is $r^{b+h-1}$ where $h$ counts factors of the shifted exponent from Taylor expansion. Indeed replacing a denominator by its Taylor coefficient of order $l$ lowers radial homogeneity in $|q|$ by $l$. Each of the $h$ heat factors adds two to that count after the same Taylor weight. With $a$ the total positive heat rate, the remaining integral in units $1/(16\pi^2)$ is
$$
 \int_0^\infty r^{b+h-1}e^{-a r}dr
 =\frac{(b+h-1)!}{a^{b+h}}\quad(b+h>0).
$$
For $b+h=0$ the coefficients across rates sum to zero by the short difference. The integral of $(e^{-a r}-e^{-a' r})/r$ is $\log(a'/a)$, obtained by integrating the derivative in $a$. Group those terms before integration. There is no infrared continuation of an isolated logarithm.

For precision about the high-momentum restriction, after scaling its excluded ball has radius proportional to $z$. At the selected order the grouped integrand is integrable there by the preceding cancellation. At other orders a lower-limit term could contribute a constant only from the part of the unscaled integrand independent of $\varepsilon$ at fixed momentum. For the mixed or gauge differences this part vanishes identically. Equivalently a Taylor degree $l$ has radial power in $|q|$ equal to $k-l-1+2b+2h$. If $b+h=0$ the grouped exponentials give two additional powers at zero. After multiplication by $z^{l-k}$ the excluded lower-bound corrections start at $z^2$, with possible higher positive powers times logarithms. A pure polynomial heat integral is evaluated without that restriction. This proves the extraction rule. The finite number of needed derivative orders at a fixed word follows from $k$ for each numerator monomial. It applies to polynomial higher derivatives treated as insertions.

## 2. A mixed physical contact

Take only the invariant antichiral potential in the split chiral block. Insert $\mathcal O=F^I\bar\psi^{\ddagger\dot- J}$ in the [Stage 23 variables](../stage81/DRESS.md). Leave the indices open or pair with a test in the dual tensor representation. Write $p$ for the momentum carried by the output $\partial^I\partial^J\bar W(\gamma)$, and use the ordered Fourier components $q_1,\ldots,q_4$ of the matrix script. The relevant entries are
$$
 A_\varepsilon(F^I,\bar F_K)=-\tfrac13\delta^I_K e^{-\varepsilon(p-q)^2},\qquad
 P_H(\bar\psi^{\ddagger\dot- J},\bar\phi_N)
 =\tfrac1{\sqrt2}\delta^J_N(q_1+i q_4)\int_\varepsilon^L e^{-\ell q^2}d\ell .
$$
Both slots are even. They can end on the same $\bar F_K\partial^K\bar W$ vertex. If they end on different vertices the graph is a tree. No two potential vertices pair. Thus this cycle is the entire loop coefficient for the indicated interaction. The lower retained dressing has the first heat profile replaced by one. With the short profile $H(q)=e^{-\varepsilon q^2}$, its subtraction is essential to the formula even though this routing makes the subtracted vector tadpole odd. The vector integral is
$$
\begin{aligned}
 &\int\frac{d^4q}{(2\pi)^4}(H(p-q)-1)\frac{H(q)}{q^2}\,q_\mu\\
 &\qquad=\frac{p_\mu}{16\pi^2}\int_\varepsilon^\infty
    \frac{\varepsilon\,d\ell}{(\varepsilon+\ell)^3}
         e^{-\varepsilon\ell p^2/(\varepsilon+\ell)}
 =\frac{p_\mu}{16\pi^2\varepsilon}\int_{1/2}^1(1-u)e^{-u\varepsilon p^2}\,du .
\end{aligned}
$$
Here the upper profile has been removed for the finite coefficient. The pole multiplier is $1/8$, and $\int_{1/2}^1u(1-u)\,du=1/12$. Therefore in the minimal prescription
$$
 \boxed{\displaystyle
 \mathcal O_H^{(1)}(p)=\frac{p^2(p_1+i p_4)}{36\sqrt2\,16\pi^2}
             \big(\partial^I\partial^J\bar W(\gamma)\big)(p).}
$$
The tree term is $-\partial^I\bar W(\gamma)\,\pi\bar\psi^{\ddagger\dot- J}/3$. The script checks both choices of loop origin. For $j$ derivatives in one complex null direction with symbol $q_1+i q_2$, the integral with that symbol to power $j$ in place of $q_\mu$ has finite coefficient
$$
 -\frac{p^2(p_1+i p_2)^j}{16\pi^2}
 \left(\frac{1}{2^{j+1}(j+1)}-\frac{1}{2^{j+2}(j+2)}\right).
$$
The Gaussian mean contributes $(1-u)^j$ and every trace of two differentiated momenta is zero. For a derivative with position-space symbol $i(q_1+i q_2)$ multiply by $i^j$.

## 3. Two other tests

For $\mathcal O=F^I F^J$ against a test vertex $\bar F_K\bar F_L C^{KL}(\gamma)/2$ with symmetric $C$, retain its first power. The two assignments cancel $1/2$. There are no retained edges between these slots. The pure contact cycle gives
$$
 \frac{1}{9\,16\pi^2}\operatorname{FP}
        \frac{e^{-\varepsilon p^2/2}}{4\varepsilon^2} C^{IJ}(p)
 =\frac{(p^2)^2}{288\,16\pi^2}C^{IJ}(p).
$$
This calculation also applies with a finite loop-labelled vertex, shifting the total loop degree by that label.

For the [physical gauge change](../stage45/CUBIC.md#2-inner-graph-and-its-local-part) of $(M\psi^{\ddagger-}_1)\bar\phi_2$ against $W_{123}$ the short-boundary term is $\operatorname{FP}\int\varepsilon H(q)H(p-q)=-p^2/8$ in the same loop units. The other contribution is the finite part of $-(H(p-q)-1)(H(q)/q^2+\varepsilon H(q))$ integrated in $q$, giving $3p^2/8+p^2/8$. Their sum is $3p^2/8$ on $\psi_+^3$. For $\bar\phi^2$ against $W$ the two equal slots give $2(1-t)\operatorname{FP}\int\varepsilon H(p-q)H(q)/q^2=1-t$. The integrated generator is $1/2$ on $F W'''+W''''\psi_+\psi_-$, before the minus sign of the transport.
