# Two direct checks of the covariant contact

[Ordinary calculation](SCALAR.md) · [Angular residue](../stage80/RESIDUE.md) · [Code](scalar.py)

## 1. Plane waves and matrix order

Set the connection to zero and take a complex null displacement $z$ so $z^2=0$. No reality assumption is used in a Taylor coefficient. For the potential endomorphism $U$ of [SCALAR](SCALAR.md), equation (2) there gives
$$
 \begin{aligned}
 a_1(x,y)&=-\int_0^1 U(y+v(x-y))\,dv,\\
 a_2(x,x+z)&=-\int_0^1 u(1-u)(\partial^2 U)(x+uz)\,du\\
 &\quad+\int_0^1dv\int_0^v du\, U(x+uz)U(x+vz).
 \end{aligned}
$$
Indeed the Laplacian acts on $U(y+v(x-y))$ with $v^2$. At the next transport the measure is $s\,ds$. Changing variables $u=1-sv$ in that term gives the weight $u(1-u)$. In the product term the nearer potential is on the left. For ordinary Taylor coefficients with the two factorials removed, the moments are
$$
 \int_0^1 u^{j+1}(1-u)\,du=\frac1{(j+2)(j+3)},\qquad
 \int_0^1dv\int_0^vdu\,u^j v^k=\frac1{(j+1)(j+k+2)}.
$$
The latter is sensitive to the order of the matrices.

For a direct check expand the continued inverse with one potential of momentum $p$. Take the loop momentum $q$ in the rightmost line. The other line has momentum $q+p$. With fraction $u$ of the total proper time $t$ on that line the shift is $q\mapsto q+up$. The insertion supplies $e^{-iq\cdot z}$, leaving $e^{iu p\cdot z}$ after the shift. All its Gaussian contractions vanish. The minus sign of the inverse expansion and the term $-t u(1-u)p^2$ in the Gaussian give the positive multiplier $u(1-u)p^2$ in the logarithmic radial integral.

With two ordered potentials of momenta $p_1,p_2$ the three momenta from left to right are
$$
 q+p_1+p_2,\qquad q+p_2,\qquad q .
$$
Their fractions are $u,v-u,1-v$. The mean is $-u p_1-v p_2$. The radial pole already occurs in the constant term in the damped external momenta, with the same positive sign as the second inverse term. The measure is $du\,dv$ on $0<u<v<1$. This reproduces the ordered product, including the absence of an additional factorial. More potential vertices cannot contribute at this derivative polarization.

## 2. Noncommuting constant connections

Use constant matrices $\mathcal A_\mu,U$ without imposing identities among products. In the expansion at large $|k|$, with $n_\mu=\bar k_\mu/|k|$, write the inverse coefficient at degree $-2-j$ as $i^j R_j(n)$. Multiplication by the original Hessian
$$
 |k|^2-2i\mathcal A^\mu \bar k_\mu+U-\mathcal A_\mu\mathcal A^\mu
$$
gives
$$
 R_{-1}=0,\quad R_0=1,\qquad
 R_j=2\mathcal A^\mu n_\mu R_{j-1}
       +(U-\mathcal A_\mu\mathcal A^\mu)R_{j-2}\quad (j\ge1).
$$
At order $l$ of $e^{-i\bar k\cdot z}$ the marking $-\hat k^2$ selects $j=l+4$. Thus $(-i)^l i^{l+4}=1$. In units $1/(16\pi^2)$ the angular rule on $2r$ physical momentum factors is the sum over metric pairings with coefficient
$$
 \left.\frac{-(d-4)}{\epsilon\,d(d+2)\cdots(d+2r)}\right|_{d=4-2\epsilon,\ \epsilon\to0}
 =\frac{2}{4\cdot6\cdots(4+2r)} .
$$
Odd moments vanish. The code compares this open matrix to the heat recurrence before multiplying on the right by the common $e^{-z^\mu\mathcal A_\mu}$. It checks 210 Taylor multi-indices in four independent physical components and the null polarization through degree six. The numerical matrices are noncommuting test inputs in the ambient matrix algebra. The calculation above places no rank condition on the gauge representation.

At zero connection with constant scalar $M^2$ one can instead apply the same angular rule to $(\bar k^2)^j$. Writing $(a)_j=a(a+1)\cdots(a+j-1)$ with $(a)_0=1$, the moment of $-\hat k^2(\bar k^2)^j$ on the unit sphere is
$$
 -\frac{(d-4)(2)_j}{2(d/2)_{j+1}} .
$$
Its coefficient of $\epsilon$ is $1/(j+2)$. The sign of the $j$ Laplacians cancels the sign of the inverse term at mass order $j+2$. This is precisely the last line of [SCALAR](SCALAR.md#4-diagonal-and-mass-checks).
