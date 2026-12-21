# One heat triangle and its three possible faces

[Coefficient table](README.md#1-which-terms-to-add) · [Power count](DEGREE.md) · [Signed multiplication](table.py) · [Integration](simplex89.py)

## 1. The numerator before Gaussian integration

Let $q=(x,y)$ denote the two plus symbols. The three line shifts are $s_0=0,s_1=p,s_2=p+k$ as in [the table](README.md#2-elementary-periods). With $l,m$ the minus loop symbols, set
$$
 h_j=m(x-s_{j,\dot0})-l(y-s_{j,\dot1}).
$$
For each $j$ consider the following assignments of numerator to a placement of marks. Put $-h_j$ at every single `R` on $i\ne j$, and $h_i$ at every `K` on $j$ with `B` on $i\ne j$. Use the ordinary propagator `P` elsewhere. All other entries are zero. Call the result the $j$th column. Its integral on a jet polynomial $J(q)$ is $\mathcal L_jJ$ below.

For the signed products in [Stage 88](../stage88/CUTS.md#2-a-finite-termination-argument-at-arbitrary-coupling-degree) count `Y` as an odd background. Multiply the matrices of [the degree calculation](DEGREE.md) and retain the highest transverse degree. After integrating the gauge parameter, `DY` gives half the zeroth column. Explicitly in path order,
$$
 \begin{array}{c|rrrr}
 &\mathrm{PPR}&\mathrm{PRP}&\mathrm{KBP}&\mathrm{KPB}\\\hline
 \Psi,\gamma&-h_0/2&-h_0/2&h_1/2&h_2/2 .
 \end{array}
$$
The `bY` products give $i$ times this row. The `cY` products give $i\sqrt2/4$ times the first column minus the zeroth column, with the same prefactor on both. For an active $V_{+\dot0}$ or $V_{+\dot1}$, respectively, each of the three `R` placements has $-2l/3$ or $-2m/3$ and the double marks vanish. These are the 21 triangle numerators in one orientation. Reversing the path sends $q\mapsto p+k-q$, interchanges $p,k$, reverses the line list, and negates the top minus symbols. The code checks all 42 rows. For the bubble `Z` each short boundary gives $1/2$ and the half intervals join to give the full $u$ integral.

The signs of the open tensors follow from the incoming, outgoing, background order of a vertex. With a vector first, a dual fluctuation second and $\Psi$ last, trace invariance gives $\operatorname{tr}([V,R]\Psi)=-\operatorname{tr}(R[V,\Psi])$. This is the minus in the `bY` and vector tensors. With matter first, its dual second and $\mathfrak c$ last, the component tensor stripped of its graded sign is $\operatorname{tr}([\phi,R]\mathfrak c)=\operatorname{tr}(R[\mathfrak c,\phi])$. This gives the positive `cY` orientation. In both cases the other vertex uses the symmetric $Y$ and leaves $\Psi/3$ in the last slot. One may check the factor on `DY` with three distinct flavours of $Y$ since polarization fixes the two edges separately. A second orientation of a graph already counted in an unordered pair would undo the $1/2$ of the Hessian twice.

## 2. Mean and one fluctuation

Use $T$ for the sum of the three heat times. For one minus symbol, the only surviving contraction is its covariance with a plus symbol. Thus at Gaussian mean $\bar q$ replace
$$
 \begin{aligned}
 h_j J &\longmapsto
 T^{-1}\left(2J+(\bar q-s_j)\cdot\partial_q J\right)(\bar q),\\
 lJ&\longmapsto -T^{-1}\partial_yJ(\bar q),\qquad
 mJ\longmapsto T^{-1}\partial_xJ(\bar q).
 \end{aligned}
$$
Write $F_j(q)=2J(q)+(q-s_j)\cdot\partial_qJ(q)$. Normalize the positive heat times by $T$, writing them as fractions $\alpha_i$. At a short time $\varepsilon$ on line $j$ the other two are at least $\varepsilon$, so $\alpha_j$ is smallest. Call that region $\Delta_j$. The Jacobian for the other two times is $\varepsilon^2/\alpha_j^3$ and $T^{-3}=\alpha_j^3/\varepsilon^3$. Thus the `R` terms give ordinary measure on their regions. The mean is $\bar q=\alpha_1p+\alpha_2(p+k)$.

For `K` on $j$ and `B` on $i$, positive cut time instead gives weight $\alpha_i/\alpha_j$. At zero cut time keep the same other times. The total time changes to $(1-\alpha_j)T$, the mean to $x_*=(\bar q-\alpha_j s_j)/(1-\alpha_j)$, and the weight acquires $(1-\alpha_j)^{-3}$. The zero-time term is subtracted. At $\alpha_j=0$ the two evaluations agree. The numerator difference without the Gaussian external exponential is $O(\alpha_j)$ uniformly on this compact triangle. The change of the external exponential caused by the one short time is bounded by a constant times $\varepsilon$ for fixed real external momenta: the difference of the two minimized quadratic forms is $\varepsilon(1-\alpha_j)$ times the squared distance of the zero-time mean from the omitted shift. The integrated error is bounded by a constant times $\varepsilon(1+|\log(\varepsilon/L)|)$. The other exponential tends to one pointwise in the interior and is bounded by one. This proves the limiting subtraction at fixed upper heat time.

## 3. Combine the marked positions first

The weighted identity
$$
 \sum_{\substack{i\ne j\\\mathrm{other\ lines}}}\alpha_i F_i(\bar q)
     =2J(\bar q)-\alpha_j F_j(\bar q)
$$
follows by substituting the mean. At zero cut time the left side with argument $x_*$ gives $2(1-\alpha_j)J(x_*)$. Together with `R` on the other two lines, the $j$th column gives
$$
 \mathcal L_j J=
 -\int_\Delta F_j(\bar q)\,d^2\alpha
 +2\int_{\Delta_j}
 \frac{J(\bar q)-(1-\alpha_j)^{-2}J(x_*)}{\alpha_j}\,d^2\alpha .
$$
Use $r=1-\alpha_j$, and $v$ the fraction of the second of the two other times in their sum. The measure is $r\,dr\,dv$ and $\bar q=s_j+r(x_*-s_j)$. On the full triangle $rF_j(\bar q)=\partial_r(r^2J(\bar q))$. On $\Delta_j$, both $rv$ and $r(1-v)$ are at least $1-r$, giving the lower endpoint $r_0=(1+\min(v,1-v))^{-1}$. This proves [the face integral](README.md#2-elementary-periods). Only the boundary of the full triangle and the subtraction on one region remain.

For a term $r^n v^h$ of the polynomial in these two coordinates, integrate in $r$. The resulting multiplier on $v^h$ is
$$
 -1+2\log r_0-
 2\sum_{\substack{1\le m\le n+1\\\mathrm{geometric\ series}}}
          \frac{1-r_0^m}{m}.
$$
Fold the interval at $1/2$, expanding $v^h+(1-v)^h$ on its left half. Each inverse power of $1+v$ is integrated by expanding $v=((1+v)-1)$ in the numerator. The one logarithmic primitive on that interval is
$$
 \int_0^{1/2}v^h\log(1+v)\,dv
 =\frac{2^{-h-1}\log(3/2)
      -\int_0^{1/2} v^{h+1}(1+v)^{-1}dv}{h+1}.
$$
All coefficients are rational combinations of $1$ and $\log(3/2)$ apart from the displayed component constants. The [independent check](check.py) computes the same values by expanding the Cartesian momentum denominators and heat exponentials before angular integration.
