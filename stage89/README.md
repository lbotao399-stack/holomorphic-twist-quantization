# The additional heat cuts for arbitrary superpotentials

[Surviving paths](DEGREE.md) · [Triangle integrals](TRIANGLE.md) · [Physical Ward test](WARD.md) · [Ordered evaluator](operators.py) · [Checks](check.log)

## 1. Which terms to add

Use [the Stage 88 completed letters and gauge path](../stage88/README.md#1-input-and-normalization). Restore arbitrary independent invariant superpotentials $W(\phi),\bar W(\bar\phi)$ starting in degree two, as formal interactions, with the canonical kinetic term. There is no upper bound on the valence. Use the Stage 23 component signs in [Stage 45](../stage45/CUBIC.md#1-polarization). In particular the unbarred terms are $F^I W_I+W_{IJ}\psi_+^I\psi_-^J$, with subscripts on $W$ denoting derivatives in the indicated field directions. Superscripts on $\bar W$ denote derivatives with respect to the dual fields.

The scalar letters project to $\phi=0,\bar\phi=\gamma$. In the equations below $Y_{IJK}=W_{IJK}(0)$ and the barred derivatives are at $\gamma$. The tree solution on the eliminated auxiliary field is $F^I=-\bar W^I/3$. On the right of the map $\Psi$ means the retained $i\sqrt2\,\beta$.

For the integrated generator in units $1/(16\pi^2)$, **add** the following rows to [Stage 88 (1)](../stage88/README.md#2-three-terms), or to its [ordered version](../stage88/ORDER.md). The forward correction is the negative of the combined generator. For an independently prescribed physical lift, finite action and operator changes use [the full composite formula](../stage85/LOOP.md#2-one-evaluation-on-the-lifted-input). The split and point contributions on these completed sources vanish as in [Stage 88](../stage88/CUTS.md#1-open-at-the-two-differentiated-slots). In the split calculation use [Stage 42](../stage42/split/README.md) with $W$ excluded by charge and the $\bar W$ auxiliary contact included. In the gauge calculation this charge exclusion would be incorrect.

Take the two selected incoming slots in the order shown. For `Z` use each unordered pair once, for `cY` use both orders of a scalar pair. All other rows have distinguished slots. Each pair includes a scalar, which is even. Insert the indicated output in order and leave spectators in their original positions. The odd output in `DY` occupies the original spinor position. No matrix product on the same site is commuted.

For a triangle, let $p,k$ be the two-component symbols of $\partial_{+\dot\alpha}$ acting on the first and second outgoing factors, respectively, and use $q,p+k-q$ on the incoming slots. Write $J(q)$ for the full polynomial supplied by the incoming derivatives, with the second symbol already substituted. For the bubble `Z` use just $p$ on the output and $q,p-q$ on the inputs. In particular, the derivative on $\bar W^{IK}(\gamma)$ acts on **all** of that factor.

| Code | Incoming slots | Output tensor, with momentum indicated | Polynomial multiplier |
|---|---|---|---|
| `Z` | $\gamma_I,\gamma_J$ | $-Y_{IJL}\bar W^L(p)/3$ | $\frac12\int_0^1J(up)\,du$ |
| `DY` | $\Psi^I,\gamma_J$ | $\bar W^{IK}(p) Y_{KJL}\Psi^L(k)/3$ | $\mathcal L_0 J/2$ |
| `bY` | $\mathfrak f^A,\gamma_J$ | $-g\kappa^{AB}(\rho_B\Psi)^K(p)Y_{KJL}\Psi^L(k)/3$ | $i\mathcal L_0 J/2$ |
| `cY` | $\gamma_I,\gamma_J$ | $g(\rho_A)^K{}_I\mathfrak c^A(p)Y_{KJL}\Psi^L(k)/3$ | $i\sqrt2(\mathcal L_1-\mathcal L_0)J/4$ |
| `V0` | $V^A_{+\dot0},\gamma_J$ | same as `bY` | $\frac23\int_\Delta \partial_{q_{\dot1}}J$ |
| `V1` | $V^A_{+\dot1},\gamma_J$ | same as `bY` | $-\frac23\int_\Delta \partial_{q_{\dot0}}J$ |

The last two entries act on a connection in an ordered derivative. Include the coupling and generator of **that derivative** too. The connection in the linear curl of $\mathfrak f$ is already included in `bY`. For `cY` the ghost momentum zero gives $\mathcal L_1=\mathcal L_0$, so the output ghost is differentiated. Both $\Psi$'s in `bY` must be kept in the stated order.

## 2. Elementary periods

For the three momentum shifts $s_0=0,s_1=p,s_2=p+k$ use nonnegative barycentric coordinates $\alpha_0+\alpha_1+\alpha_2=1$. Write $\Delta$ for this triangle with measure $d\alpha_1\,d\alpha_2$, of area $1/2$. In its integral evaluate $J$ or its derivative at $q=\alpha_1p+\alpha_2(p+k)$. For the face opposite $s_j$, use $x_*=(1-v)s_l+v s_m$ with $l,m$ the other indices in increasing order. Set $r_0=(1+\min(v,1-v))^{-1}$. The subtracted [triangle calculation](TRIANGLE.md) gives
$$
 \mathcal L_j J=
 \int_0^1\left[
   -J(x_*)+2\int_{r_0}^{1}
   \frac{rJ(s_j+r(x_*-s_j))-r^{-1}J(x_*)}{1-r}\,dr
 \right]dv .
$$
For example,
$$
 \mathcal L_j 1=-1-2\log(3/2),\qquad
 (\mathcal L_1-\mathcal L_0) q_{\dot\alpha}
     =(1+\log(3/2))p_{\dot\alpha}.
$$
Thus the actual terms on two undifferentiated fields include
$$
\begin{aligned}
 16\pi^2\,\pi_\infty U_1(\gamma_I\gamma_J)\big|_{W}
  &=-Y_{IJL}\bar W^L/6,\\
 16\pi^2\,\pi_\infty U_1(\Psi^I\gamma_J)\big|_{W}
  &=-\frac{1/2+\log(3/2)}3\,
         \bar W^{IK}Y_{KJL}\Psi^L .
\end{aligned}
$$
These are open tensors before any invariant contraction. The incoming $\gamma$ means the physical $\bar\phi$ slot. The operator `V0` on $J=q_{\dot1}$ has value $1/3$. On an ordered commutator at a single scalar the two vector entries together give $-2/3$ multiplying the vector row's tensor and the extra $g\rho_A$.

A consequence of [the degree proof](DEGREE.md) is that $W_{IJ}(0)$, $W_{I_1\cdots I_d}(0)$ for $d\ge4$, and repeated chiral Hessians make no independent contribution to this projected tangent. All dependence on $\bar W$ at this order is through its first and second derivatives at the full background. This does not exclude those couplings from the matching of actions, from arbitrary physical lifts, or from other loops.

## 3. Using the ordered evaluator

Run `python3 -B research.py check 89`. In [operators.py](operators.py), `operator(word)` accepts the [Stage 88 ordered input](../stage88/README.md#3-exact-coefficient-interface) and yields `channel,i,j,coefficient`. The coefficient is the polynomial multiplier in the table, with momentum components `a0,b0` for $p$, `a1,b1` for $k$. Contract the table's tensor and retain unselected tree jets. Sum the returned rows. For a connection in derivative position $h$ on site $i$, derivatives before $h$ see the sum of connection and site momenta, those after $h$ only the site. When $i\ne j$ the emitter includes the site derivatives via `d{i}_0,d{i}_1`, so retain that site's field without multiplying in the derivatives again. When $i=j$ apply the extra generator to the replaced scalar slot. For a symmetrized covariant jet average its derivative orders, or polarize every derivative of a site by its own common dotted spinor and extract the indicated coefficient. [simplex89.py](simplex89.py) also acts on a supplied polynomial directly.
