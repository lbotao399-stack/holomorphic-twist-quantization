# One-loop heat transport on covariant gauge and matter jets

[Why only bubbles survive](CUTS.md) · [Ordered derivatives and the curvature commutator](ORDER.md) · [Exact coefficients](jets.py) · [Checks](check.log)

## 1. Input and normalization

Use the standard to split path of [Stage 45](../stage45/GAUGE.md) in the signed [Stage 23 coordinates](../stage81/DRESS.md). Take a compact gauge group, an invariant positive metric $\kappa$ and any unitary matter representation. Here both superpotentials vanish. No irreducibility, planar limit or trace presentation of the invariant tensor is needed. The convention for the covariant derivative is $\nabla_{+\dot\alpha}=\partial_{+\dot\alpha}+gV^A_{+\dot\alpha}\rho_A$, with $\rho_A=-it_A$ on matter, the dual action on its dual and the adjoint action on the gauge letters. The Lie algebra bracket has components $f_{AB}{}^C$ and $f_{ABC}=f_{AB}{}^D\kappa_{DC}$.

The completed curvature in this heat chart and the completed spinor are
$$
\begin{aligned}
 \mathfrak f&=\lambda_-^\ddagger+\frac i2
 \left(\partial_{+\dot 0}V_{+\dot 1}-\partial_{+\dot 1}V_{+\dot 0}
              +g[V_{+\dot 0},V_{+\dot 1}]\right),\\
 \Psi&=\psi_++i\sqrt2\,\bar F^\ddagger .
\end{aligned}
$$
The dotted component order is the order of the two columns in [the component action](../stage23/manuscript_cubic.py). The dual sign and the ghost sign change when reading Paper III. For the relative input take ordered slots $X_i$ from $\mathfrak f,\partial_{+\dot\alpha}\mathfrak c,\bar\phi,\Psi$. The differentiated ghost is a representative in the combined BV complex. The physical gauge reduction for a gaugino is a separate step. For each site take a commuting dotted spinor $z_i^{\dot\alpha}$ and use
$$
 X_i(z_i)=e^{z_i^{\dot\alpha}\nabla_{+\dot\alpha}}X_i .
$$
Contract all slots by an invariant tensor in their stated order. Call this insertion $\mathcal O$. Write $\mathcal O_H^{(0)}$ for the same word on the projected bottom letters
$\mathfrak b,\partial_{+\dot\alpha}\mathfrak c,\gamma,i\sqrt2\,\beta$
with ordinary plus derivatives. The bottom value at displacement $z$ is obtained with $e^{z^{\dot\alpha}\partial_{+\dot\alpha}}$.

Use minimal local subtraction and let $U_1$ be the path integral of the order-one tangent with $dt$ extracted on the left. Write $\pi_\infty$ here for the tree projection to the retained bottom. The **forward** coefficient in the induced retained prescription for this completed input is $-\pi_\infty U_1\mathcal O$. The sign follows from $\partial_t\mathcal O_t=-dA^t_{I_t}\mathcal O_t$. The [full formula on physical classes](../stage85/LOOP.md) adds the chosen lift and any finite action and source matching. In particular the insertion of an independently chosen one-loop operator contributes its own tree image.

## 2. Three terms

Let $\rho_{i,A}$ act on slot $i$ before contraction. Define the adjoint quadratic Casimir as the endomorphism $C_{\rm ad}=-\kappa^{AB}\operatorname{ad}_A\operatorname{ad}_B$. It vanishes on the centre. The integrated generator on the above words is
$$
\boxed{\begin{aligned}
 16\pi^2\,\pi_\infty U_1\mathcal O
={}&2g^2
 \sum_{\substack{i\ne j\\\mathrm{ordered\ sites}}}
 \kappa^{AB}\rho_{i,A}\rho_{j,B}
 \int_0^1\frac{f_j(u)}{1-u}
 \left[\mathcal O_H^{(0)}\big|_{z_j\mapsto u z_j+(1-u)z_i}
                       -\mathcal O_H^{(0)}\right]du\\
 &-g^2\sum_{\substack{i\\X_i=\mathfrak f}}
       (C_{\rm ad})_i\,\mathcal O_H^{(0)}\\
 &+2ig^3\sum_{\substack{i<j\\\mathrm{site\ pairs}}}
    \kappa^{AD}\kappa^{BE} f_{DEC}\rho_{i,A}\rho_{j,B}
   (z_i^{\dot 0}z_j^{\dot 1}-z_i^{\dot 1}z_j^{\dot 0})\\
 &\hspace{12mm}\cdot
   \int_{[0,1]^3}
     \mathfrak b^C(uv z_i+(1-u)w z_j)
       \mathcal O_H^{(0)}\,du\,dv\,dw .
\end{aligned}} \tag{1}
$$
The last line inserts a new even letter. The weights for the first line are
$$
 f_{\mathfrak f}(u)=f_{\partial_+\mathfrak c}(u)=f_\Psi(u)=u,\qquad
 f_{\bar\phi}(u)=
 \begin{cases} u,&0<u<1/2,\\1,&1/2<u<1.\end{cases}
$$
An undifferentiated ghost can be used in the open calculation with $f_{\mathfrak c}=1$. In (1) all ghosts already have at least one derivative.

The first line follows by varying the connection in an exponential, as in [Stage 83 §3](../stage83/README.md#3-from-the-two-physical-ends-to-1). To see exactly where invariance enters, the insertion at site $i$ has a position parameter $v$. The exponential on the replaced letter at $j$ has argument $u z_j+(1-u)v z_i$. Its derivative in $v$ yields the momentum of the vector cut times $1-u$. The endpoint $u z_j$ is independent of $i$, hence annihilated by the sum of all $\rho_{i,A}$ on the invariant contraction, including $i=j$. Replace it by the unshifted word and the diagonal terms disappear.

For the other two lines, the two vector momenta on an ordered pair are $up,(1-u)p$, with output momentum $p$. The short-boundary numerator integrated over the gauge path is $2i$ with uniform $du$ and tensor $\kappa^{AD}\kappa^{BE}f_{DEC}$. The commutator inside $\mathfrak f$ therefore yields
$$
 \frac{ig}{2}f_{AB}{}^J\,2ig\kappa^{AD}\kappa^{BE}f_{DEC}
 \,\mathfrak b^C
 =-g^2(C_{\rm ad})^J{}_C\,\mathfrak b^C
$$
in the units of (1). The last equality follows by invariance of $\kappa$. The time integral has unit length. Both derivatives on this commutator see the total momentum when the letter is translated. For two distinct sites there is one connection variation on each, with independent position parameters $v,w$. Their dotted contraction is the displayed determinant. Two variations on the same straight exponential have parallel polarizations and vanish. Every choice involving just one half of the nonlinear commutator leaves a projected $V_+$ and is zero. These facts also explain why no factor of two multiplies $i<j$. The two orders in the polarized Hessian cancel its $1/2$ once.

For example a word of two undifferentiated curvatures contracted by $\kappa$ receives $-2g^2\kappa(\mathfrak b,C_{\rm ad}\mathfrak b)$ in (1). For a dual pair $X,Y$ with one derivative in direction $\dot0$ at the first site and $\dot1$ at the second, the length-increasing term is
$$
 -ig^3\langle X_H,\rho_C Y_H\rangle
       (C_{\rm ad})^C{}_D\,\mathfrak b^D.
$$
Indeed the dual action gives a minus, and antisymmetry projects $\rho_A\rho_B$ to $[\rho_A,\rho_B]/2$. Interchanging the two directions changes this sign. Restricting to collinear jets misses this term identically.

## 3. Exact coefficient interface

Run `python3 -B research.py check 88`. [jets.py](jets.py) uses `gamma`, `psi`, `b`, `dc0`, `dc1` for the five slots above. In `symmetric`, each pair of nonnegative integers counts derivatives in the two dotted directions. In `ordered` the tuple lists the differentiated directions from left to right. Input and output use derivative powers, without Taylor factorials. Output indices always count derivatives. A ghost derivative implicit in `dc0` or `dc1` is additional to those counts.

Each emitted coefficient multiplies the following tensor **before** the final invariant contraction. The common denominator is $16\pi^2$. Sum identical outputs. For $i=j$ keep the displayed generator order.

| `kind` | Tensor |
|---|---|
| `move` | $2g^2\kappa^{AB}\rho_{i,A}\rho_{j,B}$ |
| `self` | $g^2(C_{\rm ad})_i$ |
| `curvature` | $2ig^3\kappa^{AD}\kappa^{BE} f_{DEC}\rho_{i,A}\rho_{j,B}$ with the new $\mathfrak b^C$ last |

For instance the coefficient in `self` is $-1$. In `curvature`, after selecting the dotted pair, let $m,n$ count derivatives moved from the two symmetric sites to the new letter. The factor for each choice is the determinant sign times
$$
 \int_{[0,1]^3}(uv)^m((1-u)w)^n\,du\,dv\,dw
 =\frac{m!\,n!}{(m+1)(n+1)(m+n+1)!}.
$$
The code multiplies by the numbers of choices. The ordered implementation [derives the same coefficient](ORDER.md) without using invariance or symmetrization.
