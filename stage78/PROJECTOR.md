# A local inverse for the spinor projector

[Application to the charge](README.md) · [Both supercharges](components.py) · [Vector jets](jets.py) · [Scalar equations](projector.py)

## 1. Off-shell jets

Use the [Paper I spinors and curvatures](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L7-L50) and [matter variations](../papers/I_dr_axiomatic/sections/s09_general.tex#L38-L52). We work first in four dimensions. Let $\nabla_\alpha$ be the left chiral covariant spinor derivative in the superspace constraint $\{\nabla_\alpha,\nabla_\beta\}=0$. At the component origin these two operations on covariant tensor jets are the two chiral supersymmetries $Q_\alpha$. Take $\nabla^2=\nabla^\alpha\nabla_\alpha=2\nabla_-\nabla_+$ as in [Appendix D](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L5237-L5277). All operators act on the left. Treat barred fields in the dual representation. For $V_{\alpha\dot a}$ the connection,
$$
 \begin{aligned}
 Q_\alpha V_{\beta\dot a}&=-2\varepsilon_{\alpha\beta}\bar\lambda_{\dot a},
 & Q_\alpha\lambda_\beta&=i f_{\alpha\beta}+\varepsilon_{\beta\alpha}D,
 &Q_\alpha\bar\lambda_{\dot a}&=0,\\
 Q_\alpha\bar f_{\dot a\dot b}&=2\nabla_{\alpha(\dot a}\bar\lambda_{\dot b)},
 &Q_\alpha D&=-i\nabla_{\alpha\dot a}\bar\lambda^{\dot a},
 &Q_\alpha\bar\phi&=0,\\
 Q_\alpha\phi&=-i\sqrt2\,\psi_\alpha,
 &Q_\alpha\psi_\beta&=-i\sqrt2\,\varepsilon_{\beta\alpha}F,
 &Q_\alpha F&=0,\\
 Q_\alpha\bar\psi_{\dot a I}&=\sqrt2\,(\nabla_{\alpha\dot a}\bar\phi)_I,
 &Q_\alpha\bar F_I&=-\sqrt2\,(\nabla_{\alpha\dot a}\bar\psi^{\dot a})_I
  +2g\bar\phi_J(t_A)^J{}_I\lambda_\alpha{}^A .
 \end{aligned}
$$
For instance $Q_\alpha\bar f_{\dot a\dot b}$ follows by varying the two connection entries of the curvature and using $\varepsilon^{\beta\gamma}\varepsilon_{\alpha\gamma}=-\delta^\beta_\alpha$. The omitted variation of the other curvature is $Q_\alpha f_{\beta\gamma}=-2\varepsilon_{\alpha(\gamma}\nabla_{\beta)\dot a}\bar\lambda^{\dot a}$.

Here a local integrand has no explicit superspace coordinates. At the component origin it is a polynomial in covariant tensor jets. To see this, order the spinor derivatives by the superspace anticommutators. Two opposite spinor derivatives give the vector derivative and commuting one spinor derivative past it gives the gauge curvature superfield. The constrained fields have the component derivatives above and their opposite-chirality counterparts. Repeated use reduces the number of spinor derivatives or evaluates them on the elementary multiplets. Vector derivatives can be symmetrized by replacing interchanges by curvature actions. A local gauge-invariant polynomial in ordinary jets gives the same variables by fixing symmetric connection jets to zero in increasing order. The inhomogeneous term in the transformation of the symmetric jet of order $j$ is the fully symmetric derivative of order $j+1$ of the parameter, with coefficient $-1$. The other connection coefficients are determined by curvature, as follows also from the radial integral in [Stage 76](../stage76/TRANSFER.md#3-fixing-the-leading-map) in all four directions. The residual rotations are constant. Conversely each tensor jet has a covariant superfield lift by applying the same derivatives to the elementary superfields and their components. A scalar identity at the component origin in the independent jets implies the superfield identity by superspace translation. This argument uses the auxiliary fields throughout.

## 2. Decompose the linear derivatives

At linear order derivatives commute. The following list exhibits the quartet, doublet and singlet structure used in [Brandt, Appendix B](https://arxiv.org/pdf/hep-th/0212070#page=35). We need the **off-shell** list.

Take every ordinary derivative of $\phi,\bar F,\lambda_\beta$. For each such element $X$ take the four entries
$$
 X,\quad Q_+X,\quad Q_-X,\quad Q_-Q_+X.
$$
These are regular exterior modules for the two operations. Indeed, writing $\Box=\partial_\mu\partial^\mu$, the last entries before differentiating are
$$
 2F,\qquad
 -2\det(\partial_{\alpha\dot a})\,\bar\phi=2\Box\bar\phi,\qquad
 -2i\,\partial_{\beta\dot a}\bar\lambda^{\dot a}.
$$
For the last equality use $Q_-Q_+\lambda_- = Q_-(i f_{+-}+D)$. The two terms are equal. The intermediate vector entries include all derivatives of $D,f_{\alpha\beta}$.

For the remaining variables symmetrize separately all undotted and all dotted slots, including the indicated field slots. With $q\ge0$ derivatives, the other arrows are
$$
 \partial^q\bar\psi_{\dot a}\ \xrightarrow{Q_\alpha}\
 \sqrt2\,\partial^q\partial_{\alpha\dot a}\bar\phi,\qquad
 \partial^q\bar f_{\dot a\dot b}\ \xrightarrow{Q_\alpha}\
 2\,\partial^q\partial_{\alpha(\dot a}\bar\lambda_{\dot b)} .
$$
Here $\partial^q$ denotes an order-$q$ symmetric tensor, with its slots suppressed. The displayed symmetrization of the dotted slots forces symmetry of the new undotted slot as well, since the antisymmetric undotted contraction of two commuting derivatives is antisymmetric in the dotted slots. The two undifferentiated singlets are $\bar\phi,\bar\lambda_{\dot a}$.

For completeness at order $j$ put $d_j=\binom{j+3}{3}$ for the number of derivative monomials, zero for $j<0$. The independent component counts are
$$
 \begin{aligned}
 d_j-d_{j-2}&=(j+1)^2,\\
 2d_j-2d_{j-1}&=(j+1)(j+2),\\
 4d_{j+1}-d_{j+2}-3d_j&=(j+1)(j+3).
 \end{aligned}
$$
The first two remove the scalar trace and the spinor divergence. Multiplication by the nonzero determinant and by the derivative matrix respectively are injective over the momentum polynomial ring. For curvature, the connection jet has $4d_{j+1}$ entries and the kernel of the linear curl consists exactly of the $d_{j+2}$ completely symmetric ones. The self-dual curvature has $3d_j$ independent entries. At invertible spinor momentum $p$ the symmetric part of $p\varepsilon V^{\mathsf T}$ is arbitrary, hence there is no polynomial relation on that curvature alone. To see independence of the remaining symmetric slots take $p_{\alpha\dot a}=u_\alpha v_{\dot a}$ with two independent spinor variables. Evaluate a spinor on $v_{\dot a}$ and use $V_{\alpha\dot a}=w_\alpha v_{\dot a}$ with $u_\alpha w^\alpha\ne0$. Traces, divergences and $f_{\alpha\beta}$ then vanish, and $\bar f_{\dot a\dot b}=(u_\alpha w^\alpha)v_{\dot a}v_{\dot b}$. The surviving polarizations span by independence of binary monomials in each variable. The counts give exhaustion. This handles the Bianchi relations without imposing a field equation.

## 3. The scalar inverse

On an ordered tensor product with at least one quartet let $h^+,h^-$ reverse exterior multiplication on a chosen quartet, with the Koszul sign of its preceding factors. Then $\{Q_\alpha,h^\beta\}=\delta_\alpha^\beta$. A tensor $Z$ annihilated by both components satisfies
$$
 Q_-Q_+ h^+h^- Z=Z .
$$
Average over choices to descend to graded symmetry. Both components of $h$ refer to the same quartet.

Now take no quartet. Use a commuting undotted polarization $u_{i\alpha}$ at doublet slot $i$, with the undotted symmetric slots represented by binary monomials. Mark the lower member by one exterior variable $e_i$. The slot has polynomial degree $q_i$ with this marker and $q_i+1$ without it. Suppress dotted and internal slots. Put $c_i$ equal to the displayed arrow coefficient $\sqrt2$ or $2$, times the sign of the fixed upper-member parities preceding slot $i$ (including any singlets). The remaining signs come from the exterior markers. Then
$$
 Q_\alpha=\sum_{\substack{i\\\text{doublet slots}}}
 c_i u_{i\alpha}\partial^L_{e_i},\qquad
 H^\beta=\sum_{\substack{i\\\text{doublet slots}}}
 c_i^{-1}e_i\frac{\partial}{\partial u_{i\beta}}.
$$
The coefficients here undo the physical arrow factors on the same slots. For $N_e$ the marker count,
$$
 \{Q_\alpha,H^\beta\}=
 \sum_{\substack{i\\\text{doublet slots}}}
 u_{i\alpha}\frac{\partial}{\partial u_{i\beta}}
       +\delta_\alpha^\beta N_e.
$$
On a left-spin scalar $Z$ the traceless part of the first operator is zero, and each diagonal entry is $N_u/2$ for $N_u$ the total binary degree. Work in each marker degree separately. For $m=N_e+N_u/2$ and $Q_\pm Z=0$ this gives
$$
 Q_+H^+H^-Z=(m+1)H^-Z,\qquad
 Q_-Q_+H^+H^-Z=m(m+1) Z .
$$
The extra one is from the new marker in $H^-Z$. With any doublet present, $m>0$. Thus a primitive for $\nabla^2/4$ at this order is
$$
 \boxed{\frac{2H^+H^-Z}{m(m+1)}}
$$
or $2h^+h^-Z$ in the quartet case. Since the two inverse components anticommute, their product has invariant determinant weight under spin $SU(2)$. The construction commutes with right spin and gauge rotations. Graded symmetrization of labelled slots gives the result on polynomials.

## 4. Nonlinear lift

Filter by the number of covariant tensor factors. Commuting two covariant derivatives, using the nonlinear Bianchi identities in a different order, or varying a connection inside a derivative adds a factor compared with the linear formulas. The independent symbols above give coordinates order by order. Indeed in radial gauge their leading connection matrix has the rank just proved, so the same triangular inverse expresses every remaining derivative by them and products of lower jets. For an antichiral scalar, its lowest tensor degree is in the joint kernel of the linear variations. Subtract its singlet polynomial with the full antichiral lifts $\bar\Phi,\bar{\mathcal W}_{\dot a}$. Subtract $\nabla^2/4$ of the covariant lift of the primitive in §3. Both subtractions are exactly antichiral by the spinor algebra. The remainder starts in higher tensor degree. At fixed coupling monomial and engineering dimension all tensor factors have positive dimension, so this terminates.

This proves for the given covariant off-shell multiplets
$$
 \bar W=\bar W(\bar\Phi,\bar{\mathcal W}_{\dot a})
            +\tfrac14\nabla^2 K^\dagger .
$$
Exchanging the two spin spaces gives the chiral formula. The ambiguity of the ordinary polynomial is computed in [RELATIONS](RELATIONS.md). These are pointwise densities. A further quotient by spacetime divergences for an integrated vertex is a separate operation.
