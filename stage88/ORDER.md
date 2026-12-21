# Ordered covariant derivatives before taking a singlet

[Integrated generator](README.md) · [Cut table](CUTS.md#4-physical-two-line-responses) · [Implementation](jets.py)

Use the letters and the three colour tensors of [the coefficient interface](README.md#3-exact-coefficient-interface). At each site list the covariant derivatives in order from outermost to innermost. Work before invariant contraction. A connection in a covariant derivative is $g V^A_{+\dot\alpha}\rho_A$. In the following coefficient rules that $g$ is included in the corresponding tensor.

## 1. One active connection

Select the derivative at position $k$ of site $i$. Terms to its right cannot hit its connection. Pair that connection with the linear letter at site $j$. The momenta of the two incoming slots are $(1-u)p_j,u p_j$, with $p_j$ the outgoing momentum at $j$. The cut puts one derivative of direction $\dot\alpha_k$ on the output letter at $j$.

For $i\ne j$ let $n$ be the number of additional derivatives at $j$. Choose a subset of $m$ derivatives before $k$ at $i$ to hit the connection. Move that subset and position $k$ to $j$ with coefficient
$$
 \int_0^1 u^n(1-u)^m f_j(u)\,du .
$$
For $i=j$ let $n$ count the derivatives strictly after $k$. All earlier derivatives hit the combined momentum, so the counts are unchanged and the coefficient is $\int_0^1 u^n f_i(u)\,du$. Both rules include the first ghost derivative in $f_j$. Summing over positions after symmetric polarization and using the invariant tensor gives the first line of (1) in the [result](README.md#2-three-terms).

## 2. Two active connections

Use $i<j$ or two positions $k<l$ on site $i=j$. The sign for directions $(\dot0,\dot1)$ is positive, for $(\dot1,\dot0)$ negative and for equal directions zero. Delete these derivative positions. The cut inserts an additional even $\mathfrak b$ at the end. Its two incident momenta are $u p,(1-u)p$ for output momentum $p$.

For distinct sites choose $m,n$ earlier derivatives on the respective sites to move to the new letter. The weight is
$$
 \int_0^1 u^m(1-u)^n\,du=\frac{m!\,n!}{(m+n+1)!}.
$$
For one site, choose any subset before $k$ and $n$ positions between $k$ and $l$ to move there. Before $k$ both momenta are available, between the positions only the second. The weight is therefore $1/(n+1)$. The outside generator stands on the left of the inside generator. The commutator internal to a completed $\mathfrak f$ always acts by the separate `self` entry, since an additional active connection would require a third differentiated slot.

## 3. Test against the curvature identity

Write the two plus directions as $\dot0,\dot1$ and suppress the undotted $+$ on derivatives in this calculation. At any site the operator identity is
$$
 [\nabla_{\dot0},\nabla_{\dot1}]X
 =g\rho_A\left(\partial_{\dot0}V^A_{+\dot1}
             -\partial_{\dot1}V^A_{+\dot0}
             +g f_{DE}{}^A V^D_{+\dot0}V^E_{+\dot1}\right) X .
$$
If both commuted positions are active, the difference in §2 is twice the ordered result. With the common factor $2ig^3/(16\pi^2)$ removed the tensor is
$$
 2\kappa^{AD}\kappa^{BE} f_{DEC}\rho_A\rho_B
 =\kappa^{AD}\kappa^{BE}f_{DEC}[\rho_A,\rho_B]
 =(C_{\rm ad})^J{}_C\rho_J .
$$
This is the cut of the quadratic commutator on the right.

If just one commuted position is active, pairing the linear curl with a letter gives zero by antisymmetry of two parallel momenta. Pairing it with **another connection** in a remaining derivative gives a nonzero term. For that derivative in direction $\dot\alpha$, contraction of the dotted determinant with the curl gives $-u\partial_{\dot\alpha}$ on the inserted $\mathfrak b$. For each subset of $m$ earlier derivatives on this remaining jet that hit the connection, the coefficient is
$$
 -\int_0^1 u(1-u)^m\,du=-\frac1{(m+1)(m+2)}.
$$
The two ordinary derivative orders give exactly this term by the Leibniz rule, since removing the common derivatives on the spectator leaves the derivative of the connection. For the remaining jet $\nabla_{\dot1}\nabla_{\dot0}Y$, the three coefficients are $-1/2,-1/6,-1/2$ on
$$
 (\partial_{\dot1}\mathfrak b)(\partial_{\dot0}Y_H),\qquad
 (\partial_{\dot1}\partial_{\dot0}\mathfrak b)Y_H,\qquad
 (\partial_{\dot0}\mathfrak b)(\partial_{\dot1}Y_H).
$$
Thus retaining only the quadratic part of the curvature would fail this check. The [tests](check.py) compare internal and spectator placements before Lie reduction, then verify the invariant-metric identities in a nonorthogonal frame with a centre.
