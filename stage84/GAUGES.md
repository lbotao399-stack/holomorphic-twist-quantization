# A square of polynomial heat gauges

[Physical matrices](gauge.py) · [All form components](square.py) · [Original two intervals](../stage45/GAUGE.md#1-which-marked-lines-compute-transport)

## 1. A single path through the interior

Write $H=\Pi G_0\Pi$, $A_0=(1-\Pi)G_0(1-\Pi)$, $A_h=q^2 h$ and $X=G_0-H-A_0$ as in the original path. $M$ is the free differential, $h$ the free acyclic homotopy. At parameters $0\le t,r\le1$ the desired edges are
$$
 G(t,0)=H+A_0+(1-t)X,\qquad
 G(1,r)=H+(1-r)A_0+r A_h.
$$
The affine expression $H+(1-r)A_0+r A_h+(1-t)X$ has 40 nonzero entries in its square on the vector block. In particular its mixed failure has a term from $X A_0+A_0 X$. The division of this failure by $q^2$ need not be polynomial.

On the chiral block $A_h=A_0$ so keep $G(t,r)=G(t,0)$. On the vector block write $A(r)=(1-r)A_0+r A_h$. The map $Y=h X$ goes from the retained to the acyclic block. The component identities are
$$
 M Y-Y M=X\Pi,\qquad Y H=A_0Y,\qquad
 Y\Pi_B=0,\qquad Y(q)^{\mathsf T}K M(-q)Y(-q)=0.
$$
Here $\Pi_B$ selects the retained dual multiplet and the last formula uses the matrix convention on functions with momenta $q,-q$. The first identity follows from $[M,X]=0$ (graded) and $Mh+hM=1-\Pi$. The [script](gauge.py) checks all four polynomial identities.

Let $Z(r)$ act by $(1-r)^j$ on each retained component of form degree $j$ and by zero on the complement. Since $H$ increases the form degree on the linear **functions**, $Z H=(1-r)H Z$. Put
$$
 Y_r=Y Z(r),\qquad X_{\rm in}(r)=M Y_r-Y_r M.
$$
Then $Y_r H=A(r)Y_r$ by $hY=0$. Hence
$$
 [M,X_{\rm in}(r)]=0,\qquad
 A(r)X_{\rm in}(r)+X_{\rm in}(r) H
 = [M,Y_r H-A(r)Y_r]=0 .
$$
Use the outward block $X_{\rm out}(r)$ giving the exchanged Wick pairing, with its Koszul sign. Equivalently in the [function matrices](../stage45/lines.py) the outward block is $K(X_{\rm in}(-q)^{\mathsf T}K)\operatorname{diag}((-1)^{|x|})$ in the displayed unit pair basis, with $x$ indexing the input. Both compositions vanish. The inward block kills the retained dual multiplet containing the image of the outward block. For the other product expand the pairing of two $M Y_r-Y_r M$. The $M$–$M$ term vanishes by $M^2=0$ and invariance of $K$, the $Y_r$–$Y_r$ term by isotropy of the image of $h$, and the mixed terms by the last component identity above. Thus
$$
\boxed{\displaystyle
 G(t,r)=H+A(r)+(1-t)(X_{\rm in}(r)+X_{\rm out}(r)),\qquad
 G^2=0,\qquad [M,G]=q^2.}
$$
There is no inverse momentum in this formula. The boundary identities follow from $Y_0=Y$ and the initial adjoint relation. The diagonal $r=t$ now gives a direct standard to split heat gauge. The two original edges are still the path for the explicit coefficients of Stages 45 and 83. A change to the diagonal also transports the endpoint normalization as in §3.

## 2. Both marked edges and the two-form

Put $E=\partial_t G$, $J=\partial_r G$, and take the orientation $dr\,dt$. On ordered linear functions denote by $K(T-,-)$ the matrix $(x,y)\mapsto K(Tx,y)$. On an operator-valued form move its differentials to the left first. Write $d$ for the parameter differential. In the graded product $(dG)^2=dr\,dt(EJ-JE)$. With exterior degree at most two use the kernels
$$
 \widetilde K_\ell=K(e^{-\ell(q^2-dG)}-,-),\qquad
 \widetilde P=\int_\varepsilon^L K(-G e^{-\ell(q^2-dG)}-,-)\,d\ell .
$$
In particular the two-form coefficients with scalar $e^{-\ell q^2}$ suppressed are
$$
 \tfrac{\ell^2}{2}K((EJ-JE)-,-),\qquad
 -\tfrac{\ell^2}{2}K(G(EJ-JE)-,-)
$$
for the heat line and the propagator integrand. The $dt$ propagator integrand is $+\ell K(GE-,-)$ because $G$ is odd. Every line has graded exchange symmetry. This follows by transposing the factors, using the anticommutation of $G$ with each derivative and the reversal of the two exterior factors. [square.py](square.py) checks the symmetry before any symmetrization. The vector heat line and propagator have 32 and 4 nonzero ordered two-form entries respectively.

On the quadratic monomial $xy$ the commutator with $M$ of Wick pairing by $K(T-,-)$ gives $-K([M,T]-,-)$ for an ordinary homogeneous $T$. On forms the differential on the matrix argument is therefore $d-\operatorname{ad}_M$, with the Koszul action on coefficients. It squares to zero and sends $-G$ to $q^2-dG$. Applying it to the two exponentials and integrating the time derivative gives
$$
 [M+d,\partial_{\widetilde P}]
       =\Delta_{\widetilde K_\varepsilon}-\Delta_{\widetilde K_L},
 \qquad [M+d,\Delta_{\widetilde K_L}]=0 .
$$
The extra time powers still give finite scaling degree. Renormalize with the entire form algebra on the vertices, tests and counterterms. The same diagonal induction as [Stage 45](../stage45/GAUGE.md#2-graph-formula-on-every-column-before-any-projection) gives the square-zero family master field. At form degree two the assignments include **two different one-form edges**, one two-form edge, or form-valued local vertices, in all allowed combinations of total degree two. The same applies to the lower subtractions. The one-loop formula of [Stage 82](../stage82/CUT.md) holds with these kernels by the identical commutator and smooth-test estimates.

## 3. The homotopy between paths

For a family of solutions, the tangent has the form
$$
 d+s+dt\,u_t+dr\,u_r+dr\,dt\,v .
$$
It acts on the local operators, or on their effective versions. Here $s$ is the differential at a point of parameter space, $u_t,u_r$ are even and $v$ odd. Its square gives
$$
 \partial_t s=[s,u_t],\qquad
 \partial_r s=[s,u_r],\qquad
 \partial_r u_t-\partial_t u_r+[u_r,u_t]=-(sv+vs).
$$
To obtain the family of solutions on a square, choose the solution along the initial $r$ edge and solve the $t$ transport with coefficients in forms in $r$. Set the input $dt$ component to zero. This is the same horizontal equation as on an interval, with the $dr\,dt$ coefficient furnishing its $dr$ source. The $dr$ equation propagates by the family square. At a fixed final gauge the $dr$ part of the resulting **interaction** need not vanish. Its tangent must enter $u_r$ there.

For paths with fixed starting data, write $T_r(t,b)$ for transport from $b$ to $t$ at fixed $r$, solving $\partial_t T=-u_t T$. Write $V(a,r)$ for the final-edge transport from $r$ to $a$. With the initial $u_r=0$, differentiating the ordered exponential gives
$$
\begin{aligned}
 (\partial_r+u_r(1))T_r(1,0)
 &=-\int_0^1 T_r(1,t)
   (\partial_r u_t-\partial_t u_r+[u_r,u_t])T_r(t,0)\,dt,\\
 T_1(1,0)-V(1,0)T_0(1,0)&=s_{1,1}H+H s_{0,0},\\
 H&=\int_0^1 dr\,V(1,r)\int_0^1 dt\,T_r(1,t)v(t,r)T_r(t,0).
\end{aligned}
$$
For the first line apply $\partial_t+u_t$ to $(\partial_r+u_r(t))T_r(t,0)$ and use its zero initial value. For the second use $\partial_r V(1,r)=V(1,r)u_r(1)$ and the chain equations. To compare the two original edges with the diagonal, pull the square of §1 back by the linear interpolation between the broken path and the diagonal, with each path parameterized from zero to one. Integrate on its two smooth pieces. Their common boundary cancels. Thus it is the **transported** endpoint that is comparable by this homotopy. Equality of all raw source coefficients in independently chosen endpoint schemes does not follow.
