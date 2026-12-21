# Stage 61. A primitive for the one-loop collision on arbitrary words

[Classical columns and pairing](../stage42/eft/COEFFICIENTS.md#1-which-operator-the-program-computes) · [Marked triangle](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/fe9a1e391e65fa83d13d4e511c2b6bead3e2d32a/main.tex#L3197-L3224) · [Physical product comparison](../stage33/ring.tex#L580-L619) · [Evaluator](product.py) · [Exact tests](ward.log)

Work in the matched bottom complex of [Stage 42](../stage42/eft/REDUCTION.md), including arbitrary polynomial $\bar W$ and plus jets. Use $A,B$ for homogeneous words, $|A|$ for statistical parity. The one-loop correction $m_1$ to their ordered product satisfies
$$
\begin{aligned}
 \Phi_2^{(1)}(A,B)&=Q_1(AB)-(Q_1A)B-(-1)^{|A|}A(Q_1B),\\
 \Phi_2^{(1)}(A,B)&=m_1(Q_0 A,B)+(-1)^{|A|}m_1(A,Q_0 B)-Q_0m_1(A,B).
\end{aligned}
$$
Below is a direct proof before imposing $Q_0 A=Q_0 B=0$. The last two sections give the physical pullback and a sparse replacement for the interrupted [Stage 33 check](../stage33/brackets/README.md#coordination-note-earlier-check-superseded).

## 1. Vertex and sign

Select one slot $X$ in $A$ and one $Y$ in $B$. Pull them to the front in this order, with the sign of the permutation on **odd positions**. Denote their remaining factors by $A',B'$, in their given order. Work initially with undifferentiated $X,Y$ at formal plus displacements $z_1,z_2$. Take displacements of all the spectators independently. Partial differentiation in these displacements at zero produces ordinary jets.

Use $X,Y,U,V$ as slot labels in the ordered pairing $\mathsf M$ of [Stage 42 §2](../stage42/eft/COEFFICIENTS.md#2-slot-algorithm). A left or right derivative moves the removed slot to the corresponding end with its Koszul sign. Adjacent row, matrix and column denote composition using this pairing. The one remaining vertex at the mark is
$$
 -\mathsf M_{XV}\partial^L_V(Q_0Y)
    =(-1)^{|X|+1}\partial^R_U(Q_0X)\mathsf M_{UY}.
 \tag{1}
$$
Here and in (2) the derivative label is the coordinate removed. This is cyclicity of a single vertex. For example, $\mathsf M_{\gamma_I\beta^J}=-\delta_I{}^J$, so the left side for $\gamma_I,\mathfrak b_A$ is $ig\,\gamma_J(t_A)^J{}_I$. For $\beta^I,\beta^J$ it is $\partial^I\partial^J\bar W$. In general substitute the four classical columns. The gauge term uses $C^A{}_{BC}=-C^A{}_{CB}$, the matter term uses the same matrix in the action on a vector and the opposite action on its dual, and the potential term uses the symmetry of its Hessian. Constants drop out on differentiation.

Write $F(X,Y)$ for the common vertex in (1). Its parity is $|X|+|Y|$. Differentiating $Q_0^2Y=0$ on the left gives
$$
 Q_0\partial^L_V(Q_0Y)
 =-(-1)^{|V|}\partial^L_V(Q_0 Z)\partial^L_Z(Q_0Y).
$$
Use $|V|=1-|X|$ on a paired slot and apply (1) to $X,Z$. Thus
$$
 Q_0 F(X,Y)=
 -\partial^R_U(Q_0X)\mathsf M_{UV}\partial^L_V(Q_0Y).
 \tag{2}
$$
The two factors in (2) may be polynomials. At one loop the ordinary cross term is exactly the same ordered row times column with the derivatives of the two output clusters contracted, and with the opposite sign to (2). Indeed each end selects one slot of $Q_0 X,Q_0 Y$, leaving its other slots together. The two orientations of the gauge fan cancel the reversal factor $1/2$. A potential end is distinguished and selects one of the scalars in $-\partial^I\bar W$. Two potential ends have zero pairing. A constant remaining at either end gives zero after a translation derivative.

## 2. Triangle including translation of the spectators

Let $x$ be the base point. $A'(x_2)$ translates **all** of the uncontracted factors of $A$ together, keeping their independent displacements. Sum the following expression with the preceding slot signs over the selected pairs. The coordinates $r_1,r_2$ are those of the marked triangle.
$$
\begin{aligned}
 m_1(A,B)\big|_{X,Y}
 &=\frac{1}{32\pi^2}
 \int_0^1dr_1\int_0^{1-r_1}dr_2\,
 (\partial_{+\dot\alpha} F(X,Y))(x+r_1 z_1+(1-r_1)z_2)\\
 &\hspace{9mm}\cdot
 (\partial_+{}^{\dot\alpha} A')(x+r_2(z_2-z_1))\,B'(x).
\end{aligned}
 \tag{3}
$$
In particular $m_1(X,B)=0$ on an individual jet $X$. There is no symmetry requirement on (3).

For computing jets, $P$ is the plus derivative on $F$, $R$ the total plus derivative on $A'$. In each dotted component the two displacements supply
$$
 r_1 P-r_2 R,\qquad (1-r_1)P+r_2 R .
$$
For exponents $i,j,k$ of $r_1,1-r_1,r_2$ the exact integral is
$$
 \int_0^1 dr_1\int_0^{1-r_1}dr_2\, r_1^i(1-r_1)^j r_2^k
 =\frac{i!(j+k+1)!}{(k+1)(i+j+k+2)!}.
 \tag{4}
$$
[product.py](product.py) first applies (4), then distributes the total derivatives by the ordinary Leibniz rule. Suppressing the translation of $A'$ leaves, for example, a residual $-1/12$ in the first [adjoint test](ward.log) with two input derivatives, in the stripped units used there.

## 3. Four faces of a tetrahedron

For this calculation $P,K$ are the plus derivatives on the two factors $\partial^R_U(Q_0X)$ and $\partial^L_V(Q_0Y)$ of (2). Keep $R$ on $A'$. Use $P\wedge K=P_{+\dot\alpha}K_+{}^{\dot\alpha}$ in the orientation of [period.py](../stage42/eft/period.py). In the translation exponent remove the common part $z_2\cdot(P+K)$ and the spectator displacements. The remaining displacement is $z_1-z_2$.

Terms in which $Q_0$ acts on an unselected slot cancel against its action on $A'$ or $B'$. For $A=XA',B=YB'$ the common sign left is $(-1)^{|Y||A'|}$. In the first marked term, selecting $U$ out of $Q_0X$ moves it past its remainder. Moving $Y$ past that remainder and returning $F(U,Y)$ through it cancels both signs because $|F(U,Y)|=|U|+|Y|$. The minus in (1) then reverses the determinant. Differentiating the translated $A'$ and the remainder of $Q_0X$ therefore gives $(P+R)\wedge K$. In the second marked term the derivation sign and the crossing of the remainder of $Q_0Y$ through $A'$ leave $(-1)^{|X|}$ after stripping the common sign. The right side of (1) gives the additional $(-1)^{|X|+1}$, hence $-P\wedge R$. The last marked term uses (2).

Introduce the three integration coordinates $p,q,t$ with $0\le q\le p\le 1-t$, $0\le t\le1$. The argument of the remaining translation exponential is $(z_1-z_2)\cdot\lambda$, where
$$
 \lambda=pP+qK-tR .
$$
With orientation $dp\wedge dq\wedge dt$ the four rows are the oriented pullbacks of the same two-form
$$
 \exp\big((z_1-z_2)\cdot\lambda\big)\,
 d\lambda_{+\dot+}\wedge d\lambda_{+\dot-}.
$$

| Face | Coordinates on the triangle | Signed coefficient | Origin |
|---|---|---|---|
| $p=1-t$ | $q=r_1,\ t=r_2$ | $(P+R)\wedge K$ | $m_1(Q_0A,B)$ |
| $q=0$ | $p=r_1,\ t=r_2$ | $-P\wedge R$ | $(-1)^{|A|}m_1(A,Q_0B)$ |
| $q=p$ | $p=r_1,\ t=r_2$ | $(P+K)\wedge R$ | $-Q_0m_1(A,B)$ |
| $t=0$ | $0\le q\le p\le1$ | $-P\wedge K$ | $-\Phi_2^{(1)}(A,B)$ |

For the first face the remainder of $Q_0X$ sits at $x+z_1+t(z_2-z_1)$ and the other cluster at $x+qz_1+(1-q)z_2$. For the second face the remainder of $Q_0Y$ is at $x+z_2$. For the third face both clusters are at $x+pz_1+(1-p)z_2$. For the last face $p,q$ are the two coefficients of $z_1$ in the ordinary one-loop density. This accounts for all argument shifts as well as the determinant.

The exterior derivative vanishes because $d\lambda$ has only two components. Stokes' theorem gives the identity coefficient by coefficient in **all** displacements. No external equations of motion were used in this bottom calculation. In particular, for closed inputs $-m_1(A,B)$ is a primitive of the collision.

## 4. Change of physical representatives

Use $T$ for the linear source map **from** physical representatives **to** the bottom complex, as in the [product comparison](../stage33/ring.tex#L580-L619). For a model with the contractible columns already split off, write $T=T_0+\hbar T_1+\cdots$ with $T_0$ invertible. The transported ordered product is $T^{-1}((TA)\star(TB))$. Its one-loop term is
$$
 T_0^{-1}\!\left(
 m_1(T_0A,T_0B)+(T_1A)(T_0B)+(T_0A)(T_1B)-T_1(AB)
 \right).
$$
This formula uses a multiplicative $T_0$. For the full resolution, use the section and homotopy of [Stage 43](../stage43/OPERATORS.md), or lift the product by the direct-sum coordinates there. This calculation concerns one choice of chain product. The contact extension of two independently specified physical sources is additional data. In particular (3) does not identify a bare two-source BMHV counterterm. A finite prescription change must include the final term $-T_1(AB)$ even when each separate factor is fixed.

## 5. Exact verification

Run `python3 stage61/check.py` from the repository root. The [chain tests](ward.py) include 660 generator pairs, 1,400 open cases and a quintic five-letter case. The latter has supports $459,26365,24729,2949$ in the four terms of the identity. Every comparison is coefficient by coefficient. Deliberately fixing $A'$ at the base point fails in all four families.

[cocycles.py](cocycles.py) orders the two-letter monomials, reduces the sparse $Q_0$ columns over the rationals while retaining each source column, and checks the resulting null vectors again. For every pair $A,B$ it evaluates both orders of (3). It never fits the primitive. The grading uses the two total derivative counts indicated below. No conservation of scalar number minus fermion number is imposed in the cubic theory, since replacing $\beta$ by two scalars changes it by three.

| Theory | Derivative counts | Nullities | Unordered pairs including diagonal | Nonzero collision |
|---|---|---|---|---|
| Pure $SU(2)$ | $(0,0),(1,0),(1,1)$ | $7,8,10$ | 325 | 249 |
| Adjoint $SU(2)$ | $(0,0),(1,0)$ | $15,18$ | 561 | 329 |
| $SU(2)$ with two doublets | $(0,0)$ | 22 | 253 | 119 |
| Adjoint $U(2)$ with cubic | $(0,0)$ | 19 | 190 | 56 |
| $SU(3)$ with fundamental and dual | $(0,0)$ | 32 | 528 | 274 |

The first, second and fourth rows remove the common $g\sqrt2$ per vertex in the [Stage 31 trace metric](../stage31/q2general/theories.py). For the fourth row the identity matrix divided by $\sqrt2$ has label 3 in the program. With $g=4/5$, $\bar y=7/10$ the coefficients of $\gamma_3^3$ and of $\gamma_3\gamma_i^2$ in $(\bar y/3)\operatorname{tr}(\bar\phi^3)/(g\sqrt2)$ are $7/48$ and $7/16$. For the two fundamental tests use matrix units and adjacent diagonal differences in the complexified Lie algebra, and the dual basis for $\mathfrak b$. Removing the common $-ig$ from $gC$ and $igt$ gives the matrix commutator and minus the representation. The code reconstructs every commutator entry. The relative identity is homogeneous of degree two, so removing this common factor preserves it. Counts of nonzero pairs can depend on the kernel basis. [Recorded output](cocycles.log) includes all ranks, a nonzero coefficient in each test and zero omissions.

**Correction to Stage 42.** The sign of extracting positions is the parity of the permutation of their original odd indices. Lexicographic sorting by species belongs only to the final monomial. For example in the stripped adjoint test the coefficient of $\beta^1(\partial_{+\dot-}\mathfrak c^2)(\partial_{+\dot+}\mathfrak c^2)$ in $32\pi^2 Q_1(\mathfrak b_0\mathfrak c^0\beta^1)$ is $+1$, and interchanging the last two letters gives $-1$. Superscripts here use the program's component labels starting at zero. The previous code assigned $-1$ to both orders. The [permutation test](ward.py) exercises all six orders through two loops and the repeated odd inputs through three loops. The existing Stage 42, 43 and 54 operator outputs are unchanged.
