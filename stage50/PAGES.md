# A first-page obstruction at every positive curvature power except seven

[Operator calculation](FANS.md) · [Jet projection](pages.py) · [Low powers](pages.log) · [Polynomial proof](all_powers.py) · [All certificate entries](all_powers.log)

## 1. Closed classical inputs

Use the full holomorphic bottom jets of [PARENT §1](PARENT.md#1-explicit-holomorphic-theory), including the volume variable $h$. Write $s_0$ for the classical differential. The one-form $e^{-h}b$ has variation
$$
 s_0(e^{-h}b)={\cal L}_c(e^{-h}b)+d(e^{-h}n),
$$
where $d$ now differentiates in the two holomorphic directions. Its curl divided by the volume density is a scalar. For every integer $k\ge0$ take
$$
 \mathcal O_k=c^{\dot1}c^{\dot2} n
  \left(e^{-h}\big[\partial_{\dot1}(e^{-h}b_{\dot2})
                   -\partial_{\dot2}(e^{-h}b_{\dot1})\big]\right)^k .
$$
The differential on $c^{\dot1}c^{\dot2}$ gives minus that product times the divergence. This cancels the density term of $n$. A transport term on the remaining factors contains a third undifferentiated $c$ and vanishes. Thus $s_0\mathcal O_k=0$. In [JETS §3](JETS.md#3-every-nonlinear-coefficient) this projects to
$$
 c^{\dot1}c^{\dot2}\widetilde C_+{}^-
                   F_{\dot1\dot2}^k,\qquad F_{\dot1\dot2}=-X_{++++}/2 .
$$
Set all positive vector and curvature jets to zero **in that reduced system**. The resulting quotient has the sole differential $s_0\widetilde C_+{}^-=c^{\dot1}c^{\dot2}F_{\dot1\dot2}$. The image contains no term with $\widetilde C_+{}^-$, proving nonexactness of the inputs. They are degree-three classes in the shifted gauge complex.

## 2. First differential

Write $d_1$ for the coefficient of $\hbar$ on classical cohomology, with the Planck factor restored. At $k>0$ the result is
$$
 \boxed{\displaystyle
 d_1[\mathcal O_k]=\frac{k-7}{64\pi^2 M_{\rm Pl}^2}
 \left[c^{\dot1}c^{\dot2}
       \bar W_{\dot\alpha\dot\beta\dot\gamma}
       \bar W^{\dot\alpha\dot\beta\dot\gamma}
       F_{\dot1\dot2}^{\,k}\right].}
$$
The target class in brackets is nonzero for **each** $k>0$. The bracket denotes cohomology of the full point differential at tree level, using the isomorphic reduced complex. A nonzero value obstructs any completion of that classical class to a quantum cycle. The factor at $k=7$ vanishes on the first page. Its [second differential](../stage53/README.md) is nonzero. At $k=0$ the target is exact and the input has an all-order completion in §5.

For the projection choose the symmetric jets of $b$ to be zero and use the images of those same jets to eliminate the positive jets of $n$. For $i,j\ge0$ let subscripts $ij$ on a jet denote $i$ derivatives in direction $\dot1$ and $j$ in direction $\dot2$, without factorials. Use $F_{ij}$ for derivatives of the single component $F_{\dot1\dot2}$. Omit terms with negative labels and zero coefficient. Then
$$
 (b_{\dot1})_{ij}=-\frac{j}{i+j+1}F_{i,j-1},\qquad
 (b_{\dot2})_{ij}=\frac{i}{i+j+1}F_{i-1,j}.
$$
The curl is $F$ and the full symmetrization vanishes. For $i+j>0$ the $n$ row is
$$
 n_{ij}=-\frac{i}{i+j}(({\cal L}_c b)_{\dot1})_{i-1,j}
        -\frac{j}{i+j}(({\cal L}_c b)_{\dot2})_{i,j-1}.
$$
The Lie derivative on the right uses the preceding substitutions. The zero-order $n$ goes to $\widetilde C_+{}^-$. These are the quotient equations of [JETS §4](JETS.md#4-the-one-form-and-its-gauge-ghost). [pages.py](pages.py) checks the chain relation on 126 individual coordinates.

To evaluate the divergence-free jets use a formal Hamiltonian $H$ modulo constants, with $c^{\dot1}=\partial_{\dot2}H$, $c^{\dot2}=-\partial_{\dot1}H$. Thus
$$
 s_0 H_{ij}=-(c^{\dot1}c^{\dot2})_{ij}\quad(i+j>0),\quad
 s_0 F_{ij}=(c^{\dot\alpha}\partial_{\dot\alpha}F_{\dot1\dot2})_{ij},\quad
 s_0\widetilde C_+{}^-=c^{\dot1}c^{\dot2} F_{00}.
$$
For example the raw word $n+c^{\dot\alpha}b_{\dot\alpha}$ gives the coefficient $-1/24$ of $H_{03}H_{30}-3H_{12}H_{21}$ after the order-one calculation and projection, stripping $1/(16\pi^2 M_{\rm Pl}^2)$. Its density-corrected lift is $e^{-h}(n+c^{\dot\alpha}b_{\dot\alpha})$. Indeed $e^{-h}n$ is a scalar and $e^{-h}b$ is an ordinary one-form. The $-hn$ term contributes $+1/12$ to the same row, leaving $+1/24$. This is a chain coefficient. The complete cycle $\mathcal O_k$ in §1 removes the ambiguity of projecting before lifting.

## 3. Why one matrix works for arbitrary power

Strip $1/(16\pi^2 M_{\rm Pl}^2)$ from the first insertion coefficient. The ordinary graph uses two selected slots. The restoring vertex uses one. In
$$
 e^{-2kh}\big(\partial_{\dot1}b_{\dot2}-\partial_{\dot2}b_{\dot1}
   -(\partial_{\dot1}h)b_{\dot2}+(\partial_{\dot2}h)b_{\dot1}\big)^k
$$
a surviving spectator cannot contain an $h$ jet or an undifferentiated $b$. Two $h$ slots cannot both be selected because a positive-loop term must consume a dual. This proves the truncation in the function lift of [pages.py](pages.py). Each of the $k$ scalar factors untouched by the graph projects to $F_{00}$. After omitting those undifferentiated $F_{00}$ letters, the entire projected vector is polynomial of degree at most two in $k$. Indeed a choice affecting two distinct factors gives $k(k-1)$ and a choice affecting one gives $k$. The exponential contributes $-2k$ only when one selected slot is $h$, leaving room for at most one additional choice. This proves the degree bound before evaluating any coefficients. Three evaluations of the explicit graph formula determine the whole polynomial.

A possible boundary preimage must have degree three, adjusted dimension $2k$ and dual count $k$. The latter follows also from the spin minus dimension difference of the surviving variables. A slot $H_{ij}$ is odd with dimension $i+j-2$, a slot $F_{ij}$ even with dimension $i+j+2$, and the odd $\widetilde C_+{}^-$ has dimension zero and counts as one dual. In the code it is denoted by n00. If the number of such ghost slots is $\ell=0,1$, the number of $H$ slots is $3-\ell$ and the number of $F$ slots is $k-\ell$. Therefore the sum of derivative labels over all slots is
$$
 2k+2(3-\ell)-2(k-\ell)=6.
$$
The target is invariant under the dotted Cartan, so a primitive may be taken with label totals $(3,3)$. Keep every such monomial without assuming invariance under the raising operator. Each $H$ has positive order. At most four positive $F$ jets and one residual ghost can occur. Order odd slots lexicographically and omit repeats. The resulting list stabilizes at 86 columns after stripping undifferentiated $F_{00}$. One may generate it at $k=6$. At smaller $k$ retain the columns whose required dual count fits.

On each column the classical differential after stripping the same powers is affine in $k$. Its only variable multiplicity comes from differentiating $F_{00}^{\,k-r}$, where $r$ counts the other dual slots. Evaluate at six and seven to compute this affine matrix. The union of its supports and the two vectors under test has 172 rows. These rows have label totals $(4,4)$. The procedure does not require a truncation of the full jet complex.

## 4. Polynomial identities proving the answer

Denote the stripped graph column by $V(k)$, the $172$ by $86$ matrix by $D(k)$, and the following unit target after dropping $F_{00}^k$ by $T$,
$$
 c^{\dot1}c^{\dot2}(H_{03}H_{30}-3H_{12}H_{21})
   =2c^{\dot1}c^{\dot2}\bar W_{\dot\alpha\dot\beta\dot\gamma}
                      \bar W^{\dot\alpha\dot\beta\dot\gamma}.
$$
The equality uses the factor $2i$ of [JETS §3](JETS.md#3-every-nonlinear-coefficient) once per symmetric rank-three tensor. In particular $H_{03}H_{30}=-4\bar W_{\dot2\dot2\dot2}\bar W_{\dot1\dot1\dot1}$ and the odd factors change sign on exchange.

[all_powers.log](all_powers.log) gives every nonzero entry of a row $f(k)$ and a column $a(k)$, with labels exactly as in §3. [all_powers.py](all_powers.py) verifies by multiplication over the polynomial ring
$$
 f(k)D(k)=0,\quad f(k)T=k,\qquad
 V(k)-\frac{k-7}{8}T=D(k)a(k).
$$
The row is affine. The entries of $a(k)$ are polynomials of degree at most three, and each column requiring $r$ dual slots has zero coefficient at $k=0,\ldots,r-1$. Thus the identity specializes even when columns are absent. These are certificates at **every** nonnegative integer, independently of any exceptional rank of the matrix over a rational function field. The row is found by equating the three coefficients of $fD$ to zero and the two of $fT$ to those of $k$. Applying it to the computed $V$ gives $k(k-7)/8$. A separate linear solve on the right gives the polynomial primitive. This proves §2. The [small-power replay](pages.log) independently eliminates in each actual finite column space for $0\le k\le8$.

## 5. The all-order class at power zero

Use the unrestricted matrix $J=\partial c$ of [TRIANGLE §4](TRIANGLE.md#4-restoration-with-its-sign). The curvature of this ghost matrix is $s_0J-J^2=c^{\dot\alpha}\partial_{\dot\alpha}J$. By odd cyclicity $\operatorname{tr}J^2=\operatorname{tr}J^4=0$ and
$$
 \begin{aligned}
 s_0\operatorname{tr}(J s_0J-\tfrac23J^3)
   &=\operatorname{tr}\big((s_0J-J^2)^2\big),\\
 s_0((\operatorname{tr}J)s_0\operatorname{tr}J)
   &=(\operatorname{tr}(s_0J-J^2))^2 .
 \end{aligned}
$$
Moving the second $c$ through the first odd differentiated matrix gives
$$
 \operatorname{tr}\big((s_0J-J^2)^2\big)
 =-c^{\dot1}c^{\dot2}\varepsilon^{\dot\alpha\dot\beta}
      \operatorname{tr}\big((\partial_{\dot\alpha}J)(\partial_{\dot\beta}J)\big).
$$
The scalar trace obeys the second version with the two traces separate. The two-slot graph on $\mathcal O_0$ vanishes. The one-slot restoring vertex acting on $n$ gives minus the density $P$ of [TRIANGLE](TRIANGLE.md#4-restoration-with-its-sign) divided by $256\pi^2 M_{\rm Pl}^2$. Thus the exact quantum representative is
$$
 \mathcal O_0-\frac{\hbar}{256\pi^2 M_{\rm Pl}^2}
 \left(7\operatorname{tr}(J s_0J-\tfrac23 J^3)
      +(\operatorname{tr}J)s_0\operatorname{tr}J\right).
$$
The correction contains no duals. The input has one. The dual count in [FANS §1](FANS.md#1-coefficients-from-the-four-cubic-tensors) excludes every further term in the differential on this expression. The leading class is nonzero by §1. This is a cycle in the formal $\hbar$-adic complex.
