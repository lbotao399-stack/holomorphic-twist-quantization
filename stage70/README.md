# Stage 70. A physical composite map beyond the leading interaction degree

[Subtractions and arbitrary jets](FORESTS.md) · [Word action](source.py) · [Kernel](kernel.py) · [Physical checks](physical.log) · [Integral checks](verify.log) · [All-order transport](../stage59/TRANSFER.md)

## 1. Coefficient and physical prescription

Use the ungauged [Stage 59 fields, vertices and signs](../stage59/README.md). Take the part linear in $W$ and linear in $\bar W$ as independent formal polynomials, at arbitrary loop order $n\ge1$. Write $T_n$ for that part of the point-operator map in [Stage 59 §3](../stage59/TRANSFER.md#3-transport-including-the-contact-on-f). The target uses ordinary sterile BMHV with the matched bulk action, pole subtraction of the point insertions and no additional finite change of their basis. The calculation below keeps ordinary physical representatives including their nonholomorphic derivatives. The source of the map is the bottom word algebra in $\bar\phi_I,\psi_+^J$ and their plus jets, with the [physical fermion normalization](../stage59/WZ.md#4-the-physical-operation).

Let $P$ enter the chiral vertex and $Q$ enter the antichiral vertex from their exterior fields. Write $S=P+Q$. Each plus derivative at fixed dotted component on a field of momentum $p$ is $i p_{+\dot\alpha}$. To evaluate the map choose one $\psi_+^J$ and $m\ge1$ barred scalar slots with labels $I_1,\ldots,I_m$. Keep their derivative orders. Move them to the front, with the sign for taking the selected fermion past the earlier fermions. Keep the remaining slots in order on the right. Set $h=n+1-m\ge1$. Then the two active output blocks are
$$
\begin{array}{c|c|c}
 & P & Q\\ \hline
 T_n&
 (\partial_{I_1}\cdots\partial_{I_m}
  \partial_{M_1}\cdots\partial_{M_h}\partial_K W)\psi_+^K
 &\partial^J\partial^{M_1}\cdots\partial^{M_h}\bar W\\
 Q_n\big|_{W\bar W}&
 -i\sqrt2(\partial_{I_1}\cdots\partial_{I_m}
  \partial_{M_1}\cdots\partial_{M_h}\partial_K\partial_L W)
  \psi_+^K\psi_-^L
 &\partial^J\partial^{M_1}\cdots\partial^{M_h}\bar W .
\end{array}
$$
Here $\partial_I$ differentiates in $\phi^I$ and $\partial^J$ in $\bar\phi_J$. Multiply the two blocks by the same scalar
$$
 \frac{i^{k}}{h!(16\pi^2)^n}
 \, \text{[finite polynomial of the selected jets in FORESTS §3]} .
$$
Here $k$ is the number of selected input plus derivatives. Add all such choices. The $h!$ divides permutations of the internal scalar lines between the interactions. There is no $m!$ in the denominator since the source slots are tagged. For identical internal labels the code collects the $h!$ ordered choices with their actual multiplicities. All spacetime derivatives on the two output blocks act on the complete products. A constant second block sets $Q=0$. If $W$ has degree less than $n+2$ the map at this order vanishes. For the charge the bound is $n+3$.

## 2. Derivation from the untwisted theory

Use the auxiliary dual in the Euler convention of [the transport equation](../stage59/TRANSFER.md#2-the-initial-value-at-t0). At first order in $W$ there is a single transport step. The only source of an auxiliary dual is the $-i\sqrt2\bar F^{\ddagger J}$ term of a completed $\psi_+^J$. The primitive is $(-i/\sqrt2)\psi_+^K\partial_K W$. The free Euler operator replaces the dual by $F^J$. In the difference between exterior variation and insertion of the varied word, the only surviving pairing of $F^J$ is with a $\bar F_J$ at the barred vertex. The product of source, dual and primitive signs is $(-1)(-i\sqrt2)(-i/\sqrt2)=1$. Removing the ordinary contact from the negative of the paired auxiliary line leaves
$$
 -\langle F\bar F\rangle_{\rm paired}-1=-\frac{\hat q^2}{q^2}.
$$
The other part of the barred vertex now contains only barred scalar slots. In particular no second source fermion can enter. A scalar from the source can only reach the primitive. A scalar from the barred vertex can only reach the same primitive. These are precisely the $m,h$ groups in the table. If either group is empty the auxiliary line is a bridge and its hatted numerator is zero between the subtracted physical factors. With both present the number of loops is $1+m+h-3+1=n$. Lower differentiated insertions with a primitive but no barred vertex have no auxiliary pairing. The remaining lower insertion is the ordinary auxiliary contact already removed above. Proper pole subtractions on the scalar groups are evaluated in [FORESTS](FORESTS.md).

For the conversion from the paired continuation to the ordinary one, the finite comparison preserves antifield number. Its action on an input with one remaining dual therefore drops out of the physical projection. On a field-only input a changed contraction at this bidegree must use $F,\bar F$ from the two interaction vertices. The source can then connect only to the chiral vertex by barred scalar lines. No input fermion participates. The graph factors through the chiral vertex into the integral of these lines and the two-interaction integral. The latter has its own total transfer momentum $Q$, independent of how momentum is partitioned among the input lines. This factorization survives pole subtraction. For two factors $A,B$ after internal subtractions, with $K$ the pole part, the difference between
$$
 AB-K(A)B-AK(B),\qquad (A-K(A))(B-K(B))
$$
is $-K(A)K(B)$, a pure pole. A proper contraction spanning both factors at their common vertex gives no additional renormalized coefficient by this same identity in increasing subgraph order. Thus the difference is exactly the insertion of the already matched bulk difference. There is no further point comparison on these field-only inputs at this bidegree. Pure $W$ and pure $\bar W$ comparisons have no changed edge.

Finally, expand the physical intertwining identity of [Stage 59](../stage59/TRANSFER.md) on a bottom word. At zero $W$ the point map is the literal word. At zero $\bar W$ the tangent flow on that word has no auxiliary pairing. Its pure $W$ correction is zero. The bottom differential sends $\psi_+^J$ to $-i\sqrt2\,\partial^J\bar W$ and annihilates the barred scalars. Therefore no correction on the right side of the identity contributes to the coefficient linear in each potential. The result in the physical quotient is
$$
 Q_n\big|_{W\bar W}=-Q_{\rm free}\,T_n .
$$
Here $Q_{\rm free}\phi^L=-i\sqrt2\psi_-^L$ and $Q_{\rm free}\psi_+^K=0$ on free solutions. Moving $\psi_-^L$ past $\psi_+^K$ gives the sign in the second row. Terms already multiplied by $W\bar W$ can use the free equations. At higher bidegree the image of $\psi_+$ and the corrections to the equations enter. At this bidegree the charge shown is on the original physical words. On the transported bottom words the positive-loop differential vanishes.

## 3. Nonzero on massless waves at every loop order

Extract the coefficient for $W=\phi^{n+3}/(n+3)!$, $\bar W=\bar\phi^2/2$, with input $\bar\phi^n\psi_+$. This tests a Taylor coefficient in the potentials, with independent couplings stripped. It also occurs in a potential containing a mass and its higher interaction together. The barred vertex forces $h=1$ and $Q=0$. The [constant-block integral](FORESTS.md#4-constant-barred-block) gives
$$
\begin{aligned}
 T_n(\bar\phi^n\psi_+)
  &=\frac{(-1)^{n-1}n}{n!(n+1)!(16\pi^2)^n}
       (-\partial^2)^{n-1}(\phi\psi_+),\\
 Q_n(\bar\phi^n\psi_+)\big|_{W\bar W}
  &=\frac{-i\sqrt2\,(-1)^{n-1}n}{n!(n+1)!(16\pi^2)^n}
       (-\partial^2)^{n-1}(\psi_+\psi_-).
\end{aligned}
$$
Indeed the stripped coefficient has engineering dimension $1-n$. The first right side has dimension $(1-n)+2(n-1)+5/2=n+3/2$, the second $n+2$. The charge lowers $J_L$ by $1/2$.

Use the [spinor determinant](../stage59/WZ.md#1-which-line-breaks-the-identity) $\det p=-p^2$ and external complex waves with matrices
$$
 p_1=\begin{pmatrix}1&0\\0&0\end{pmatrix},\qquad
 p_2=\begin{pmatrix}0&0\\0&-1\end{pmatrix}.
$$
Each is null and $-\det(p_1+p_2)=1$. Use the two undotted spinors in the respective column directions, $(1,0)^{\mathsf T},(0,1)^{\mathsf T}$. Their antisymmetrized plus-minus product is one. Thus neither displayed coefficient vanishes by the free equations. The nonzero value uses a derivative of the product, which cannot be discarded for a point insertion. The results belong to a fixed point basis. In particular they do not give a new obstruction on supersymmetry cohomology.

## 4. Rerun

```sh
python3 -B stage70/check.py
```

[verify.py](verify.py) compares the ordered one-loop integral, the constant-block specialization, and a second beta integral retaining the pole. [physical.py](physical.py) compares the labelled flavour sums, word signs and the free variation, with the mass example through twelve loops. The [source evaluator](source.py) documents its stripped Fourier factors. The tests use the Python standard library.
