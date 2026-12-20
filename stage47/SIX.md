# All twelve flat Poincaré supercharges of equal-rank ABJM

[Physical $\mathcal N=2$ reduction](PHYSICAL.md) · [Descent](WARD.md) · [Exact character calculation](six.py) · [Output](six.log)

**Statement.** For $U(N)_k\times U(N)_{-k}$ ABJM, $k\ne0$, the flat, perturbative, constant-ghost construction of [WARD](WARD.md) can preserve the six three-dimensional spinor supercharges, the internal $SU(4)$ rotations and parity exchanging the two gauge factors. Here each spinor has two real components before complexification. Restriction to the indicated $\mathcal N=2$ subalgebra and the coefficient matching in [MATCHING](MATCHING.md) apply to this family. We prove the flat local assertion directly. For a curved-space BRST analysis see [Taslimi Tehrani, §§2–4](https://arxiv.org/pdf/1709.08532). Its cohomology conclusion is not an input here.

## 1. Classical lift and symmetries

Use $C^I=(A_1,A_2,B_1^\dagger,B_2^\dagger)$ and $C^\dagger_I$ as in [ABJM §2.2](https://arxiv.org/pdf/0806.1218#page=7). The dagger labels the opposite multiplet, independently complexified in the computation. The two colour spaces have the same rank. The manifest $SU(2)\times SU(2)$ acts on the two pairs of species. The $SU(2)$ of the auxiliary hypermultiplet presentation rotates a pair and its conjugate partner. These generators span $\mathfrak{su}(4)$: the two diagonal $\mathfrak{su}(2)$ blocks and one off-diagonal identity generate the full off-diagonal block by the two fundamental actions, and opposite off-diagonal blocks generate the missing diagonal trace difference. The six supercharges transform in $\Lambda^2\mathbf4$. Its splitting under the two flavour factors is the two determinant lines and the $(\mathbf2,\mathbf2)$. The determinant lines give the conjugate $\mathcal N=2$ charges used above.

For the classical transformations and closure we use [Bandres, Lipstein and Schwarz (20)–(35)](https://arxiv.org/pdf/0807.0880#page=8) and [Bagger and Lambert (16)–(25)](https://arxiv.org/pdf/0807.0163#page=7). Only the tensor content of the commutator is needed. Use the physical levels and fields of [PHYSICAL](PHYSICAL.md) when evaluating the action. In particular a common overall kinetic coefficient in the manifest $SU(4)$ presentation cannot be applied a second time to the chiral potential.

Eliminate the algebraic auxiliaries before applying the six-charge algebra. The $D,\sigma$ stationarity system has off-diagonal invertible level blocks and zero $DD$ block, even in the presence of the scalar density quadratic in $\sigma$. Its determinant is independent of that density. The gaugino and chiral auxiliary blocks have constant determinants as well. On reintroducing the auxiliaries for the $\mathcal N=2$ restriction, complete the squares **with the antifield and matter sources still present**, or use the algebraic resolution by pairs. This retains induced quadratic antifield terms and higher contact derivatives. At the Gaussian level the assertion follows by translation in the auxiliary integrals with constant determinant. For interacting source polynomials expand first in the source variables. Each contraction of an algebraic fluctuation is a delta function, or a derivative thereof on jets. This produces local contact vertices of all source orders. The projection to stationary fields is the tree part at zero sources. This is the same physical comparison as [BMHV §2](BMHV.md#2-ward-insertion-and-comparison), now with purely local lines. One can also split the auxiliary equations by their constant pivots in the classical BV algebra. At positive equation-pair count the inverse arrows divided by count remove the first difference, and iteration gives the local inverse with the pairs adjoined.

Here are details concerning the open algebra in the classical BV lift. Write $\epsilon$ for the six commuting spinor ghosts of dimension $-1/2$, and let $a$ denote the translation ghosts. The gauge-covariant transformations with one $\epsilon$ have no gauge-ghost dependence. By the cited closure their square is a translation plus a gauge variation plus a linear combination of equations of motion. For constant spinors the gauge parameter consists of translation contracted with the connection and an adjoint scalar bilinear. The remaining terms multiply the gauge and spinor equations with field-independent coefficients. The gauge coefficient is the translation contracted with the alternating tensor times the inverse level. The spinor coefficient has the two spin and internal bilinears of [the closure formulas (2.20)–(2.25)](https://arxiv.org/pdf/1709.08532#page=7).

Insert the opposite gauge parameter in the gauge-ghost variation. Its inhomogeneous gauge variation cancels the translation of the ghost. The equation terms are trivial variational symmetries. Indeed their pairing with the equations is zero modulo a divergence by invariance, and the coefficients are constant and graded antisymmetric in the paired equation slots. Thus use minus one half of this paired coefficient on the two antifields in the master action, with the sign fixed by canceling the equation part of the square. Differentiation supplies the two identical copies. This solves the equation at spinor degree two. The nonminimal gauge and translation pieces are terminal, and the extra terms contain no gauge ghost to differentiate with $i_w$.

For completeness, after factoring out exact translations, the first residual at spinor degree three is gauge closed, has gauge degree $-2$, density dimension $9/2$, and contains no gauge ghost. It is a gauge-ghost antifield times a parameter or a product of two field antifields. The former parameter has dimension $3/2$. The one-antifield equation says it generates a gauge transformation zero on shell. A covariantly constant parameter on the solution jets is a constant central element. This follows by eliminating the highest independent jets as in [WARD §1](WARD.md#1-the-gauge-resolution), then varying the undifferentiated connection. A constant cannot have dimension $3/2$, and the smallest field equation after auxiliary elimination has dimension two. Thus the parameter vanishes identically. In the two-antifield part the smallest antifield dimension is two, so there are no derivatives and the coefficients are constants or linear scalars. The field equations are independent at a point using the time pivots and spatial curvature pivot in [WARD §1](WARD.md#1-the-gauge-resolution). The remaining one-antifield equation sets the coefficients to zero. At spinor degree four the residual has gauge degree $-3$, dimension five, and can contain only a ghost antifield times a field antifield with constant coefficient. Its ghost-antifield equation sets that coefficient to zero by the same independence. There are no higher brackets in this ansatz. This verifies that no higher classical lift is required, including for the diagonal Abelian connection. Compactly supported perturbative gauge parameters have no nonzero off-shell local reducibility identity.

Use the parity of [ABJM §2.2, last paragraph](https://arxiv.org/pdf/0806.1218#page=8). It reverses one coordinate, exchanges the two groups and exchanges a bifundamental scalar with its adjoint. The operation extends complex-linearly from the physical variables. In particular it **does not** conjugate numerical coefficients. In the Ward calculation choose parity-covariant subtractions by averaging the linear extension problems. This is possible on compact tests at fixed order: the physical propagators are related by parity and the discrepancy of two extensions is local on the diagonal. Use the same invariant gauge in both factors. Constant internal rotations are treated the same way. A finite parity or level constraint on disconnected gauge transformations is not implied by this step.

## 2. The translation quadrics

Complexify the commuting ghosts. The six-dimensional invariant metric is the exterior product on $\Lambda^2\mathbf4$. Call the two internal vectors in the two spin slots $x,y$. The differential on the three translation ghosts is the symmetric spinor bilinear of [the superalgebra (2.12)](https://arxiv.org/pdf/1709.08532#page=4). Its ideal is
$$
 ((x,x),(x,y),(y,y)).
$$
The three quadrics form a regular sequence. For nonzero null $x$, the locus of choices of $x$ has dimension five. The choices of $y$ are in $x^\perp$, a five-space on which the remaining quadratic form has rank four, so have dimension four. The stratum $x=0$ has dimension five. Thus the common zero locus has dimension nine in twelve variables. Codimension three for three equations in a polynomial ring gives the regular sequence criterion. Equivalently the first quadratic defines an irreducible quadric, the second is nonzero on it, and the third does not vanish on any component of the resulting complete intersection of dimension ten. Consequently higher exterior homology vanishes and translation degree zero gives the polynomial quotient.

Take the leading weight of the point complex as in [WARD §2](WARD.md#2-the-relevant-supertranslation-cohomology). Only on-shell gauge-invariant jets and the indicated quotient remain. At ghost number four the four spinors require matter dimension two. Here is the complete spin and internal content of the ghost quotient. Denote the spin doublet by $S$ and the six-vector by $V$. For a representation $U$, $\operatorname{Sym}^j U$ and $\Lambda^j U$ are its symmetric and exterior powers. The degree-four character is
$$
 \operatorname{Sym}^4(S\otimes V)-
 \operatorname{Sym}^2(S\otimes V)\otimes\operatorname{Sym}^2 S+
 \Lambda^2(\operatorname{Sym}^2 S).
$$
This is the degree-four alternating sum in the Koszul resolution of the three quadrics. The dimensions are $1365-234+3=1134$.
With spin $j$ and the three $SU(4)$ Dynkin labels the irreducible terms are

| $j$ | internal labels | dimension including spin |
|---:|---:|---:|
| $2$ | $[0,4,0]$ | $5\cdot105$ |
| $1$ | $[1,2,1]$ | $3\cdot175$ |
| $0$ | $[2,0,2]$ | $84$ |

For example with torus coordinates $z_1z_2z_3z_4=1$ the six weights are $z_i z_j$ for $i<j$. Multiply each by the two spin weights $s,s^{-1}$ and take the degree-four complete symmetric polynomial. Subtract the degree-two polynomial times $s^2+1+s^{-2}$ and add the exterior square of this three-term character. Multiplication by the Weyl denominator followed by the dominant projection gives the three rows with multiplicity one. [six.py](six.py) performs this calculation and the matter tests by integer weights.

At matter dimension two a differentiated scalar and an opposite scalar, or two fermions, cannot pair to any row. Their internal representations occur in products of two fundamentals or duals. One fermion and two scalars have half-integral spin. A single matter field cannot be invariant under the two central gauge groups. The only remaining terms have two $C$ and two $C^\dagger$. They are spin zero. Their only possible internal contraction uses
$$
 \operatorname{Sym}^2\mathbf4\otimes\operatorname{Sym}^2\mathbf4^*
    =\mathbf1\oplus\mathbf{15}\oplus\mathbf{84}.
$$
The products with an alternating pair have dimension at most 60. Hence the required tensor is separately symmetric in the two upper and the two lower slots. This computation uses an upper bound by ordered matter tensors, so additional equations or trace relations cannot introduce omitted representations.

## 3. The parity test

Write the ghost as $\epsilon_\alpha^{IJ}$, an alternating pair of internal indices, and use the invariant volume on the four-space to convert that pair to $\epsilon_{\alpha,IJ}$. With the spin alternating tensor let
$$
 T^I{}_J=\varepsilon^{\alpha\beta}\epsilon_\alpha^{IK}\epsilon_{\beta,JK}.
$$
Its trace is zero by the symmetric internal pairing. On the isotropic pair of two-forms with only $12$ and $13$ components in the respective spin slots, $T$ has just the $1,4$ entry, of magnitude two for unit components. Therefore the symmetric traceless part of $T^I{}_J T^K{}_L$ is nonzero on the zero locus of the quadrics. By the multiplicity calculation it spans the needed tensor structure.

Choose the reflection on the three-vector as the symmetric square of the spin matrix interchanging the two spin slots. Its determinant on the spin slots is $-1$. The internal action exchanges the alternating upper and lower pairs. It follows directly that
$$
 T^I{}_J\longmapsto T^J{}_I .
$$
The minus from the spin alternating tensor cancels the one from exchanging the two commuting ghosts there. The [polarized test](six.log) checks every pair of elementary two-forms. The scalar exchange is $C^I\leftrightarrow C_I^\dagger$ with the colour spaces exchanged. The unitary invariant tensors on two arrows in each direction contract row and column indices by permutations. Thus the only two colour contractions, up to the indicated internal symmetrization, are
$$
 \operatorname{Tr}(C^J C_I^\dagger)\operatorname{Tr}(C^L C_K^\dagger),\qquad
 \operatorname{Tr}(C^J C_I^\dagger C^L C_K^\dagger).
$$
Both are even after contraction with the ghost tensor. For the single trace, cycle the first scalar past the other three and use the symmetry between the two like slots. This proof still applies when the traces become dependent at small rank.

The integrated Ward residual is parity even as a density in the positive volume measure. In the descent it is multiplied by the ordered product of three translation ghosts. That product changes by the determinant $-1$ of the space reflection. Hence the point cocycle must be **odd**. The leading odd invariant cohomology just calculated is zero. Choose each primitive in that same parity sector. Higher weight corrections cannot produce a class by the bounded filtration of [WARD](WARD.md). Field-independent obstructions at ghost number five are absent for the same dimension and even-$w$ count. This completes the restoration to all perturbative orders, including the local differential on arbitrary sources by differentiation.

## 4. Normalization freedom

There is a related test for a first difference of two solutions with the same symmetries. This integrated degree-zero difference descends to point ghost number three. The leading ghost representations now have $(j,[a,b,c])=(3/2,[0,3,0]),(1/2,[1,1,1])$, of combined dimension $328=364-36$. Matter dimension $3/2$ can supply one scalar and one spinor with at most two fundamental or dual indices. Three scalars have integer spin. Thus again there is no invariant point class. A field-independent residual at ghost four and dimension zero, however, **can** be quadratic in $w$. The parity-odd invariant quadratics are spanned by
$$
 \operatorname{Tr}(w_L^2)-\operatorname{Tr}(w_R^2),\qquad
 (\operatorname{Tr}w_L)^2-(\operatorname{Tr}w_R)^2 .
$$
Here $w_L,w_R$ are the two constant shifts. If the residual vanishes, the point primitive and its top component give a shifted equivalence. Thus after fixing the two descent coefficients there is no further infinitesimal invariant ambiguity modulo those equivalences. This is an upper bound, with only one independent polynomial at rank one.

The argument does not calculate the finite conversion from an independently fixed subtraction to the matched quartic of [ABJM](ABJM.md). The $\mathcal N=2$ freedom to prescribe that quartic is larger than the manifestly six-charge freedom calculated here.
