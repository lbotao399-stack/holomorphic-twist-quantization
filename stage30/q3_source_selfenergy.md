# An original three-loop source family, with every proper forest

This calculation evaluates an actual family of original gauge-multiplet
graphs contributing to the ordinary insertion of
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\).  The external fields are
\(\Lambda^C_c(p),\Lambda^D_d(-p)\), with \(p^2>0\).  The two output
Majorana indices and the full barred and hatted momentum remain open.
The operator insertion has zero total momentum; this is an explicit
kinematic restriction on the evaluated ordinary-source family, not a
result for arbitrary momentum flowing through the source.  No physical external
polarization, field equation, or reduced propagator is used.

Start with the original one-loop source triangle in
[Stage 29](../stage29/source_pole.md).  Insert a total of two complete
one-loop Majorana self-energies on its two fermion lines.  The three
distributions are two on the first line, one on each line, and two on the
second line.  All three have been evaluated through the finite term,
including all their proper ultraviolet counterterms.  The result is
order \(g^6\), at three loops.

This is a contribution to the ordinary source data required by the
three-loop Ward recursion.  It is not the complete \(Q_3\): the other
ordinary-source graphs, action-breaking insertions, classical partners,
finite symmetry-restoring insertions, and current matching must also be
calculated.  In particular the three-loop expression in this note has
nonlocal logarithms, which cannot be assigned to a local supercharge
without the remaining Ward terms.

## 1. Original self-energy and its sign after sewing

Use the original negative Clifford convention and the action weight
\(\exp(S/\hbar)\).  The propagator and the complete amputated one-loop
self-energy are, with the original structure constants \(F_{Axy}\),

\[
\begin{aligned}
\langle\Lambda^A(k)\Lambda^B(-k)^T\rangle
&=-i\delta^{AB}\frac{\slashed k C_d^{-1}}{k^2},\\
\Gamma^{(1)}_{\Lambda^A\Lambda^B}(k,-k)
&=-\frac{ig^2}{16\pi^2}\sum_{x,y}F_{Axy}F_{Bxy}
 (1-\epsilon) C_d\slashed k\,
 e^{\gamma_{\mathrm E}\epsilon}
 \left(\frac{\mu^2}{k^2}\right)^\epsilon
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}.
\end{aligned}
\tag{1}
\]

Here \(d=4-2\epsilon\), and \(\slashed k\) contains both parts of
the momentum.  Equation (1), including its Majorana factor, was derived
from the original action in
[the complete open self-energy calculation](../stage28/chiral_open_selfenergy.md).
It is not inferred from a barred external-state value.

The exact sewing is

\[
\left(-i\frac{\slashed k C_d^{-1}}{k^2}\right)
(-i C_d\slashed k)
\left(-i\frac{\slashed k C_d^{-1}}{k^2}\right)
=-i\frac{\slashed k C_d^{-1}}{k^2},
\tag{2}
\]

because \(\slashed k^2=-k^2\).  Thus every self-energy multiplies the
original fermion propagator by the positive scalar factor in the second
line of (1), with its colour contraction.  Its strict pole counterterm
multiplies that propagator by
\(-g^2\sum_{x,y}F_{Axy}F_{Bxy}/(16\pi^2\epsilon)\).
Successive insertions have no extra factorial: they are ordered vertices
on an original propagator.  This follows directly by expanding the
inverse quadratic kernel, and is also checked by the open matrix sewing.

The executable verifies (2) as a polynomial in every momentum component
with all open matrix entries, using one and three auxiliary hatted
directions.  These matrix identities check the formal Clifford proof;
they do not assign an integer value to the continued hatted dimension.

## 2. Complete proper-subgraph census

Each original self-energy consists of a parallel fermion and vector
between two cubic vertices.  With two insertions, the full graph has six
fermion edges, three vector edges, and seven vertices including the
source.  Its loop number is \(9-7+1=3\).

For each of the three placements, the program checks all \(2^9-1=511\)
nonempty edge subsets.  An ultraviolet subgraph must be connected, remain
connected after removal of any one of its edges, and have nonnegative
superficial degree.  There are exactly two proper subgraphs meeting these
conditions: the two original self-energy bubbles.  Each has one fermion
edge, one vector edge, and degree \(4-1-2=1\).  Its actual local pole is
the full momentum-linear kinetic tensor in (1).

Any proper cycle containing the source but omitting at least one bubble
vector has negative degree.  A connected collection of different
self-energy bubbles joined only by a fermion segment has a bridge and is
not one-particle irreducible.  Consequently each placement has exactly
four proper forests: no bubble, the first bubble, the second bubble, and
both bubbles.  The complete three-placement calculation has twelve.

The same argument works with \(n-1\) self-energies: there are \(n\)
distributions between the two original fermion lines, and
\(2^{n-1}\) proper forests per distribution.  These statements concern
this specified family, not every \(n\)-loop topology of the theory.

## 3. Exact outer tensor integration

After integrating \(r\) uncontracted self-energy bubbles, the remaining
outer tensor has the original denominators
\((k^2)^{2+r\epsilon}(k-p)^2\).  It is exactly

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\mathrm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{k_Nk_P}{(k^2)^{2+r\epsilon}(k-p)^2}\\
&=\frac{e^{\gamma_{\mathrm E}\epsilon}(\mu^2)^\epsilon
                 (p^2)^{-(r+1)\epsilon}}
 {16\pi^2\Gamma(2+r\epsilon)\Gamma(3-(r+2)\epsilon)}
 \Bigg[
 \frac{\delta_{NP}}2\Gamma((r+1)\epsilon)
       \Gamma(2-\epsilon)\Gamma(1-(r+1)\epsilon)\\
&\hspace{130pt}
 +\frac{p_Np_P}{p^2}\Gamma(1+(r+1)\epsilon)
       \Gamma(1-\epsilon)\Gamma(2-(r+1)\epsilon)
 \Bigg].
\end{aligned}
\tag{3}
\]

To derive (3), use one Feynman parameter and shift
\(k=\ell+(1-x)p\).  The two surviving numerators are
\(\ell_N\ell_P\) and \((1-x)^2p_Np_P\).  Their exact beta integrals
are respectively

\[
\frac{\Gamma(2-\epsilon)\Gamma(1-(r+1)\epsilon)}
     {\Gamma(3-(r+2)\epsilon)},
\qquad
\frac{\Gamma(1-\epsilon)\Gamma(2-(r+1)\epsilon)}
     {\Gamma(3-(r+2)\epsilon)}.
\]

The Gaussian tensor integral supplies the factor \(1/2\) in the metric
term.  Contracting (3) with the full \(\delta^{NP}\) exactly reproduces
the ordinary scalar bubble with first propagator power \(1+r\epsilon\).
The certificate proves that gamma-recurrence identity independently.

No auxiliary infrared mass is used.  For fixed finite \(r\), the
integrals have a nonempty convergence interval near positive
\(\epsilon=0\), with \(p^2>0\); their meromorphic continuation defines
the Laurent coefficients.

## 4. Evaluated complete forest sum at three loops

For any one distribution of \(n-1\) self-energies, the complete tensor
after all proper pole subtractions, in units
\((16\pi^2)^{-n}\), is

\[
\begin{aligned}
&\sum_{r=0}^{n-1}\binom{n-1}{r}
\frac{(-1)^{n-1-r}}{\epsilon^{n-1-r}}
e^{(r+1)\gamma_{\mathrm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^{(r+1)\epsilon}
\left[
\frac{(1-\epsilon)\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}
\right]^r\\
&\quad\times
\frac{1}{\Gamma(2+r\epsilon)\Gamma(3-(r+2)\epsilon)}
\Bigg[
\frac{\delta_{NP}}2\Gamma((r+1)\epsilon)
\Gamma(2-\epsilon)\Gamma(1-(r+1)\epsilon)\\
&\hspace{150pt}
+\frac{p_Np_P}{p^2}\Gamma(1+(r+1)\epsilon)
\Gamma(1-\epsilon)\Gamma(2-(r+1)\epsilon)
\Bigg].
\end{aligned}
\tag{4}
\]

For \(n=3\), the three summands represent respectively the double
counterterm forest, the sum of the two single-counterterm forests, and
the unsubtracted graph.  The following table gives every coefficient
through epsilon degree zero:

| Laurent power | Coefficient of \(\delta_{NP}\) | Coefficient of \(p_Np_P/p^2\) |
| --- | --- | --- |
| \(\epsilon^{-3}\) | \(1/12\) | \(0\) |
| \(\epsilon^{-2}\) | \(1/24\) | \(0\) |
| \(\epsilon^{-1}\) | \(-1/16\) | \(0\) |
| \(\epsilon^0\) | \(-\log^3(p^2/\mu^2)/12+3\log^2(p^2/\mu^2)/8-9\log(p^2/\mu^2)/8+91/96+\zeta(3)/6\) | \(\log^2(p^2/\mu^2)/2-\log(p^2/\mu^2)/2+3/4\) |

The \(p_Np_P/p^2\) poles cancel in the full forest sum.  All metric
poles are independent of \(p\).  Both facts are required by local source
renormalization.  Positive epsilon coefficients of the original
self-energy have been retained to the depth required by the double and
triple poles; discarding them changes the finite result.

## 5. Complete original colour and spinor factors

Contract the two indices in (4) with the original source triangle tensor

\[
\sum_M
[e_{\bar\lambda_{\dot a}}^T\gamma_N\gamma_M]_c
[e_{\bar\lambda_{\dot b}}^T\gamma_P\gamma_M]_d.
\tag{5}
\]

The rows in (5) are the original local source embeddings.  The two
output columns are complete Majorana spinors.  The sixteen original
outer contractions sum to coefficient \(+1\) for the direct ordered
colour and \(-1\) for the exchanged external fermions.  Their literal
Grassmann permutations are preserved in the new certificate.

For the direct ordering, the complete three-placement colour factor is

\[
\begin{aligned}
\sum_{U,V,m,x,y,z,t}\Big[
&F_{Axy}F_{Uxy}F_{Uzt}F_{Vzt}F_{VCm}F_{BDm}\\
+{}&F_{Axy}F_{Uxy}F_{Bzt}F_{Vzt}F_{UCm}F_{VDm}\\
+{}&F_{Bxy}F_{Uxy}F_{Uzt}F_{Vzt}F_{ACm}F_{VDm}
\Big].
\end{aligned}
\tag{6}
\]

The crossed term has a minus sign, has \(C,D\) exchanged everywhere
in (6), and has \(c,d\) exchanged in (5).  These operations specify all
six colour tensors and both complete spinor orderings.  Multiply by
\(g^6/(16\pi^2)^3\) and the entries of the table to recover the entire
three-loop family.  No quadratic Casimir has been substituted for the
six original structure constants.  As a separate normalization check,
all 81 external-colour assignments for \(\mathfrak{su}(2)\) give the
same multiplier four for each placement and twelve for their sum.

## 6. Strict subtraction in the regular open hatted basis

The metric-contracted tensor in (5) contains an explicit dimensional
factor.  Before the overall pole is subtracted its exact decomposition is

\[
\begin{aligned}
&\sum_{M,N}
[e_{\bar\lambda_{\dot a}}^T\gamma_N\gamma_M]_c
[e_{\bar\lambda_{\dot b}}^T\gamma_N\gamma_M]_d\\
={}&\sum_{\mu,\nu}
[e_{\bar\lambda_{\dot a}}^T\bar\gamma_\nu\bar\gamma_\mu]_c
[e_{\bar\lambda_{\dot b}}^T\bar\gamma_\nu\bar\gamma_\mu]_d\\
&+2\sum_{\mu,m}
[e_{\bar\lambda_{\dot a}}^T\bar\gamma_\mu\hat\gamma_m]_c
[e_{\bar\lambda_{\dot b}}^T\bar\gamma_\mu\hat\gamma_m]_d\\
&+\sum_{m,n}
[e_{\bar\lambda_{\dot a}}^T\hat\gamma_{[n}\hat\gamma_{m]}]_c
[e_{\bar\lambda_{\dot b}}^T\hat\gamma_{[n}\hat\gamma_{m]}]_d\\
&-2\epsilon
[e_{\bar\lambda_{\dot a}}^T]_c
[e_{\bar\lambda_{\dot b}}^T]_d.
\end{aligned}
\tag{7}
\]

The first three lines on the right are the regular barred, mixed, and
open rank-two hatted tensors.  None is removed.  The last line is a
separate scalar tensor with a known coefficient \(-2\epsilon\).

Consequently the scalar tensor has poles

\[
(-2\epsilon)
\left(\frac1{12\epsilon^3}+\frac1{24\epsilon^2}
      -\frac1{16\epsilon}\right)
=-\frac1{6\epsilon^2}-\frac1{12\epsilon}+\frac18.
\tag{8}
\]

After strict subtraction in this regular open basis, its finite
coefficient is therefore **\(1/8\)**.  The first three tensors in (7)
have the finite metric coefficient in the table.  The tensor
\(\sum_M[e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_M]_c
[e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_M]_d/p^2\)
has the finite momentum coefficient in the table.

At one loop the same derivation gives the scalar contribution
\((-2\epsilon)/(4\epsilon)=-1/2\), reproducing the independently
calculated finite scalar term generated by the original ordinary-source
pole numerator.  This check fixes the open-basis
convention; it does not assign a continuation to a terminal state tensor.

## 7. Closed finite coefficients for the original family at every loop

Equation (4) evaluates the complete family at arbitrary finite loop
order.  Its finite coefficients can also be written as finite factorial
sums.  This gives an additional independent check through four loops.

For the metric coefficient, the finite sum is

\[
\begin{aligned}
&\frac{(n-1)!}{4}
\sum_{a=0}^{\lfloor n/2\rfloor}\sum_{b=0}^{n-2a}
\frac{\bigl(1-\log(p^2/\mu^2)\bigr)^{n-2a-b}}
     {(n-2a-b)!\,2^b}\\
&\quad+\frac{(-1)^{n-1}}{4n}
\sum_{\substack{m_1,\ldots,m_n\geq0\\
                 m_1+2m_2+\cdots+nm_n=n}}
\frac{2^{-m_1}}{m_1!}
\prod_{k=2}^{n}\frac1{m_k!}
\left[
\frac{2+2^{-k}-2^k+
       \bigl(2^k-(-1)^k-3\bigr)\zeta(k)}{k}
\right]^{m_k}.
\end{aligned}
\tag{9}
\]

For the momentum coefficient it is

\[
\frac{(n-1)!}{2}
\sum_{a=0}^{n-1}\sum_{b=0}^{n-1-a}
\frac{(-1)^a\bigl(1-\log(p^2/\mu^2)\bigr)^{n-1-a-b}}
     {(n-1-a-b)!\,2^b}.
\tag{10}
\]

To prove (9), multiply the unsubtracted \(r\)-bubble metric term by
\(4(r+1)\epsilon^{r+1}\).  Every coefficient of epsilon degree \(j\)
is a polynomial in \(r\) of degree at most \(j\), by the exact
\(\log\Gamma(1+z)\) expansion and the elementary shifted gamma factors.
Divide that polynomial by \(r+1\).  The binomial forest sum annihilates
the polynomial quotient through every pole degree.  Its remainder is
the value at \(r=-1\), whose exact generating function is

\[
\frac{2(1-2\epsilon)\Gamma(1-2\epsilon)}
 {(1-\epsilon)^2(2-\epsilon)
  \Gamma(1+\epsilon)\Gamma(1-\epsilon)^3}.
\tag{11}
\]

Its constant coefficient is one.  Its coefficients through degree three
are

\[
1,\qquad \frac12,\qquad -\frac34,
\qquad -\frac{19}{8}+2\zeta(3).
\]

The exact binomial identity is

\[
\sum_{r=0}^{n-1}(-1)^{n-1-r}\binom{n-1}{r}\frac1{r+1}
=\int_0^1(x-1)^{n-1}\,dx=\frac{(-1)^{n-1}}n.
\tag{12}
\]

For the finite metric term the quotient has degree \(n-1\), and only
its leading coefficient survives.  Those leading coefficients are
generated by
\(\exp[(1-\log(p^2/\mu^2))x]/[(1-x^2)(1-x/2)]\).
Expanding the two geometric series and the exponential gives the first
line of (9).  Expanding the logarithm of (11) gives its finite partition
sum.  The same argument for the momentum tensor uses
\(\exp[(1-\log(p^2/\mu^2))x]/[(1+x)(1-x/2)]\), giving (10).
All its pole terms vanish by the same binomial identity.

Thus the all-loop result is a proved identity of the specified original
graph family.  It is not inferred from a list of low-loop coefficients.

## 8. Reproduction and limits

```bash
python stage30/q3_source_selfenergy.py --check
```

The certificate contains all three original multigraphs, all their
one-particle-irreducible edge subsets, the twelve proper forests, the
sixteen original outer Majorana contraction records, the full open
sewing checks, the complete colour check, every individual forest term
through the finite coefficient, and independent agreement between the
meromorphic Gamma-function calculation and (9)-(10) through four loops.

The full general-theory three-loop Ward operation still requires all
other contributions in
[the original recovery equation](../stage28/recovery.md).  The present
family provides evaluated ordinary-source data with its actual original
vertices, spinors, colour factors, and pole subtractions.  It does not
provide an uncomputed supersymmetry-breaking numerator or identify a
complete physical \(Q_3\).
