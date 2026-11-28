# Two-loop dimensional integrals with the complete evanescent subgraph retained

This packet evaluates nested two-loop dimensional integrals and their
inner counterterms exactly. It also enumerates the original field-part
graphs needed for the leading three-field-strength source. The integrals
are necessary ingredients of the BMHV calculation. They are **not a
completed value of the physical $Q_2$**: the original source, spinor,
colour and restoring-counterterm sums remain to be evaluated.

The distinction matters already in the following exact result. An open
rank-two evanescent Clifford tensor in the inner subgraph produces the
nonzero finite coefficient **1** after the outer integration and both
subtractions. Replacing that open tensor by its four-dimensional value
before the second loop instead produces zero.

The implementation is [two_loop_masters.py](two_loop_masters.py), with
[complete recorded output](two_loop_masters.json). It imports no
heat-kernel amplitude or numerical one-loop tensor table.

## 1. Normalization and the scalar graph

Use the repository convention $d=4-2\varepsilon$, with an external
four-dimensional Euclidean momentum satisfying $p^2>0$. Every loop
has the measure

\[
\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^{\varepsilon}
\frac{d^d k}{(2\pi)^d}.
\]

The factors $1/(16\pi^2)$ per loop are suppressed in the coefficient
tables below. The scalar denominators are

\[
k^2(k-q)^2q^2(q-p)^2.
\tag{1}
\]

First integrate the $k$ bubble. Its exact coefficient, including its
dependence on the remaining momentum, is

\[
\frac{e^{\gamma_{\rm E}\varepsilon}}{16\pi^2}
\left(\frac{\mu^2}{q^2}\right)^{\varepsilon}
\frac{\Gamma(\varepsilon)\Gamma(1-\varepsilon)^2}
     {\Gamma(2-2\varepsilon)}.
\tag{2}
\]

For general propagator powers, the same Feynman-parameter calculation
gives the exact identity

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^{\varepsilon}
\int\frac{d^d q}{(2\pi)^d}
\frac{1}{(q^2)^a((q-p)^2)^b}\\
&\quad=\frac{e^{\gamma_{\rm E}\varepsilon}(\mu^2)^{\varepsilon}}
                  {16\pi^2}
(p^2)^{2-\varepsilon-a-b}
\frac{\Gamma(a+b-2+\varepsilon)
      \Gamma(2-\varepsilon-a)\Gamma(2-\varepsilon-b)}
     {\Gamma(a)\Gamma(b)\Gamma(4-2\varepsilon-a-b)}.
\end{aligned}
\tag{3}
\]

Applying (3) with $a=1+\varepsilon, b=1$, the exact two-loop integral
of (1) is

\[
\frac{e^{2\gamma_{\rm E}\varepsilon}}{(16\pi^2)^2}
\left(\frac{\mu^2}{p^2}\right)^{2\varepsilon}
\frac{\Gamma(\varepsilon)\Gamma(2\varepsilon)
      \Gamma(1-\varepsilon)^3\Gamma(1-2\varepsilon)}
     {\Gamma(2-2\varepsilon)\Gamma(1+\varepsilon)
      \Gamma(2-3\varepsilon)}.
\tag{4}
\]

The logarithm in the following table means exactly

\[
\log\frac{p^2}{\mu^2}.
\]

All coefficients in (4) are fixed by the displayed Gamma functions.
For the inner counterterm and the final subtraction, the required
Laurent coefficients are:

| Contribution | Coefficient of $1/\varepsilon^2$ | Coefficient of $1/\varepsilon$ | Finite coefficient |
|---|---:|---:|---|
| Bare two-loop graph (4) | $1/2$ | $5/2-\log(p^2/\mu^2)$ | $\log^2(p^2/\mu^2)-5\log(p^2/\mu^2)+19/2-\pi^2/12$ |
| Inner counterterm graph | $-1$ | $-2+\log(p^2/\mu^2)$ | $-\tfrac12\log^2(p^2/\mu^2)+2\log(p^2/\mu^2)-4+\pi^2/12$ |
| Sum before overall subtraction | $-1/2$ | $1/2$ | $\tfrac12\log^2(p^2/\mu^2)-3\log(p^2/\mu^2)+11/2$ |

The inner counterterm is $-1/\varepsilon$ multiplying the **complete
open inner tensor**, inserted into the remaining one-loop graph. Its
finite contribution requires the coefficient of $\varepsilon$ in that
remaining graph. Keeping only its pole would give the wrong two-loop
answer.

The two remaining poles are local. Minimal overall subtraction leaves
the exact scalar finite coefficient

\[
\boxed{
\frac{1}{(16\pi^2)^2}
\left[
\frac12\log^2\frac{p^2}{\mu^2}
-3\log\frac{p^2}{\mu^2}+\frac{11}{2}
\right].}
\tag{5}
\]

## 2. The complete rank-two numerator

Retain both original indices in the numerator $q_Mq_N$. The complete
one-loop formula is

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^{\varepsilon}
\int\frac{d^d q}{(2\pi)^d}
\frac{q_Mq_N}{(q^2)^a((q-p)^2)^b}\\
&=\frac{e^{\gamma_{\rm E}\varepsilon}(\mu^2)^{\varepsilon}}
             {16\pi^2\Gamma(a)\Gamma(b)\Gamma(6-2\varepsilon-a-b)}
\Bigg[
\frac{\delta_{MN}}2 (p^2)^{3-\varepsilon-a-b}
\Gamma(a+b-3+\varepsilon)
\Gamma(3-\varepsilon-a)\Gamma(3-\varepsilon-b)\\
&\hspace{35mm}
+p_Mp_N(p^2)^{2-\varepsilon-a-b}
\Gamma(a+b-2+\varepsilon)
\Gamma(2-\varepsilon-b)\Gamma(4-\varepsilon-a)
\Bigg].
\end{aligned}
\tag{6}
\]

The first term comes from the centered Gaussian second moment. The
second comes from the shifted mean. In particular, for $a=b=1$,
contracting **both** terms with $\delta^{MN}$ gives zero identically,
because the resulting one-loop integral is a scaleless tadpole. The
script checks that Gamma-function identity before taking any Laurent
coefficient.

Multiply (6), at $a=1+\varepsilon, b=1$, by the inner coefficient
in (2). Subtract the complete inner tensor counterterm, namely

\[
-\frac1\varepsilon
\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^{\varepsilon}
\int\frac{d^d q}{(2\pi)^d}
\frac{q_Mq_N}{q^2(q-p)^2}.
\tag{7}
\]

In units $1/(16\pi^2)^2$, the exact coefficients of the resulting
complete tensor are:

| Tensor structure | $1/\varepsilon^2$ | $1/\varepsilon$ | Finite coefficient |
|---|---:|---:|---|
| $p^2\delta_{MN}$ | $1/24$ | $-7/144$ | $-\tfrac1{24}\log^2(p^2/\mu^2)+\tfrac{23}{72}\log(p^2/\mu^2)-\tfrac{619}{864}$ |
| $p_Mp_N$ | $-1/6$ | $1/36$ | $\tfrac16\log^2(p^2/\mu^2)-\tfrac79\log(p^2/\mu^2)+\tfrac{247}{216}$ |

Both pole coefficients are independent of $p^2/\mu^2$, as required
for their local overall counterterms. No external spinor, vector or
colour condition has been used to obtain this tensor identity.

### Independent simultaneous-Gaussian check

Let $a,b,c,d$ here be the four positive Schwinger parameters of the
four denominators in (1), in that order. This use is confined to the
following calculation. The complete quadratic matrix in $(k,q)$ and
its determinant are

\[
\begin{pmatrix}a+b&-b\\-b&b+c+d\end{pmatrix},
\qquad
ab+ac+ad+bc+bd.
\tag{8}
\]

The numerator of the external-momentum exponent is

\[
p^2d(ab+ac+bc).
\tag{9}
\]

Before the parameter integrations, the full $q_Mq_N$ Gaussian moment
is

\[
\frac{a+b}{2(ab+ac+ad+bc+bd)}\delta_{MN}
+\frac{d^2(a+b)^2}{(ab+ac+ad+bc+bd)^2}p_Mp_N.
\tag{10}
\]

The full $k_Mq_N$ moment has coefficients $b$ and $b(a+b)$ in
place of $a+b$ and $(a+b)^2$, respectively. Subtracting one half
of (10) gives a function odd under $a\leftrightarrow b$. The full
parameter measure is invariant under this exchange. Therefore the
integrated $k_Mq_N$ tensor is exactly one half the $q_Mq_N$ tensor.
The code verifies this relation on the unintegrated rational functions.

## 3. Nonzero hatted-momentum finite terms

The physical external momentum has no hatted component. Thus the
complete internal hatted trace of the tensor in (6) is $d-4$ times
its metric coefficient. The inner momentum $q$ still has its full
$d$-dimensional components. Setting its hatted components to zero
at the subgraph stage is incorrect.

With numerator $\hat q^2$, the bare graph and its inner counterterm
have the following coefficients, in units $p^2/(16\pi^2)^2$:

| Contribution | $1/\varepsilon$ | Finite coefficient |
|---|---:|---|
| Bare graph | $1/12$ | $13/24-\tfrac16\log(p^2/\mu^2)$ |
| Inner counterterm graph | $-1/6$ | $-4/9+\tfrac16\log(p^2/\mu^2)$ |
| Sum | $-1/12$ | $7/72$ |

Consequently the completely subtracted finite values are

\[
\boxed{
\frac{7p^2}{72(16\pi^2)^2}
\quad\hbox{for numerator }\hat q^2,}
\tag{11}
\]

\[
\boxed{
\frac{7p^2}{144(16\pi^2)^2}
\quad\hbox{for numerator }\hat k\cdot\hat q.}
\tag{12}
\]

The logarithms cancel only after including the inner counterterm.
Equations (11) and (12) use minimal overall subtraction **after all
internal indices of the contracted operator have been evaluated**.
Renormalizing an open tensor first and subsequently applying a
$\varepsilon$-dependent contraction is a different prescription: the
contraction of a pole counterterm can contain a finite local term. The
file does not identify those prescriptions without that finite term.

## 4. An open Clifford counterterm that contributes after sewing

For the repository sign

\[
\{\hat\gamma^M,\hat\gamma^N\}=-2\hat\\delta^{MN},
\]

let $r$ be the rank of the fully antisymmetrized hatted word, with
antisymmetrization normalized by $1/r!$. Its completely sewn product
is

\[
\boxed{
\hat\gamma^{[M_1}\cdots\hat\gamma^{M_r]}
\hat\gamma_{[M_1}\cdots\hat\gamma_{M_r]}
=(-1)^{r(r+1)/2}
\prod_{j=0}^{r-1}(d-4-j)\,\mathbf1.}
\tag{13}
\]

To prove (13), repeated indices vanish in the antisymmetrized word.
For each ordered tuple of distinct indices, moving the second word
through the first gives $r(r-1)/2$ exchanges. The $r$ squared
Clifford generators supply a further $(-1)^r$. The number of ordered
distinct tuples is the falling factorial in (13). This establishes the
polynomial identity for every integer hatted dimension and hence as
the dimensional polynomial. The code independently checks it by exact
blade multiplication, with no call to the root Clifford implementation.

In particular,

\[
\hat\gamma^{[M}\hat\gamma^{N]}
\hat\gamma_{[M}\hat\gamma_{N]}
=(d-4)-(d-4)^2
=-2\varepsilon-4\varepsilon^2.
\tag{14}
\]

Consider the scalar graph (4) with the first antisymmetrized word left
open by the inner subgraph and the second supplied by the outer
contraction. The inner counterterm is the same open word multiplied
by $-1/\varepsilon$; it is not zero. Multiplying the scalar rows in
Section 1 by (14) gives:

| Contribution | $1/\varepsilon$ | Finite coefficient |
|---|---:|---|
| Bare graph with sewn rank-two word | $-1$ | $2\log(p^2/\mu^2)-7$ |
| Open-word inner counterterm graph | $2$ | $8-2\log(p^2/\mu^2)$ |
| Sum | $1$ | $1$ |

The final finite contribution is exactly

\[
\boxed{\frac{\mathbf1}{(16\pi^2)^2}.}
\tag{15}
\]

For every rank $r\ge1$, the same calculation gives the exact prepared
pole and finite coefficients

\[
\frac{(-1)^{r(r+1)/2+r}(r-1)!}{(16\pi^2)^2}
\left[
-\frac1\varepsilon+1-2\sum_{j=1}^{r-1}\frac1j
\right]\mathbf1.
\tag{16}
\]

The finite coefficients for ranks one through six are, respectively,

\[
1,\quad1,\quad4,\quad-16,\quad-76,\quad428.
\tag{17}
\]

The exact all-rank formula is proved from (13), rather than inferred
from these examples. These are coefficients of the specified nested
integral and counterterm prescription. No claim identifies them with
the full $Q_2$ coefficient of any SYM operator without its original
vertex and colour factors.

## 5. The actual field-part source census

[two_loop_census.py](two_loop_census.py) and its
[full output](two_loop_census.json) enumerate the field-part channel

\[
E_{\mathfrak f\mathfrak f\mathfrak f},\qquad
\Delta_0\otimes
\mathfrak f\mathfrak f\mathfrak f
\quad\longrightarrow\quad\Lambda,V.
\tag{18}
\]

All three placements of $E_{\mathfrak f}$ and every linear/nonlinear
source choice are retained. The ordinary vertex list contains the
gaugino–gluon, three-gluon, four-gluon and ghost–gluon vertices. Each
external gaugino and vector index is unrestricted. Every original
Majorana field occurrence is a separately labelled Grassmann slot.
No planar colour restriction or on-shell momentum condition is used.

At two loops with two external fields, the valence and Euler identities
fix the coupling degree. If $r$ source factors use their nonlinear
term, the direct family obeys

\[
r+V_3+2V_4=3.
\tag{19}
\]

For the double insertion, $\Delta_0$ already supplies one power of
$g$, and the remaining vertices obey

\[
r+V_3+2V_4=2.
\tag{20}
\]

Thus this two-field channel is exactly of degree $g^3$. Equations
(19) and (20) produce 132 direct and 19 double-insertion source/vertex
families. The complete labelled attachment counts are:

| Classification | Direct source variation | Double insertion | Total |
|---|---:|---:|---:|
| Compatible labelled attachments | 76,320 | 8,820 | 85,140 |
| Disconnected | 16,353 | 6,444 | 22,797 |
| Connected but one-particle reducible | 40,332 | 2,088 | 42,420 |
| One-particle irreducible with a massless tadpole | 2,025 | 0 | 2,025 |
| Tadpole-free one-particle irreducible | 17,610 | 288 | 17,898 |

The last row contains **306 species-labelled skeletons** in **82
source/vertex families**. Every skeleton records a representative
slot pairing, its Grassmann sign, and every proper one-loop,
one-particle-irreducible candidate ultraviolet subgraph, including
subgraphs through the composite source. Nonlinear sources, quartic
vertices and ghost loops all survive this species-level enumeration.

These are labelled Wick-contraction counts. Vertex factorials, colour
symmetry factors and graph automorphism divisions have not been
applied; the numbers are not amplitude coefficients. A candidate
ultraviolet subgraph can subsequently vanish after its exact numerator
sum. Every massless tadpole is recorded before being excluded by its
scaleless dimensional integral.

The remaining steps for a complete physical $Q_2$ are the original
numerator sums, all open evanescent one-loop counterterms, the primitive
two-loop integrals beyond the nested masters above, finite symmetry
restoration, and the complete antifield/source sector. Neither (15) nor
the existing heat-kernel fan calculation substitutes for those steps.

## 6. Verification and references

Run from the repository root:

```bash
python stage28/two_loop_masters.py
python stage28/two_loop_census.py
```

The master certificate passes **544 exact checks**. Its Gamma-function
expansion is obtained by a rational recurrence and the power-series
identity for $\log\Gamma(1+\varepsilon)$; no floating-point values are
fitted. It independently checks the Schwinger matrix, the complete
tensor trace, locality of every remaining pole, the cancellation of
nonlocal finite logarithms in the evanescent channels, and the Clifford
formula. The census passes **11 grouped checks** and records every
candidate graph rather than only its counts.

The need to keep singular evanescent counterterms and their lower-loop
insertions is part of the two-loop BMHV action-principle methodology in
[Bélusca-Maïto et al., arXiv:2109.11042](https://arxiv.org/abs/2109.11042).
The finite physical effect of evanescent operator renormalization is
also discussed in
[Dugan–Grinstein, Phys. Lett. B 256 (1991) 239](https://doi.org/10.1016/0370-2693(91)90680-O).
The formulas and exact values in this packet are derived above;
they are not numerical imports from either reference.
