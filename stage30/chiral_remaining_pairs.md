# The four remaining undifferentiated gaugeless matter-pair inputs

Keep the original source flavours \(i,j\) open.  For

\[
W=\sum_i\ell_i\phi^i+\frac12\sum_{i,j}m_{ij}\phi^i\phi^j
 +\frac16\sum_{i,j,k}y_{ijk}\phi^i\phi^j\phi^k,
\]

the original one-loop calculation gives the following **complete local
coefficients without external hatted tensors**, in the previously fixed
gaugeless source prescription:

\[
\boxed{s_1(\phi^i\psi_-^j)=0,\qquad
s_1(\psi_-^i\psi_-^j)=0.}
\tag{1}
\]

The two nonzero operations are

\[
\boxed{\begin{aligned}
&s_1\!\left[\phi^i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]
\\
&=\frac{i\sqrt2}{96\pi^2}\Bigg\{
\sum_{m,n}\Bigg[
2\left(m_{im}+\bar m^{im}
 +\sum_r y_{rim}\phi^r+\sum_r\bar y^{rim}\bar\phi_r\right)
\left(m_{mn}+\bar m^{mn}
 +\sum_s y_{smn}\phi^s+\sum_s\bar y^{smn}\bar\phi_s\right)
\left(m_{nj}+\bar m^{nj}
 +\sum_t y_{tnj}\phi^t+\sum_t\bar y^{tnj}\bar\phi_t\right)
\\
&\hspace{1cm}
-3\left(m_{im}+\sum_r y_{rim}\phi^r\right)
  \left(m_{mn}+\sum_s y_{smn}\phi^s\right)
  \left(m_{nj}+\sum_t y_{tnj}\phi^t\right)
\\
&\hspace{1cm}
+3\left(\bar m^{im}+\sum_r\bar y^{rim}\bar\phi_r\right)
  \left(m_{mn}+\sum_s y_{smn}\phi^s\right)
  \left(\bar m^{nj}+\sum_t\bar y^{tnj}\bar\phi_t\right)
\Bigg]
\\
&\hspace{1cm}
-\sum_k\left(y_{ijk}\bar\partial^2\phi^k
                  +\bar y^{ijk}\bar\partial^2\bar\phi_k\right)
\Bigg\},
\end{aligned}}
\tag{2}
\]

and

\[
\boxed{\begin{aligned}
&s_1\!\left[\psi_-^i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]
\\
&=\frac{i\sqrt2}{96\pi^2}\Bigg\{
\sum_k y_{ijk}\bar\partial^2\psi_-^k
\\
&\quad+\sum_{m,n,k}\Bigg[
y_{jkn}\Bigg(
3\left(m_{im}+\sum_r y_{rim}\phi^r\right)
 \left(m_{mn}+\sum_s y_{smn}\phi^s\right)
\\
&\hspace{3.1cm}
-2\left(m_{im}+\bar m^{im}
       +\sum_r y_{rim}\phi^r+\sum_r\bar y^{rim}\bar\phi_r\right)
   \left(m_{mn}+\bar m^{mn}
       +\sum_s y_{smn}\phi^s+\sum_s\bar y^{smn}\bar\phi_s\right)
\Bigg)
\\
&\qquad+y_{ikn}\Bigg(
3\left(m_{jm}+\sum_r y_{rjm}\phi^r\right)
 \left(m_{mn}+\sum_s y_{smn}\phi^s\right)
\\
&\hspace{3.1cm}
-2\left(m_{jm}+\bar m^{jm}
       +\sum_r y_{rjm}\phi^r+\sum_r\bar y^{rjm}\bar\phi_r\right)
   \left(m_{mn}+\bar m^{mn}
       +\sum_s y_{smn}\phi^s+\sum_s\bar y^{smn}\bar\phi_s\right)
\Bigg)
\\
&\qquad+y_{kmn}
 \left(m_{im}-2\bar m^{im}
      +\sum_r y_{rim}\phi^r-2\sum_r\bar y^{rim}\bar\phi_r\right)
 \left(m_{jn}+\bar m^{jn}
      +\sum_s y_{sjn}\phi^s+\sum_s\bar y^{sjn}\bar\phi_s\right)
\Bigg]\psi_-^k\Bigg\}.
\end{aligned}}
\tag{3}
\]

Here \(\bar\partial^2\) contracts the original four barred derivative
directions.  The flavour products in (2) and (3) retain their displayed
order.  No two mass or scalar-background matrices are assumed to
commute.  All auxiliary fields, original Majorana spinors, and source
antifields remain in the calculation.  The linear superpotential
couplings have one dynamical leg and cannot enter a one-particle-
irreducible source loop.

The convention is strict subtraction of the original source and
classical-partner poles, the previously calculated finite bulk
restoration, and zero independent homogeneous finite source or partner
terms.  In particular, (2) includes a constant mass-cubed contact when
the cubic couplings vanish.  This is a result in that composite-source
prescription, not a normalization-independent assertion about a
physical charge.  The complete continued kernels are not equal to
(1)--(3): their nonzero hatted terms are retained below.

## 1. Original scalar-background calculation

The two original fermion bilinear insertions are

\[
\begin{aligned}
&\frac12\sum_{a,b}
 \left(m_{ab}+\sum_r y_{rab}\phi^r\right)
 \Psi^{aT}C_d\frac{1+\gamma_5}{2}\Psi^b,\\
&-\frac12\sum_{a,b}
 \left(\bar m^{ab}+\sum_r\bar y^{rab}\bar\phi_r\right)
 \Psi_a^TC_d\frac{1-\gamma_5}{2}\Psi_b.
\end{aligned}
\tag{4}
\]

The corresponding original auxiliary insertions are
\(m_{ab}F^a\phi^b\) and
\(\bar m^{ab}\bar F_a\bar\phi_b\), together with their
scalar-background derivatives.  Their propagator is the original
\(\langle F^a\bar F_b\rangle=-\delta^a_b\), not a scalar
propagator obtained by solving an auxiliary equation.

For \(\phi^i\psi_+^j\), the executable enumerates twenty original
families: either original mass derivative-breaking insertion and two
insertions chosen from the two fermion bilinears and two auxiliary
bilinears.  All cyclic placements, vertex halves, Majorana reversals,
and source-first Wick signs are included.  Every family has zero
ordinary pole after its full angular contraction.

The eight ordered mass coefficients of the resulting scalar output
are as follows.  A sum over \(m,n\) is understood within each row.
Each entry multiplies \(i\sqrt2/(16\pi^2)\).

| Original ordered mass product | Finite coefficient |
|---|---:|
| \(m_{im}m_{mn}m_{nj}\) | \(-1/6\) |
| \(m_{im}m_{mn}\bar m^{nj}\) | \(1/3\) |
| \(m_{im}\bar m^{mn}m_{nj}\) | \(1/3\) |
| \(\bar m^{im}m_{mn}m_{nj}\) | \(1/3\) |
| \(m_{im}\bar m^{mn}\bar m^{nj}\) | \(1/3\) |
| \(\bar m^{im}\bar m^{mn}m_{nj}\) | \(1/3\) |
| \(\bar m^{im}\bar m^{mn}\bar m^{nj}\) | \(1/3\) |
| \(\bar m^{im}m_{mn}\bar m^{nj}\) | \(5/6\) |

For example, the original holomorphic derivative breaking with one
holomorphic and one antiholomorphic auxiliary mass gives \(+1/2\)
to the \(\bar m^{im}m_{mn}m_{nj}\) row.  Its original fermion
cycles give \(-1/6\), so the sum is \(+1/3\).  The analogous
antiholomorphic breaking and auxiliary cycle gives \(+1/2\) to
the last row; its fermion cycles give \(+1/3\), so the sum is
\(+5/6\).  Omitting the auxiliary propagator changes both answers.

Replacing each displayed mass by its actual bilinear coefficient in
(4) generates all zero-derivative scalar outputs in (2).  This
replacement is the literal selection of an external scalar at an
original vertex.  It does not replace any auxiliary field or use a
field equation.  Repeating the calculation with source
\(\phi^i\psi_-^j\) gives zero for every complete output tensor.

The local numerator contains a single repeated hatted loop vector.
The complete hatted identities used are

\[
(\hat k_M\Gamma^M)^2=-\hat k^2\mathbf1,
\qquad
(\hat k_M\Gamma^M)^4=(\hat k^2)^2\mathbf1.
\tag{5}
\]

Odd constant-to-constant words vanish by the original symmetric
hatted charge form.  Even open words in this calculation are complete
identity matrices on the original output row.  No open word is
replaced by a trace.  The same reduction is not applied to an open
subgraph at arbitrary external momentum.

## 2. Ordinary covariance, the actual partner, and radial normalization

Independently, expand the original ordinary source
\(\psi_-^i\psi_+^j\) with three fermion bilinear insertions.
Before the common ultraviolet radial pole, its angular coefficients
are

\[
\begin{array}{c|c}
\text{ordered mass product}&\text{exact angular coefficient}\\ \hline
\sum_{m,n}m_{im}m_{mn}m_{nj}
 &\displaystyle\frac{(-2\epsilon)(2-2\epsilon)}
 {(4-2\epsilon)(6-2\epsilon)}\\[4pt]
\text{each of the six middle rows of the preceding table}
 &\displaystyle\frac{8\epsilon}{(4-2\epsilon)(6-2\epsilon)}\\[4pt]
\sum_{m,n}\bar m^{im}m_{mn}\bar m^{nj}
 &\displaystyle\frac{24}{(4-2\epsilon)(6-2\epsilon)}.
\end{array}
\tag{6}
\]

The coefficients of \(\epsilon\) in (6) are respectively
\(-1/6,1/3,5/6\).  Only the last row has a nonzero ordinary
pole.  Its full background coefficient is

\[
\frac1{16\pi^2\epsilon}\sum_{m,n}
\left(\bar m^{im}+\sum_r\bar y^{rim}\bar\phi_r\right)
\left(m_{mn}+\sum_s y_{smn}\phi^s\right)
\left(\bar m^{nj}+\sum_t\bar y^{tnj}\bar\phi_t\right).
\tag{7}
\]

The \(5/6\) in (6) is an angular, local dimensional coefficient.
It is not the complete finite ordinary covariance after an arbitrary
infrared modification of its radial integral.  A nonzero pole also
multiplies that radial integral's finite part.  For instance, replacing
four individual denominators by massive denominators changes the
finite radial factor multiplying the last row.  Reading a source
coefficient from that covariance alone would be incorrect.

The actual classical partner is

\[
\begin{aligned}
Q_0\!\left[\phi^i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]
={}&-i\sqrt2\psi_-^i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\\
&-i\sqrt2\phi^i\left(
\bar\ell^j+\sum_m\bar m^{jm}\bar\phi_m
 +\frac12\sum_{m,n}\bar y^{jmn}\bar\phi_m\bar\phi_n\right).
\end{aligned}
\tag{8}
\]

In \((\Gamma^{(1)},\mathcal O)+(S,R^{(1)}\mathcal O)
-R^{(1)}(S,\mathcal O)\), the scalar/auxiliary contraction of the
second line in (8) has the negative of the pole (7).  Its numerator
contains no hatted angular trace.  To separate ultraviolet and finite
radial terms, subtract the same reference ultraviolet radial
integrand from the two original graphs.  The common reference integral
then multiplies \(+1\) and \(-1\) times precisely (7); its pole
and finite remainder cancel.  The remaining dimensional difference is

\[
\lim_{\epsilon\to0}\frac1\epsilon
\left[\frac{24}{(4-2\epsilon)(6-2\epsilon)}-1\right]
=\frac56.
\tag{9}
\]

This common ultraviolet subtraction is only a way to display the
recovery identity.  The primary calculation in Section 1 uses the
original breaking graphs themselves.  Every surviving original
breaking family is of order \(\epsilon\) after angular contraction;
its local finite answer therefore uses only the ultraviolet radial
residue.  Finite changes in a radial infrared reference cannot alter
it.  The ultraviolet-convergent differences retain the ordinary Ward
companions and cancel in the recovery sum.  One must not introduce
different infrared denominator replacements and then omit the
additional Ward companions of those replacements.  No massless
scaleless integral is assigned a finite value in this calculation.

The source antifield in (8) also gives a bulk auxiliary self-energy
term.  The ordinary partner with its two antiscalars gives the same
full scalar bubble, including masses, while retaining the external
\(\phi^i\).  Their contraction factor is
\((1/2)(1/2)\,2=1/2\).  They cancel before Laurent expansion.
Thus neither an uncomputed \(\phi F\) term nor a finite nonlocal
auxiliary remainder has been removed from (2).

## 3. The mixed fermion source

For the original ordered source \(\psi_-^i\psi_+^j\), seven
primitive families contribute: the three-fermion breaking with two
fermion bilinears, and either mass derivative breaking with the
holomorphic Yukawa and one fermion bilinear.  The complete output has
only the original \(\psi_-^k\) row.  There are twelve independent
open-flavour coefficients, with common factor
\(i\sqrt2/(16\pi^2)\):

| Original coefficient multiplying \(\psi_-^k\), summed over \(m,n\) | Finite coefficient |
|---|---:|
| \(m_{im}m_{jn}y_{kmn}\) | \(1/6\) |
| \(m_{im}m_{mn}y_{jkn}\) | \(1/6\) |
| \(m_{jm}m_{mn}y_{ikn}\) | \(1/6\) |
| \(m_{im}\bar m^{mn}y_{jkn}\) | \(-1/3\) |
| \(m_{jm}\bar m^{mn}y_{ikn}\) | \(-1/3\) |
| \(\bar m^{im}m_{mn}y_{jkn}\) | \(-1/3\) |
| \(\bar m^{jm}m_{mn}y_{ikn}\) | \(-1/3\) |
| \(\bar m^{im}m_{jn}y_{kmn}\) | \(-1/3\) |
| \(m_{im}\bar m^{jn}y_{kmn}\) | \(1/6\) |
| \(\bar m^{im}\bar m^{mn}y_{jkn}\) | \(-1/3\) |
| \(\bar m^{jm}\bar m^{mn}y_{ikn}\) | \(-1/3\) |
| \(\bar m^{im}\bar m^{jn}y_{kmn}\) | \(-1/3\) |

Their full scalar-background expansion is the polynomial in (3).
Every family again has zero ordinary pole.  For source
\(\psi_-^i\psi_-^j\), all complete background tensors vanish.

An independent recovery uses the actual partner

\[
\begin{aligned}
Q_0\!\left[\psi_-^i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]
=i\sqrt2\left(
\bar\ell^j+\sum_m\bar m^{jm}\bar\phi_m
 +\frac12\sum_{m,n}\bar y^{jmn}\bar\phi_m\bar\phi_n\right)
\psi_-^i.
\end{aligned}
\tag{10}
\]

Applying \(Q_0\phi^r=-i\sqrt2\psi_-^r\) to the ordinary
covariance in (6), and subtracting the calculated ordinary insertion
of (10), gives the twelve rows above.  In particular, consuming one
antiscalar and the physical fermion in (10) gives the finite term

\[
\begin{aligned}
\frac{i\sqrt2}{32\pi^2}\sum_{m,n,k}
&\left(m_{im}+\bar m^{im}
 +\sum_r y_{rim}\phi^r+\sum_r\bar y^{rim}\bar\phi_r\right)
y_{kmn}
\left(\bar m^{jn}+\sum_s\bar y^{sjn}\bar\phi_s\right)
\psi_-^k.
\end{aligned}
\tag{11}
\]

This term is required for the asymmetric mixed-mass coefficients in
(3).  Consuming the two antiscalars in (10), leaving the original
\(\psi_-^i\) external, gives the full auxiliary bubble.  It
cancels the bulk bracket from the source
\(i\sqrt2\psi_-^i\bar F^{\ddagger j}\), with the same
factor \(1/2\), before Laurent expansion.  Both the \(F\psi_-\)
term and its finite nonlocal remainder are therefore included.

An explicit auxiliary-antifield source term has only one dynamical
leg and cannot support an ordinary one-particle-irreducible source
loop.  The original gaugeless antifield vertices have the same
one-leg obstruction.  The quadratic-antiscalar partner loops just
described exhaust the possible auxiliary-antifield companions.
There is no surviving antifield output to add to (2) or (3).

## 4. All allowed barred-derivative outputs

The second Taylor coefficient is calculated with one unrestricted
four-dimensional barred momentum.  For each original line the
executable expands its denominator through the terms

\[
\frac1{k^2},\qquad
-\frac{2c\,k\cdot p}{(k^2)^2},\qquad
-\frac{c^2p^2}{(k^2)^2}
+\frac{4c^2(k\cdot p)^2}{(k^2)^3},
\tag{12}
\]

where \(c\) is the actual momentum-routing coefficient on that
line.  All diagonal and off-diagonal momentum entries and every
original output spinor entry are retained.  The separate angular
ranks are checked before the finite limit.  The results, with common
factor \(\sqrt2/(16\pi^2)\), are

\[
\begin{aligned}
\phi^i\psi_+^j&\longmapsto
 \frac{i}{6}\sum_k\left(
 y_{ijk}\bar p^2\phi^k+\bar y^{ijk}\bar p^2\bar\phi_k\right),\\
\psi_-^i\psi_+^j&\longmapsto
 -\frac{i}{6}\sum_k y_{ijk}\bar p^2\psi_-^k,\\
\phi^i\psi_-^j&\longmapsto0,
\qquad\psi_-^i\psi_-^j\longmapsto0.
\end{aligned}
\tag{13}
\]

The Fourier convention sends \(\bar p^2\) to
\(-\bar\partial^2\), giving exactly the derivative terms in
(2) and (3).  The scalar calculation also has an independent
[literal ordinary-source and action-breaking replay](q3_chiral_pair_derivative.md).

The remaining allowed local channels are exhausted as follows.

| Inputs | Further possible outputs | Original result |
|---|---|---|
| \(\phi^i\psi_a^j\) | Two fermions; one scalar and one auxiliary | Every full tensor is zero |
| \(\phi^i\psi_a^j\) | Two scalars and one barred derivative | Every first-Taylor entry is zero |
| \(\phi^i\psi_a^j\) | One mass, one scalar and one barred derivative | Every first-Taylor entry is zero |
| \(\phi^i\psi_a^j\) | One mass and one auxiliary | Every tensor is zero |
| \(\psi_-^i\psi_a^j\) | One scalar, one fermion and one barred derivative | Every first-Taylor spinor entry is zero |
| \(\psi_-^i\psi_a^j\) | One mass, one fermion and one barred derivative | Every first-Taylor spinor entry is zero |
| \(\psi_-^i\psi_a^j\) | One auxiliary and one fermion | No additional primitive cycle; the full bulk/partner bubble cancels |

Both undotted input components, both scalar species, both auxiliary
species, and all output fermion entries are included.  For two open
fermion outputs the calculation uses the complete charge/state and
split-gamma tensor realizations, not the single-open-row reduction
of (5).  Dimension and the original two-source-leg one-loop cycle
census exclude further local field outputs.  All mass and
zero-derivative scalar polynomial channels are already contained in
Sections 1 and 3.  A linear superpotential vertex cannot participate
in a one-particle-irreducible cycle.

## 5. Retained ordinary poles and full continued derivative kernels

The exact original bubble used here and in the preceding packets is

\[
B(p)=\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)},
\qquad p^2=\bar p^2+\hat p^2.
\tag{14}
\]

At one Yukawa coupling the ordinary source, for either original
undotted component, is

\[
R^{(1)}(\phi^i\psi_a^j)
=\frac{i}{2}\sum_k\bar y^{ijk}
s_a\bar{\slashed p}\frac{1-\gamma_5}{2}\Psi_k\,B(p).
\tag{15}
\]

The row \(s_a\) is the original source component with its original
constant hatted state.  The output spinor in (15) is unrestricted.
Its pole is obtained by replacing \(B(p)\) by
\(1/(16\pi^2\epsilon)\).  For the minus component its scalar
\(Q_0\) variation is zero as a full row identity; this does not
set the ordinary source pole itself to zero.

The ordinary mixed-fermion source has, in addition to (7), the
derivative pole

\[
\frac1{16\pi^2\epsilon}\sum_k\left[
\left(\frac{\bar p^2}{2}+\frac{\hat p^2}{3}\right)
\bar y^{ijk}\bar\phi_k
-\frac{\hat p^2}{6}y_{ijk}\phi^k\right].
\tag{16}
\]

The exact pre-subtraction Ward kernels underlying (13) are

\[
\begin{aligned}
&\left. s_1\!\left[\phi^i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]
\right|_{\text{one Yukawa, two derivatives}}\\
&\quad=\frac{i\sqrt2 B(p)}{2(3-2\epsilon)}\sum_k\left[
y_{ijk}\bigl(\epsilon\bar p^2+(2\epsilon-1)\hat p^2\bigr)\phi^k
+\bar y^{ijk}\bigl(\epsilon\bar p^2+2\hat p^2\bigr)\bar\phi_k
\right],\\[3pt]
&\left. s_1\!\left[\psi_-^i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]
\right|_{\text{one Yukawa, two derivatives}}\\
&\quad=-\frac{i\sqrt2 B(p)}{2(3-2\epsilon)}\sum_k
y_{ijk}\bigl(\epsilon\bar p^2+(2\epsilon-1)\hat p^2\bigr)\psi_-^k.
\end{aligned}
\tag{17}
\]

The continued output row is retained in the last line.  Equation
(17) is exact in \(\epsilon\).  For example, the scalar
holomorphic term contains the pole
\(-i\sqrt2 y_{ijk}\hat p^2\phi^k/(96\pi^2\epsilon)\)
and the finite hatted term

\[
\frac{i\sqrt2}{16\pi^2}\sum_k y_{ijk}\hat p^2
\left(\frac16\log\frac{p^2}{\mu^2}-\frac19\right)\phi^k.
\tag{18}
\]

The antiholomorphic scalar term instead contains the pole
\(+i\sqrt2\bar y^{ijk}\hat p^2\bar\phi_k/(48\pi^2\epsilon)\)
and the finite hatted term

\[
\frac{i\sqrt2}{16\pi^2}\sum_k\bar y^{ijk}\hat p^2
\left(\frac89-\frac13\log\frac{p^2}{\mu^2}\right)\bar\phi_k.
\tag{19}
\]

The mixed-fermion derivative term has the negative of the
holomorphic coefficients in (18), with its actual fermion output.
These kernels are available for subsequent sewing and are not
discarded when (2) and (3) are reported.

There is also an additional open one-hat kernel from the actual
partner (10).  The ordinary one-Yukawa
\(\bar\phi_m\psi_-^i\) insertion gives

\[
\begin{aligned}
-\frac{\sqrt2}{2}\sum_{m,k}
\left(\bar m^{jm}+\sum_r\bar y^{rjm}\bar\phi_r\right)
y_{mik}\,
s_-\hat{\slashed q}\frac{1+\gamma_5}{2}\Psi^k\,B(q).
\end{aligned}
\tag{20}
\]

Here \(q\) is the momentum of the output fermion in this ordinary
partner subgraph.  Its pole is nonzero and its finite logarithm is
retained by (14).  A closed constant-spinor identity cannot be used
on the open output row in (20).  This term has no coefficient in
the local barred tensors of (3), but it belongs to the continued
source Ward kernel.

## 6. Independent off-shell check and scope

The source-leg census fixes the action of \(s_1\) on the two
terms of (8).  Taking \(Q_0\) of (2), using (3) on the
mixed-fermion partner and the already calculated
\(s_1(\phi^i\bar\phi_m)\) on the scalar partner, cancels
every noncommuting flavour product.  The needed scalar-partner
contribution is the negative of (11).  The derivative terms cancel
with the original signs
\(( -i\sqrt2)^2+( -i\sqrt2)(+i\sqrt2)=0\).
No trace in \(i,j\), commuting-mass assumption, or auxiliary field
equation is used.  This check agrees with the independent raw
breaking graphs; it is not used to invent any missing coefficient.

The [executable](chiral_remaining_pairs.py) and deterministic
compressed certificate contain 84 exact checks: all eight ordered
scalar coefficients, all twelve open mixed-fermion coefficients,
the independent ordinary Majorana covariance, every allowed first
and second barred-Taylor output, all two-fermion output entries,
the actual auxiliary/partner factors, and the noncommuting
off-shell identity.

```
python stage30/chiral_remaining_pairs.py --check
```

Together with the earlier scalar, completed-fermion, and auxiliary
pair packets, (1)--(3) complete the gaugeless undifferentiated
**bilinear input table** on
\(\bar\phi,\phi,\psi_-,\psi_++i\sqrt2\bar F^\ddagger,F\).
They do not assert closure of the full original BV output algebra:
earlier outputs already include the uncompleted \(\psi_+\), and
the remaining barred fermions and original antifields are separate
generators.  Positive gauge-coupling degree, other derivative
families, and the full normalized physical \(Q_1,Q_2,Q_3\) remain
separate calculations.
