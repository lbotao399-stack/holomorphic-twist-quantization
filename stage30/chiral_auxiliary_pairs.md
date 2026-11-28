# Original off-shell source pairs containing the auxiliary field

For

\[
W=\ell_i\phi^i+\frac12m_{ij}\phi^i\phi^j
 +\frac16y_{ijk}\phi^i\phi^j\phi^k,
\]

the complete gaugeless one-loop local coefficients on the following
five undifferentiated source pairs are

\[
\boxed{
\begin{aligned}
s_1(F^j\phi^i)
={}&\frac{i\sqrt2}{32\pi^2}\sum_{m,n,k}y_{kmn}
\left(\bar m^{jm}+\sum_r\bar y^{rjm}\bar\phi_r\right)
\\
&\quad\times
\left(m_{in}+\bar m^{in}
 +\sum_\ell y_{\ell in}\phi^\ell
 +\sum_\ell\bar y^{\ell in}\bar\phi_\ell\right)\psi_-^k,
\\[3pt]
s_1(F^j\psi_-^i)
={}&-\frac{i\sqrt2}{32\pi^2}\sum_{m,n,k,\ell}
y_{kmn}y_{\ell in}
\left(\bar m^{jm}+\sum_r\bar y^{rjm}\bar\phi_r\right)
\psi_-^\ell\psi_-^k,
\\[3pt]
s_1\!\left[F^j(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
={}&\frac{i\sqrt2}{32\pi^2}\sum_{m,n,k}y_{kmn}
\left(\bar m^{jm}+\sum_r\bar y^{rjm}\bar\phi_r\right)
\\
&\quad\times\Biggl[
\sum_\ell y_{\ell in}\psi_+^k\psi_-^\ell
 +\left(m_{in}+\bar m^{in}
 +\sum_\ell y_{\ell in}\phi^\ell
 +\sum_\ell\bar y^{\ell in}\bar\phi_\ell\right)F^k
\Biggr],
\\[3pt]
s_1(F^j\bar\phi_i)={}&0,
\qquad s_1(F^jF^i)=0.
\end{aligned}}
\tag{1}
\]

The source flavours \(i,j\) are unsummed. The fermion orders in
(1) are part of the result; no symmetry of the two displayed Yukawa
contractions is assumed. All \(F\) fields remain original off-shell
fields. In particular, the output \(\psi_+^k\) is not supplemented
by \(i\sqrt2\bar F^{\ddagger k}\).

Equation (1) gives the local coefficient without an external hatted
tensor. Nonzero ordinary source poles and continued hatted kernels
are retained below. The finite source convention remains strict
original poles, the calculated bulk restoration, and zero additional
homogeneous finite source or partner terms.

## 1. A literal bijection of original auxiliary cycles

The relevant terms of the original action are

\[
\bar F_iF^i
 +\bar m^{im}\bar F_i\bar\phi_m
 +\frac12\bar y^{imn}\bar F_i\bar\phi_m\bar\phi_n.
\tag{2}
\]

The original propagator is

\[
\langle F^j(x)\bar F_i(z)\rangle_0
 =-\delta_i{}^j\delta^{4-2\epsilon}(x-z).
\tag{3}
\]

In an ordinary one-particle-irreducible one-loop insertion of a
bilinear source, both source legs lie on its unique cycle. An internal
\(F^j\) endpoint must therefore use (3) and one of the two
interaction vertices in (2). The adjacent vertex has exactly one
other internal leg, an antiscalar. A mass vertex contributes
\(-\bar m^{jm}\). A cubic vertex has two choices of that
internal antiscalar; its original half and the two choices give
\(-\bar y^{rjm}\bar\phi_r\), with the other antiscalar
external.

Contracting the single constant propagator (3) consequently gives
the exact factor

\[
-\left(\bar m^{jm}+\sum_r\bar y^{rjm}\bar\phi_r\right)
\tag{4}
\]

and an original open \(\bar\phi_m\) source endpoint. This is
a bijection of individual graphs, preserving their spinor words,
remaining denominators, external momenta, and loop number. The
factor (4) has no hidden \(\epsilon\) dependence. The complete
pole and finite nonlocal parts are mapped together.

This operation contracts an original internal propagator. It does
not replace an external \(F\) field or solve its equation of
motion. The original \(F\) outputs in (1), and the external
\(F^j\) in the cancellation (8), remain explicit.

There are no additional adjacent vertices at zero gauge coupling.
The linear superpotential vertex has only one dynamical leg and
cannot lie on a cycle. Original rigid-supersymmetry antifield vertices
also have one dynamical leg. A second source \(F^i\) must use a
different auxiliary vertex, since each vertex in (2) has only one
\(\bar F\). Applying the same graph contraction twice gives
the \(FF\) result.

## 2. Complete source recovery and the completed-fermion partner

The original classical variations are

\[
Q_0F^j=Q_0\bar\phi_i=Q_0\psi_-^i=0,
\qquad Q_0\phi^i=-i\sqrt2\psi_-^i,
\tag{5}
\]

and

\[
Q_0(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
 =-i\sqrt2\left(
 \bar\ell^i+\sum_m\bar m^{im}\bar\phi_m
 +\frac12\sum_{m,n}\bar y^{imn}\bar\phi_m\bar\phi_n
 \right).
\tag{6}
\]

For \(F\phi\), the partner is exactly
\(-i\sqrt2F^j\psi_-^i\); its ordinary loop is retained.
For \(F\psi_-\), \(F\bar\phi\), and \(FF\),
the classical partner vanishes. The factor (4) is itself
\(Q_0\)-closed.

The completed-fermion source has the additional partner

\[
-i\sqrt2F^j\left(
 \bar\ell^i+\sum_m\bar m^{im}\bar\phi_m
 +\frac12\sum_{m,n}\bar y^{imn}\bar\phi_m\bar\phi_n
 \right).
\tag{7}
\]

Its loops divide into two genuinely different types. Those consuming
\(F^j\) obey the original auxiliary-edge bijection. Those
leaving \(F^j\) external are the ordinary insertions obtained by
differentiating the original effective action with respect to
\(\bar F_i\). They cancel the effective-action antibracket.
For the primitive auxiliary bubble, both terms are exactly

\[
-\frac{i\sqrt2}{2}\sum_{m,n,k}
\bar y^{imn}y_{kmn}F^jF^k
\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}q}{(2\pi)^{4-2\epsilon}}
\frac1{q^2(q-p)^2}.
\tag{8}
\]

The two scalar contractions in (7) give
\((1/2)(1/2)\times2=1/2\), including the original
\(yF\phi\phi/2\) vertex. The ordinary partner is subtracted
in source recovery, so the two full kernels (8) cancel. This also
holds with original mass insertions or more external fields: both
sides contain the identical differentiated \(\bar F\) vertex
and identical remaining original propagators. The external
\(F^j\) is retained on both sides of this identity.

After this cancellation, the remaining cycles are precisely those
in the calculated open scalar source maps, multiplied by (4).
The corresponding ordinary bulk/partner cancellation of the open
scalar source has already been carried out there. This gives all
five formulas in (1). It is not an assumed Leibniz rule for the
quantum operation.

The explicit source term \(F^j\bar F^{\ddagger i}\) has
one dynamical leg and supports no ordinary one-particle-irreducible
loop. All original antifield vertices are likewise linear in their
dynamical field in this gaugeless off-shell sector. Thus neither
ordinary insertion nor effective-action graphs produce an extra
auxiliary-antifield output.

## 3. Independent direct breaking graphs

The result is also calculated directly from the original breaking
vertices, with the auxiliary propagator still present. At one
holomorphic Yukawa and mass degree two, the full species census for
\(F^j\phi^i\to\Psi^k\) has 62 original possibilities.
Exactly two survive:

| Original breaking vertex | Other original vertices | Literal labelled cycles | Finite coefficient, in units \(\sqrt2/(16\pi^2)\) |
| --- | --- | ---: | ---: |
| Holomorphic mass breaking | Holomorphic Yukawa, antiholomorphic auxiliary mass | 2 | \(+i/2\) times \(\bar m^{jm}y_{kmn}m_{in}\psi_-^k\) |
| Antiholomorphic mass breaking | Holomorphic Yukawa, antiholomorphic auxiliary mass | 2 | \(+i/2\) times \(\bar m^{jm}y_{kmn}\bar m^{in}\psi_-^k\) |

The exact angular numerator in both rows is

\[
-\frac{i(d-4)}{d}.
\tag{9}
\]

With \(d=4-2\epsilon\), its zero ordinary pole and finite
radial limit give \(+i/2\). Every original output spinor
entry is calculated; only the displayed minus-spinor entry survives.
The same two original diagrams, with a holomorphic auxiliary vertex
in place of the Yukawa, give the two \(F^k\) terms in the
completed-source operation.

For the two-fermion outputs, the executable retains the three full
hatted tensor types: the charge matrix, the product of the two
original open source rows, and the sum of two separate one-gamma
rows. The charge and separated-gamma tensors cancel before Laurent
expansion, for each source spinor choice. The surviving coefficient
has the original fermion and flavour orders in (1).

The calculation then replaces the auxiliary mass vertex by the actual
original cubic vertex in (2), rather than assigning a background
coefficient by inspection. It checks the half, both antiscalar
choices, every open spinor entry, and the separate flavour
contractions for one- and two-scalar outputs. In the two-antiscalar
output, both assignments of the labelled antiscalars are retained.
These direct graphs verify the complete mass and scalar polynomial
in the first line of (1).

The ordinary source and partner census contains another 120 original
species pools. The chiral-scalar ordinary source output has the
original holomorphic auxiliary vertex and two antiholomorphic
auxiliary masses. The ordinary minus-spinor partner has the
holomorphic Yukawa, one antiholomorphic auxiliary mass, and either
fermion mass chirality. The antiholomorphic-scalar ordinary output
is also retained; its \(Q_0\) variation is zero.

All these one-loop graphs are primitive. Contracting an auxiliary
line preserves their single cycle and creates no hidden proper
ultraviolet subgraph.

## 4. Nonzero ordinary poles and the hatted remainder

The two vanishing local operations in (1) do not have zero ordinary
source insertions. Direct original auxiliary graphs give

\[
\begin{aligned}
R^{(1)}(F^j\bar\phi_i)\big|_{1/\epsilon}
={}&-\frac1{16\pi^2\epsilon}\sum_{m,k}
\left(\bar m^{jm}+\sum_r\bar y^{rjm}\bar\phi_r\right)
y_{kmi}F^k,
\\
R^{(1)}(F^jF^i)\big|_{1/\epsilon}
={}&\frac1{16\pi^2\epsilon}\sum_{m,n,k}
\left(\bar m^{jm}+\sum_r\bar y^{rjm}\bar\phi_r\right)
\left(\bar m^{in}+\sum_\ell\bar y^{\ell in}\bar\phi_\ell\right)
y_{kmn}F^k.
\end{aligned}
\tag{10}
\]

Both complete pole densities are \(Q_0\)-closed with the original
off-shell fields. Their strict counterterms have the opposite signs.
The full ultraviolet-finite external-hatted kernels of the
underlying antiscalar-pair graphs are also carried through (4).
They are not declared zero by (1).

For example, the complete mass-quadratic \(F^j\phi^i\) Ward
kernel, at arbitrary continued output momentum \(p\), is

\[
\begin{aligned}
&\frac{i\sqrt2}{32\pi^2}\sum_{m,n,k}
\bar m^{jm}y_{kmn}(m_{in}+\bar m^{in})
\left(1-\frac{\hat p^2}{p^2}\right)
e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\epsilon\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
{\Gamma(2-2\epsilon)}
\bigl(s_0^TC_{\widehat{\ }}\bigr)_{\hat a}
\psi_{-,\hat a}^k(p).
\end{aligned}
\tag{11}
\]

The original \(\bar m\bar m\) ordinary scalar bubble cancels
the entire ordinary partner bubble before the finite limit. Equation
(11) retains the nonlocal \(\hat p^2/p^2\) term and all
positive \(\epsilon\) coefficients. Its local finite term is
the mass-quadratic part of (1).

There is also a nonzero one-hat source-Ward pole. Let \(q\)
denote the output fermion momentum. Using the original
minus-spinor source row, with its hatted index left open, its exact
kernel is

\[
\begin{aligned}
&-\frac{\sqrt2e^{\gamma_{\rm E}\epsilon}}{32\pi^2}
\left(\frac{\mu^2}{q^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
{\Gamma(2-2\epsilon)}
\sum_{m,k}y_{mik}
\left(\bar m^{jm}+\sum_r\bar y^{rjm}\bar\phi_r\right)
\left(s_-\hat{\slashed q}\frac{1+\gamma_5}{2}\Psi^k\right).
\end{aligned}
\tag{12}
\]

Here \(s_-\) denotes that original source row; the factor
\((1+\gamma_5)/2\) is the original holomorphic vertex matrix.
Every output spinor index in (12) remains available. The executable
checks that this open hatted row is nonzero as a full matrix row.
The coefficient has no internal-dimensional tail, so its strict
pole is retained and subtracted without creating an additional
local term in (1).

The corresponding ordinary insertion of \(F^j\psi_a^i\)
has coefficient \(+i/2\), times the same scalar bubble and the
original open row for each of the two undotted source indices.
For the completed plus-spinor source, the inherited one-Yukawa
continued scalar pole is

\[
-\frac{i\sqrt2}{32\pi^2\epsilon}
\sum_{m,k}y_{mik}
\left(\bar m^{jm}+\sum_r\bar y^{rjm}\bar\phi_r\right)
\hat q^2\bar\phi_k.
\tag{13}
\]

Thus neither open hatted words nor auxiliary-source poles have been
discarded in reading the local operations.

## 5. Off-shell checks and scope

Applying \(Q_0\) to the first operation in (1) gives

\[
\frac1{16\pi^2}\sum_{m,n,k,\ell}
y_{kmn}y_{\ell in}
\left(\bar m^{jm}+\sum_r\bar y^{rjm}\bar\phi_r\right)
\psi_-^\ell\psi_-^k.
\tag{14}
\]

Applying \(s_1\) to
\(Q_0(F^j\phi^i)=-i\sqrt2F^j\psi_-^i\)
gives minus (14), with exactly the displayed fermion order.
The second operation is itself \(Q_0\)-closed.

In the completed-source operation, the variation of
\(\psi_+^k\psi_-^\ell\) is
\(+i\sqrt2F^k\psi_-^\ell\), and the variation of its
\(\phi^\ell F^k\) term is
\(-i\sqrt2\psi_-^\ell F^k\). They cancel off shell.
The classical partner (7) has zero local \(s_1\): every
one-loop source-leg choice uses either the computed
\(F\bar\phi\) zero or the computed antiscalar-pair zero.
Adding an antifield completion to the output \(\psi_+^k\)
would destroy this explicit cancellation.

```bash
python stage30/chiral_auxiliary_pairs.py --check
```

The result closes the five displayed no-derivative, zero-gauge-coupling
auxiliary-containing pairs for arbitrary renormalizable superpotential.
Sources containing \(\bar F\), barred fermions, gauge fields,
or additional derivative words, and the jointly normalized full
physical \(Q_1,Q_2,Q_3\), remain separate calculations.
