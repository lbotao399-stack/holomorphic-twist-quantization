# The original completed-fermion pair at one loop

Keep the two source flavours unsummed, and use the original ordered source

\[
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
(\psi_+^j+i\sqrt2\bar F^{\ddagger j}).
\]

For

\[
W=\ell_i\phi^i+\frac12m_{ij}\phi^i\phi^j
  +\frac16y_{ijk}\phi^i\phi^j\phi^k,
\]

the complete gaugeless one-loop **local coefficient without an external
hatted tensor** is

\[
\boxed{
\begin{aligned}
&s_1\!\left[
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]_{g=0}
\\
&=-\frac{i\sqrt2}{32\pi^2}\sum_{m,n}y_{kmn}
\Bigl[
 \bar m^{im}m_{jn}-\bar m^{jm}m_{in}\\
&\hspace{2.4cm}
 +\bar m^{im}y_{\ell jn}\phi^\ell
 -\bar m^{jm}y_{\ell in}\phi^\ell\\
&\hspace{2.4cm}
 +\bar y^{\ell im}\bar\phi_\ell m_{jn}
 -\bar y^{\ell jm}\bar\phi_\ell m_{in}\\
&\hspace{2.4cm}
 +\bar y^{\ell im}y_{rjn}\bar\phi_\ell\phi^r
 -\bar y^{\ell jm}y_{rin}\bar\phi_\ell\phi^r
\Bigr]\psi_+^k.
\end{aligned}}
\tag{1}
\]

The output in (1) is \(\psi_+^k\) alone.  Adding
\(i\sqrt2\bar F^{\ddagger k}\) would be incorrect in this
source convention.  The original antifield terms are retained in the
derivation below, and their cancellation is explicit.

The finite source convention is unchanged: strict original poles,
the calculated bulk restoration, and zero independent homogeneous
finite source and partner counterterms.  The fixed hatted Majorana
flavour pairing is the same as in the other source calculations.
Equation (1) is not asserted to be independently gauge restored in a
general charged representation.

## 1. Original primitive graphs and their full hatted words

The local zero-derivative coefficient can be calculated with constant
scalar backgrounds.  Each original fermion bilinear insertion is
exactly

\[
\frac12(m_{ab}+y_{rab}\phi^r)
 \Psi^{aT}C_d\frac{1+\gamma_5}{2}\Psi^b,
\qquad
-\frac12(\bar m^{ab}+\bar y^{rab}\bar\phi_r)
 \Psi_a^TC_d\frac{1-\gamma_5}{2}\Psi_b.
\tag{2}
\]

Expanding the two factors in (2) gives every original mass, one-scalar,
and two-scalar graph appearing in (1).  No background auxiliary field
is eliminated.  The primitive calculation uses two such bilinear
insertions, or one bilinear insertion with the original holomorphic
Yukawa and derivative-breaking vertices.

The complete original families are:

| Original breaking insertion | Other insertions | Finite coefficient of \(\sum_{mn}y_{kmn}m_{im}\bar m^{jn}\psi_+^k\), in units \(\sqrt2/(16\pi^2)\) |
|---|---|---:|
| Cubic-fermion breaking | Two holomorphic bilinears | \(0\) |
| Cubic-fermion breaking | One bilinear of each chirality | \(0\) |
| Cubic-fermion breaking | Two antiholomorphic bilinears | \(0\) |
| Holomorphic derivative breaking | Holomorphic Yukawa, holomorphic bilinear | \(0\) |
| Holomorphic derivative breaking | Holomorphic Yukawa, antiholomorphic bilinear | \(i/3\) |
| Antiholomorphic derivative breaking | Holomorphic Yukawa, holomorphic bilinear | \(i/6\) |
| Antiholomorphic derivative breaking | Holomorphic Yukawa, antiholomorphic bilinear | \(0\) |

Exchanging \(i,j\) changes the signs of the two nonzero rows.
Every allowed cyclic order, original vertex half, Majorana reversal,
and Wick sign is included.  The two nonzero numerators are respectively

\[
\frac{8i\epsilon}{(4-2\epsilon)(6-2\epsilon)},
\qquad
\frac{4i\epsilon(1-\epsilon)}
     {(4-2\epsilon)(6-2\epsilon)}.
\tag{3}
\]

They multiply the same exact rank-four radial factor
\((4-2\epsilon)(6-2\epsilon)\Gamma(\epsilon)/24\).
Their limits are \(i/3\) and \(i/6\).  Their sum gives
\(i/2\), or equivalently the antisymmetric coefficient in (1).
Every family has zero ordinary numerator at \(\epsilon=0\),
so no unknown finite non-evanescent radial term is used.

There are three original constant hatted endpoints and one open output
endpoint.  In the primitive local numerator every hatted vector is the
same loop vector.  Therefore the exact full Clifford identities are

\[
\begin{aligned}
(\hat k_M\Gamma^M)^2&=-\hat k^2\mathbf1,\\
(\hat k_M\Gamma^M)^4&=(\hat k^2)^2\mathbf1,\\
s_0^TC_{\widehat{\ }}(\hat k_M\Gamma^M)s_0&=0,\\
s_0^TC_{\widehat{\ }}(\hat k_M\Gamma^M)^3s_0&=0.
\end{aligned}
\tag{4}
\]

Consequently, every surviving open word is its complete identity
matrix times the original open row.  No open word is replaced by its
trace.  The angular moments are the full
\((d-4)\) and \((d-4)(d-2)\) moments, which account for the
two different numbers in (3).

The certificate checks (4) as complete matrices and complete open
rows for generic hatted momenta, with one and three Clifford directions
and two original constant states.  These checks verify the formal
identities, rather than reconstructing a continued dimension from
integer-dimensional samples.  This reduction is only used for the
primitive local numerator.  It is not a rule for replacing a source
subgraph at general external momentum.

## 2. Classical partner and the full auxiliary cancellation

The classical partner is

\[
\begin{aligned}
-i\sqrt2\Bigl[&
 (\bar\ell^i+\bar m^{im}\bar\phi_m
       +\tfrac12\bar y^{imn}\bar\phi_m\bar\phi_n)
 (\psi_+^j+i\sqrt2\bar F^{\ddagger j})\\
&-(\bar\ell^j+\bar m^{jm}\bar\phi_m
       +\tfrac12\bar y^{jmn}\bar\phi_m\bar\phi_n)
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\Bigr].
\end{aligned}
\tag{5}
\]

The source recovery is
\((\Gamma^{(1)},\mathcal O)+(S,R^{(1)}\mathcal O)
-R^{(1)}(S,\mathcal O)\).
The original \(F/\bar F\) self-energy in the first term gives,
in the massless expansion,

\[
\begin{aligned}
-\frac{i\sqrt2}{2}\sum_{m,n,k}
\Bigl[&\bar y^{imn}y_{kmn}F^k
 (\psi_+^j+i\sqrt2\bar F^{\ddagger j})\\
&-\bar y^{jmn}y_{kmn}F^k
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\Bigr]
\int_q\frac1{q^2(q-p)^2}.
\end{aligned}
\tag{6}
\]

Contracting the two antiscalars in (5) with the original
\(+yF\phi\phi/2\) vertex gives precisely (6).  Its factor is
\((1/2)(1/2)\times2=1/2\).  This ordinary partner insertion is
subtracted in recovery, so the two full nonlocal kernels cancel.
The argument also holds with the complete original massive scalar
propagators: both sides have the same two scalar lines and the same
vertex contractions.  Their poles and finite nonlocal parts cancel
together.

The cancellation includes the \(F\psi_+\) and
\(F\bar F^{\ddagger}\) outputs in (6).  It does not set the
ordinary auxiliary self-energy or the classical partner to zero.

For the remaining local partner term, the loop can consume one
antiscalar and one physical fermion.  The known ordinary open source
calculation then supplies the coefficient with one derivative of the
antiscalar polynomial in (5).  The terms containing two
antiholomorphic mass/background factors cancel under \(i,j\)
exchange, since

\[
\sum_{m,n}y_{kmn}
 (\bar m^{im}+\bar y^{rim}\bar\phi_r)
 (\bar m^{jn}+\bar y^{sjn}\bar\phi_s)
\]

is symmetric in \(i,j\).  The remaining holomorphic/antiholomorphic
product is exactly (1), independently matching the original breaking
calculation.

## 3. Why there is no extra auxiliary-antifield output

An explicit term \(\bar F^{\ddagger i}\psi_+^j\) in the
source has one dynamical leg.  The term
\(\bar F^{\ddagger i}\bar F^{\ddagger j}\) has none.
Neither supports an ordinary one-particle-irreducible loop.

In the partner (5), a quadratic antiscalar coefficient multiplying
\(\bar F^{\ddagger j}\) can support a loop.  Its only local
original contraction is the auxiliary bubble already included in (6).
Linear and constant coefficients have fewer than two dynamical legs.

There is no hidden mass-squared vacuum contraction of the two
antiscalars.  Keep the original boson and auxiliary fields in the
Gaussian Hessian and order them as
\((\phi,\bar F\mid\bar\phi,F)\).  Its diagonal blocks are
zero, and its two off-diagonal blocks are transposes of one another:
the entries are \(-k^2\), the identity, and the two fully displayed
mass/background matrices in (2).  Multiplying the block inverse
shows that its diagonal blocks also vanish.  In particular,
\(\langle\bar\phi\bar\phi\rangle=0\) at
\(F=\bar F=0\), for arbitrary noncommuting mass/background
matrices.  This uses the full original Gaussian matrix, without
solving an auxiliary field equation.

The same identity excludes a one-loop \(\bar F\) tadpole and
its purely scalar background derivatives.  Thus the bulk bracket
cannot supply an additional scalar-polynomial
\(\bar F^{\ddagger}\) term.  The finite scalar restoring
action has no auxiliary derivative.  All surviving auxiliary-antifield
terms have already canceled in (6).  The remaining output is therefore
the physical \(\psi_+^k\) in (1).

## 4. Remaining local outputs and nilpotence

The certificate evaluates the complete first barred-momentum Taylor
coefficient for scalar/fermion outputs at coupling degree two and
mass/fermion outputs at mass degree one.  Every original barred
momentum index and every output spinor entry is zero.  The hatted
momenta remain in the numerator while the barred Taylor coefficient
is calculated.

At coupling degree one, a possible second-derivative one-fermion
output has the sole flavour tensor \(y_{ijk}\), symmetric in
the two source flavours.  The original ordered source with its two
equal spinor components is antisymmetric in those flavours.  The
whole original bubble therefore cancels, without any momentum
restriction.  Higher output valence or additional mass degree exceeds
the allowed local dimension.  The original auxiliary species census
supplies no additional primitive \(F\psi\) cycle; its full
ordinary bulk/partner contribution is already (6).

Off-shell nilpotence provides a separate check.  A one-loop source
cycle consumes exactly two source legs.  In the partner (5), consuming
both antiscalars gives the already calculated
\(s_1(\bar\phi_m\bar\phi_n)=0\).  Consuming one antiscalar
and the completed fermion gives the calculated open source map in
`chiral_source_open.md`.  These are the complete original source-leg
choices, not an assumed Leibniz rule for the quantum operation.

Using those maps, \(Q_0s_1+s_1Q_0\) cancels in both independent
field-output types.  The auxiliary coefficient in \(Q_0s_1\) is

\[
\frac{2}{32\pi^2}\sum_{m,n}y_{kmn}
\Bigl[
(\bar m^{im}+\bar y^{rim}\bar\phi_r)
(m_{jn}+y_{sjn}\phi^s)-(i\leftrightarrow j)
\Bigr]F^k.
\tag{7}
\]

The partner map gives its negative; its additional two-antiholomorphic
factor is symmetric and cancels.  The two-fermion coefficient similarly
has opposite signs, including the Grassmann reordering of
\(\psi_-\psi_+\).  These cancellations are checked with
general symmetric complex flavour tensors.  Replacing the output
\(\psi_+^k\) in (1) by its completed combination would remove
the necessary \(F^k\) variation in (7) and spoil this identity.

```bash
python stage30/chiral_completed_pair.py --check
```

The eighty exact checks cover all original rank-four families, their
separate finite residues, complete hatted-word identities, every barred
derivative output, independent flavour antisymmetry, the original
Gaussian auxiliary matrix, the antifield audit, and off-shell
nilpotence.  Finite continued kernels containing external hatted
tensors remain outside the local coefficient (1); no such kernel is
silently used as zero in a higher-loop insertion.  General gauge
couplings and the normalized physical \(Q_1,Q_2,Q_3\) remain
separate calculations.
