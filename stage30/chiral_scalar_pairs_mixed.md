# Mixed scalar pairs and the second original spinor source

For the same gaugeless BMHV action and finite source convention as the
completed-source calculation, the local result is, with \(i,j\)
unsummed,

\[
\boxed{
s_1(\bar\phi_i\phi^j)
=-\frac{i\sqrt2}{32\pi^2}\sum_m y_{\ell im}
 \left[m_{jm}+\bar m^{jm}
       +y_{kjm}\phi^k+\bar y^{kjm}\bar\phi_k\right]\psi_-^\ell.
}
\tag{1}
\]

All original auxiliary fields remain.  Equation (1) is the complete
local coefficient with no external hatted tensor; finite nonlocal
hatted kernels remain continued source data.  The source is Grassmann
even, so the original source-first action-breaking insertion has sign
plus.  Its classical partner is

\[
Q_0(\bar\phi_i\phi^j)=-i\sqrt2\bar\phi_i\psi_-^j.
\tag{2}
\]

## 1. Three ordinary source outputs are required

At mixed coupling \(y\bar y\), keep the directed flavour tensor
\(\sum_m\bar y^{kjm}y_{\ell im}\).  Let \(p\) be the
barred-scalar or antifer-mion momentum, \(q\) the chiral scalar,
fermion, or auxiliary momentum, and route the three internal momenta
as \(k,k+p,k+p+q\).

The original \(yF\phi\phi/2\) and
\(\bar y\bar F\bar\phi\bar\phi/2\) vertices produce a
scalar output.  Their internal auxiliary propagator is the original
\(-1\), giving

\[
-\sum_m\bar y^{kjm}y_{\ell im}\,
 \bar\phi_k(p)\phi^\ell(q)
 \int_k\frac1{k^2(k+p+q)^2}.
\tag{3}
\]

The two original Yukawa vertices instead give the ordered fermion
output with kernel

\[
i\sum_m\bar y^{kjm}y_{\ell im}
\int_k
\frac{\Psi^{\ell T}
 C_d\frac{1+\gamma_5}{2}
 \bar{\slashed{k+p}}\frac{1-\gamma_5}{2}\Psi_k}
 {k^2(k+p)^2(k+p+q)^2}.
\tag{4}
\]

The hatted charge tensor on the two output spinors in (4) is open.
Equation (4) is not a contraction with a chosen external spinor.

There is also an ordinary auxiliary-pair output.  It comes from the
same two auxiliary cubic vertices as (3), with their auxiliary legs
now external and all three internal propagators scalar:

\[
\sum_m\bar y^{kjm}y_{\ell im} F^\ell(q)\bar F_k(p)
\int_k\frac1{k^2(k+p)^2(k+p+q)^2}.
\tag{5}
\]

Both (4) and (5) are ultraviolet finite.  Both are necessary in the
ordinary source Ward operation.  Four original scalar or Majorana
matchings give each coefficient, with the original vertex halves
included.  The certificate independently checks every spinor entry
of (4), its Majorana sign, and the auxiliary sign in (3).

## 2. Exact nonlocal cancellation

The variation of (3), the derivative part of the variation of (4),
and the ordinary insertion of the partner (2) give the following
full barred-momentum numerator on \(\bar\phi_k\psi_-^\ell\):

\[
\begin{aligned}
&(k+p)^2\mathbf1
 +\bar{\slashed k}\bar{\slashed{k+p}}
 +\bar{\slashed p}\bar{\slashed{k+p}}\\
&\hspace{1cm}=
(k+p)^2\mathbf1-\overline{(k+p)}^{,2}\mathbf1
=\widehat{(k+p)}^{,2}\mathbf1.
\end{aligned}
\tag{6}
\]

The Grassmann minus in varying the second fermion in (4) is included.
Thus the exact continued mixed Ward kernel is

\[
i\sqrt2\sum_m\bar y^{kjm}y_{\ell im}\,
 \bar\phi_k\psi_-^\ell
\int_k\frac{\widehat{(k+p)}^{,2}}
 {k^2(k+p)^2(k+p+q)^2}.
\tag{7}
\]

There is a second output, \(F^\ell\bar\psi_k\), in the
intermediate Ward sum.  Its three terms are the auxiliary part of
the variation of (4), the variation of (5), and the finite nonlocal
auxiliary/antifermion companion in the insertion of (2).  They cancel
before integration by

\[
-\bar{\slashed{k+p}}+\bar{\slashed p}
 +\bar{\slashed k}=0.
\tag{8}
\]

Dropping (5) would leave a nonlocal off-shell remainder in (8).
No auxiliary equation of motion or momentum restriction is used.

The bulk bracket \((\Gamma^{(1)},\bar\phi_i\phi^j)\)
is zero: this source has no antifield and the original gaugeless
supersymmetry antifield vertices each have only one dynamical leg.
Their one-particle-irreducible loop corrections are absent.  The
computed finite bulk scalar restoring terms also have no antifield.

The scalar-source pole in (3) and the ordinary partner pole have
opposite variations.  Their strict source counterterms therefore
cancel in the Ward sum.  The ultraviolet-finite kernels (4),(5)
have no pole counterterm.

The exact hatted triangle in (7) has local limit
\(-1/(32\pi^2)\).  To retain its continued finite remainder,
use the parameters in `chiral_source_mixed.md`: the numerator in
the second term of its equation (9) is now

\[
[(1-x_2)\hat p-x_3(\hat p+\hat q)]^2,
\]

and its common radial term is unchanged.  This gives the mixed
term in (1), including the full finite external-hatted remainder.

## 3. Pure holomorphic and mass terms

At pure \(y^2\), the mixed scalar source has no ordinary
one-particle-irreducible insertion: both holomorphic scalar vertices
cannot absorb the original \(\phi^j\) leg.  Its partner in
(2), however, has the calculated finite ordinary source insertion

\[
-\frac1{32\pi^2}\sum_m y_{kjm}y_{\ell im}
 \phi^k\psi_-^\ell.
\tag{9}
\]

Multiplication by the subtraction sign and the \(-i\sqrt2\)
in (2) gives the pure \(y^2\) term in (1).  Directly, the
original holomorphic derivative breaking has its differentiated
\(\bar\phi\) attached to the source \(\phi^j\); its
fermion joins the ordinary holomorphic Yukawa vertex.  The complete
open hatted numerator has scalar factor
\((d-4)/d\), giving the same finite residue and all original
spinor entries.

With one mass insertion, the source has an original scalar loop
containing \(yF\phi\phi/2\), \(\bar m\bar F\bar\phi\),
and the original constant auxiliary propagator.  Its amplitude is

\[
-\sum_m y_{\ell im}\bar m^{jm}\phi^\ell
\int_k\frac1{k^2(k+p)^2}.
\tag{10}
\]

Its conjugate barred-scalar branch has zero classical variation.
The full nonlocal variation of (10) cancels the \(\bar m\)
bubble in the ordinary partner (2).  The remaining mass-source
kernel, with \(p\) the full external momentum, is

\[
-\frac{i\sqrt2\epsilon}{2}
\sum_m y_{\ell im}(m_{jm}+\bar m^{jm})
\left(1-\frac{\hat p^2}{p^2}\right)\psi_-^\ell
\int_k\frac1{k^2(k+p)^2}.
\tag{11}
\]

Its local limit supplies the two mass terms in (1).  The hatted
nonlocal term remains explicit.  Independently, the two original
mass-breaking vertices sewn to the holomorphic Yukawa give precisely
the same local residue, separately for \(m\) and \(\bar m\).

There is an evanescent source Ward bubble at order \(y\):

\[
\frac{\sqrt2}{2}y_{ij\ell}
 (0,1,0,0)\hat{\slashed p}\frac{1+\gamma_5}{2}\Psi^\ell
\int_k\frac1{k^2(k+p)^2}.
\tag{12}
\]

Its full pole is canceled by the ordinary classical-partner source
counterterm.  The vector-bubble coefficient is exactly
\(\sqrt2/2\), without an internal-dimensional tail, so (12)
has no additional local term without an external hatted tensor.

## 4. The open minus-spinor source and nilpotence

Keeping the source flavours open gives a nonzero result that would
vanish after their trace:

\[
\boxed{
s_1(\bar\phi_i\psi_-^j)
=\frac{i\sqrt2}{32\pi^2}\sum_m
 y_{kjm}y_{\ell im}\psi_-^k\psi_-^\ell.
}
\tag{13}
\]

Both independent flavour orders in (13) are retained.  The complete
charge and split-gamma hatted tensors cancel separately, before any
Laurent expansion.  The ordinary-source derivation is
\(Q_0R^{(1)}(\bar\phi_i\psi_-^j)\), using (9) and
\(Q_0\psi_-^j=0\).  All mixed and mass local terms have zero
variation in this component.

Equations (1),(2),(13) obey the first nilpotence identity off shell:

\[
\begin{aligned}
Q_0s_1(\bar\phi_i\phi^j)
&=-\frac{2}{32\pi^2}\sum_m
 y_{kjm}y_{\ell im}\psi_-^k\psi_-^\ell,\\
s_1Q_0(\bar\phi_i\phi^j)
&=+\frac{2}{32\pi^2}\sum_m
 y_{kjm}y_{\ell im}\psi_-^k\psi_-^\ell.
\end{aligned}
\tag{14}
\]

No symmetry under \(k\leftrightarrow\ell\) is imposed.

```bash
python stage30/chiral_scalar_pairs_mixed.py --check
```

The twenty-five exact checks verify the original scalar, fermion,
auxiliary, and mass kernels; both full-momentum Ward cancellations;
the independent action-breaking triangles; the retained order-\(y\)
hatted pole; both open minus-spinor flavour tensors; and (14).
The source convention remains zero independent homogeneous finite
source and partner terms.  General gauge couplings and physical
current matching remain outside this gaugeless source block.
