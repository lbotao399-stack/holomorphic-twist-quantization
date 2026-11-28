# The open-flavour source map

Keep the two original source flavour indices independent:

\[
\bar\phi_i\bigl(\psi_+^j+i\sqrt2\bar F^{\ddagger j}\bigr).
\]

In the gaugeless renormalizable theory and the source prescription
specified in the preceding notes, the complete local one-loop result is

\[
\boxed{
\begin{aligned}
&s_1\left[\bar\phi_i
  (\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]_{g=0}
\\
&=-\frac{i\sqrt2}{32\pi^2}\sum_m
\Bigl[
 y_{kjm}y_{\ell im}
   (\psi_+^\ell\psi_-^k+\phi^kF^\ell)
 +\bar y^{kjm}y_{\ell im}\bar\phi_kF^\ell
 +y_{\ell im}(m_{jm}+\bar m^{jm})F^\ell
\Bigr].
\end{aligned}}
\tag{1}
\]

The source indices \(i,j\) are not summed.  The two output flavour
indices \(k,\ell\) are summed where they occur with their fields.
In particular, \(y_{kjm}y_{\ell im}\) need not be symmetric under
\(k\leftrightarrow\ell\).  Its fermion output cannot be replaced
by \(\psi_a^k\psi^{a\ell}/2\) while keeping that coefficient
unchanged.  Equation (1) retains both original fermion orders.

## Literal flavour contractions

The scalar propagator out of the source fixes the holomorphic Yukawa
scalar flavour to \(i\).  In the pure \(y^2\) ordinary source
triangle, the source fermion of flavour \(j\) enters the other
Yukawa vertex.  Its scalar is the external \(\phi^k\); the
external fermion \(\psi^\ell\) belongs to the first Yukawa.
The original contraction is therefore

\[
\sum_m y_{kjm}y_{\ell im},
\qquad
R^{(1)}\mathcal O_{ij}\big|_{y^2,\mathrm{local}}
=-\frac1{32\pi^2}\sum_m
 y_{kjm}y_{\ell im}\phi^k\psi_+^\ell.
\tag{2}
\]

The open hatted calculation keeps the charge matrix, the original
constant-row product, and the two open one-gamma rows independently.
The split-gamma poles cancel for each of the two separate flavour
products.  The remaining two-fermion entries are

\[
\begin{array}{c|c}
\text{output order}&\text{finite coefficient in units }
 \sqrt2/(16\pi^2)\\ \hline
\psi_+^k\psi_-^\ell&
 -\dfrac{i}{2}\sum_m y_{kim}y_{\ell jm}\\[2pt]
\psi_-^k\psi_+^\ell&
 +\dfrac{i}{2}\sum_m y_{\ell im}y_{kjm}
\end{array}
\tag{3}
\]

These are the two antisymmetrized amputated entries of the first
fermion density in (1).  The original auxiliary triangle gives the
same coefficient for \(\phi^kF^\ell\).

For the mixed ordinary triangle and its required finite nonlocal
\(F\bar\psi\) companion, the source fermion instead enters the
antiholomorphic Yukawa vertex.  Their common directed contraction is

\[
\sum_m\bar y^{kjm}y_{\ell im}.
\tag{4}
\]

The full barred-momentum cancellation is unchanged from
`chiral_source_mixed.md`, because the two kernels have exactly the
same open flavour contraction (4).

The classical partner is

\[
-\frac{i\sqrt2}{2}\bar\phi_i
 \bar y^{jmn}\bar\phi_m\bar\phi_n.
\tag{5}
\]

Of its six original scalar pairings with \(+yF\phi\phi/2\),
two leave the spectator \(\bar\phi_i\) external.  Their
coefficient is \(1/2\), with tensor
\(\bar y^{jmn}y_{\ell mn}\bar\phi_iF^\ell\), and they
cancel the bulk auxiliary bracket.  The other four have coefficient
one and tensor (4); they cancel the ordinary mixed source bubble.
The remaining exact hatted triangle is the mixed term of (1).
No flavour trace is used in either cancellation.

With one original mass vertex, the fermion path connects source flavour
\(j\) through the mass matrix to the second fermion slot of the
holomorphic Yukawa.  The contraction is

\[
\sum_m y_{\ell im}(m_{jm}+\bar m^{jm}).
\tag{6}
\]

The quadratic scalar partner has two pairings, each with tensor
\(y_{\ell im}\bar m^{jm}\).  The independent mass computation
in `q3_massive_source.md` gives the coefficient in (1), with the same
complete nonlocal cancellation and retained hatted remainder.

## Completeness and finite source convention

The scalar-only and derivative-output exclusions in
`chiral_source_scope.md` use original field species, ultraviolet
degree, and constant-spinor Clifford identities.  Every exclusion
holds before a flavour trace.  The open one-Yukawa source bubble has
coefficient \(y_{ij\ell}\), and its complete external-hatted
pole is retained exactly as in that note.

Equation (1) can equivalently be written as the classical variation of
the explicitly calculated local source expression

\[
-\frac1{32\pi^2}\sum_m y_{\ell im}
 \bigl[m_{jm}+\bar m^{jm}
       +y_{kjm}\phi^k+\bar y^{kjm}\bar\phi_k\bigr]\psi_+^\ell.
\tag{7}
\]

Its finite source dependence is therefore explicit.  The complete
continued nonlocal hatted kernels remain the ones displayed in the
individual calculations, with the directed flavour contractions
(2), (4), and (6).  They are not replaced by (7) before sewing.

```bash
python stage30/chiral_source_open.py --check
```

The twenty exact checks keep both source indices open, verify the two
independent pure fermion flavour products, their complete hatted pole
cancellation, the auxiliary output, the ordinary mixed pole, its
finite nonlocal companion, and the two-plus-four classical-partner
pairing split.  The result is a full local map on these original open
bilinear sources at zero gauge coupling.  Charged-source gauge
restoration and the full physical supercharge remain separate.
