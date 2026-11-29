# Closure of the gaugeless one-loop completed Konishi source

The calculations in `chiral_source_yukawa`, `chiral_source_mixed`, and
`q3_massive_source` cover the local fermion-pair and auxiliary outputs.
This note checks the remaining local outputs of the same source,
retaining superpotential masses, linear terms, original auxiliaries,
and the one-Yukawa evanescent source pole.

The conclusion concerns the original source
\(\bar\phi_i(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\)
at one loop, at zero gauge coupling, in the stated finite source
prescription.  It does not concern arbitrary sources or the general
charged-theory \(Q_1\).

## 1. Renormalizable superpotential and local possibilities

Write the renormalizable superpotential in the original off-shell
variables as

\[
W=w_i\phi^i+\frac12m_{ij}\phi^i\phi^j
   +\frac16y_{ijk}\phi^i\phi^j\phi^k,
\tag{1}
\]

with its independent antichiral counterpart.  The coefficient
\(w_i\) has mass dimension two, \(m_{ij}\) has dimension
one, and \(y_{ijk}\) is dimensionless.  The output of the chosen
supersymmetry on the dimension-\(5/2\) source has dimension three.

The original source is bilinear.  In a one-loop one-particle-irreducible
graph every vertex on the cycle has two internal legs.  Hence every
cubic vertex supplies one output field; a bilinear mass vertex supplies
no output field.  A linear \(w_iF^i\) vertex has only one
leg and cannot lie on a one-particle-irreducible cycle.  This is an
original-graph statement, with \(F\) retained.

For scalar-only outputs, the possible local dimensions are exhausted by
the following list.  The count is the independent original oriented
cycle census before any spinor cancellation.

| Scalar output count | Mass degree | Original cycles | Remaining test |
|---:|---:|---:|---|
| \(0\) | \(0,1,2,3\) | \(0\) in every case | No constant output |
| \(1\) | \(0\) | \(2\) | Full one-Yukawa bubble, below |
| \(1\) | \(1\) | \(8\) | Odd constant hatted word |
| \(1\) | \(2\) | \(34\) | Negative ultraviolet degree |
| \(2\) | \(0\) | \(8\) | Odd constant hatted word |
| \(2\) | \(1\) | \(72\) | Negative ultraviolet degree |
| \(3\) | \(0\) | \(40\) | Negative ultraviolet degree |

The program includes both original holomorphic and antiholomorphic
Yukawa vertices, both auxiliary cubic vertices, both fermion mass
vertices, both auxiliary mass vertices, and all original cubic and
mass superpotential breaking vertices.  Chirality restrictions on
fermion propagators are not used to remove a candidate from this
species census.

Every surviving scalar-only candidate has its explicit hatted
derivative on an **external barred scalar**.  In the rows whose total
scalar count plus mass degree is three, the remaining loop integral has
ultraviolet degree minus one.  Thus these graphs supply no local
ultraviolet residue for \(\phi^3\), \(m\phi^2\), or
\(m^2\phi\), including every barred/unbarred choice.  Their finite
continued kernels are not asserted to vanish.  This classification
uses the ultraviolet degree of the original mass-insertion graph;
it does not confuse a possible infrared singularity of a mass
expansion with an ultraviolet pole.

In the two rows allowing one external derivative, the logarithmic
candidate has two fermion numerators.  The exact isotropic contraction
gives either an odd constant one-gamma hatted word, or a word of the form

\[
\sum_N s_0^TC_{\widehat{\ }}\Gamma_M\Gamma_N\Gamma^Ns_0
=-(d-4)s_0^TC_{\widehat{\ }}\Gamma_Ms_0=0.
\tag{2}
\]

Terms with one barred and one hatted loop numerator have a zero mixed
metric.  The original constant spinor is commuting and the hatted
charge matrix is symmetric, so its one-gamma bilinear is zero exactly.
No external output spinor is subjected to this replacement.

## 2. The one-Yukawa source pole remains in the calculation

The original source and one holomorphic Yukawa vertex have a genuine
one-loop bubble with one output matter fermion.  Let \(p\) be its
full continued momentum and use the scalar bubble of equation (3) in
`chiral_quadratic.md`.  The complete open numerator gives

\[
\begin{aligned}
R^{(1)}\left[\bar\phi_i\psi_+^i\right]
\big|_{y,\,\text{one fermion}}
={}&-\frac{i}{2}\sum_i y_{ii j}
 (1,0,0,0)\,\hat{\slashed p}\,
 \frac{1+\gamma_5}{2}\Psi^j\\
&\times\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
 \left(\frac{\mu^2}{p^2}\right)^\epsilon
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}.
\end{aligned}
\tag{3}
\]

The original hatted output row in (3) is open.  The source pole
counterterm is its opposite pole,

\[
\frac{i}{32\pi^2\epsilon}\sum_i y_{ii j}
 (1,0,0,0)\hat{\slashed p}
 \frac{1+\gamma_5}{2}\Psi^j.
\tag{4}
\]

The coefficient follows from the exact vector-bubble identity

\[
\int_k\frac{k_M}{k^2(k+p)^2}
=-\frac{p_M}{2}\int_k\frac1{k^2(k+p)^2}.
\tag{5}
\]

There is no internal-dimensional scalar factor multiplying
\(-i/2\).  The certificate checks the two original Majorana
contractions and every open matrix entry in one- and three-hat
Clifford realizations.

Varying the output fermion into \(F\) produces
\(s_0^TC_{\widehat{\ }}\hat{\slashed p}s_0=0\).
Varying it into the barred derivative term has zero original chirality
matrix.  The full continued hatted derivative variation, retained
separately, is

\[
\begin{aligned}
\frac{i\sqrt2}{2}\sum_i y_{ii j}\hat p^2\bar\phi_j
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
 \left(\frac{\mu^2}{p^2}\right)^\epsilon
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}.
\end{aligned}
\tag{6}
\]

Equation (6) is also obtained directly from the original
scalar-derivative breaking bubble.  Its external \(\hat p^2\)
pole is subtracted as an evanescent source pole.  It is not an
internal trace \(d-4\), and it generates no finite barred
Laplacian coefficient.  The full continued remainder of (6) remains
available for later sewing.

## 3. Auxiliary, fermionic, and antifield outputs

The already calculated two-field species census gives only
\(\phi\psi\) at pure \(y^2\), and
\(\bar\phi\psi\) together with the finite nonlocal
\(F\bar\psi\) companion at \(y\bar y\).
Their complete Ward variations supply
\(\psi_a\psi^a\), \(\phi F\), and \(\bar\phi F\).
The companion is explicitly included in
`chiral_source_mixed.md`; no restriction to equal engineering dimension
is made in the ordinary insertion map.

The only remaining one-field physical local output is a mass times
\(F\).  It is calculated with both original fermion mass vertices,
all auxiliary mass vertices, and the quadratic classical partner in
`q3_massive_source.md`.  Additional mass insertions exceed the allowed
local ultraviolet degree of that output.  An antichiral auxiliary
output does not occur in the original source species census.

The original supersymmetry transformations of the off-shell chiral
fields are linear.  Thus their original antifield vertices have one
dynamical leg and cannot form a one-particle-irreducible source loop.
The completed source's explicit auxiliary antifield also leaves only
one dynamical leg when it is external.  It nevertheless remains
essential in the classical partner and in the bulk auxiliary
antibracket, both calculated in the preceding notes.  Independent
homogeneous finite source and partner terms are fixed to zero.

The calculated finite scalar kinetic and scalar-potential restoring
terms have no auxiliary derivative and give zero direct bracket with
this completed source.  No equation of motion is used in this
statement.  Linear superpotential coefficients remain in the
classical partner, but its resulting linear source has no ordinary
one-particle-irreducible correction.

## 4. Complete local result for this gaugeless source

Combining the explicitly calculated positive blocks with the exclusions
above gives, at one loop in the stated source prescription,

\[
\boxed{
\begin{aligned}
s_1\left[\bar\phi_i
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]_{g=0}
={}&-\frac{i\sqrt2}{32\pi^2}
\Bigg\{
\frac12\sum_{m,n}y_{imn}y_{jmn}\psi_a^i\psi^{aj}\\
&\quad+
\sum_{m,n}y_{jmn}
 \left[m_{mn}+\bar m^{mn}
       +y_{imn}\phi^i+\bar y^{imn}\bar\phi_i\right]F^j
\Bigg\}.
\end{aligned}}
\tag{7}
\]

Equation (7) is the complete local recovered coefficient with no
external hatted tensor.  It is not the entire dimensionally continued
source map.  All continued
nonlocal hatted kernels and source poles displayed in the individual
calculations remain separate data for higher-loop sewing.

The local expression is the classical variation of

\[
-\frac1{32\pi^2}\sum_{m,n}y_{jmn}
 \left[m_{mn}+\bar m^{mn}
       +y_{imn}\phi^i+\bar y^{imn}\bar\phi_i\right]\psi_+^j.
\tag{8}
\]

This identifies its finite source dependence explicitly.  It does not
turn (7) into a universal charged-matter anomaly, and it does not
replace the ordinary graph derivations of its coefficients.

The same conclusion holds before tracing the two source flavours.
The original open-flavour Wick calculation in
`chiral_source_open.md` gives, with \(i,j\) unsummed,

\[
\begin{aligned}
&s_1\left[\bar\phi_i
 (\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]_{g=0}
\\
&=-\frac{i\sqrt2}{32\pi^2}\sum_m
\Bigl[
y_{kjm}y_{\ell im}(\psi_+^\ell\psi_-^k+\phi^kF^\ell)
+\bar y^{kjm}y_{\ell im}\bar\phi_kF^\ell
+y_{\ell im}(m_{jm}+\bar m^{jm})F^\ell
\Bigr].
\end{aligned}
\tag{9}
\]

Both independent output flavour orders are retained in its fermion
term.  The cancellation of split open hatted gamma tensors is verified
for each flavour product separately.  The two bulk-like and four
source-like classical-partner contractions cancel independently.
Every scalar-output exclusion above is also independent of a flavour
trace.  Thus (9) is the complete local coefficient on these open
bilinears, under the same continued-kernel qualification as (7).

## 5. Reproduction

```bash
python stage30/chiral_source_scope.py --check
```

The fifty-two exact checks record the complete scalar-output census,
original mass and auxiliary species, the odd-hatted-word exclusions,
the full open one-Yukawa source bubble and scalar-defect bubble, and
the linear-superpotential and antifield-cycle exclusions.

The result closes this **one original completed Konishi source** in
the gaugeless renormalizable chiral theory.  General gauge couplings,
charged-source gauge restoration, other source polynomials, and the
full \(Q_1,Q_2,Q_3\) remain separate calculations.
