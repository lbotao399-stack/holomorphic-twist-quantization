# Original mass insertions and the complete one-loop pure-superpotential bulk restoration

The one-loop pure-superpotential result extends to arbitrary
renormalizable superpotentials, with the original auxiliary fields kept:

\[
W=w_i\phi^i+\frac12m_{ij}\phi^i\phi^j
  +\frac16y_{ijk}\phi^i\phi^j\phi^k,
\qquad
\bar W=\bar w^i\bar\phi_i+\frac12\bar m^{ij}\bar\phi_i\bar\phi_j
  +\frac16\bar y^{ijk}\bar\phi_i\bar\phi_j\bar\phi_k.
\tag{1}
\]

The tensors \(m,y\) and their barred counterparts are symmetric in
their original slots.  The barred couplings can be treated as independent
Euclidean variables.  The calculation is at zero gauge coupling, in the
fixed flavour pairing of the original Majorana continuation.

**Result.** The finite derivative terms are exactly those in
[the original quadratic calculation](chiral_quadratic.md).  The
field-dependent finite scalar-potential restoration is minus the
polynomial in [the quartic calculation](chiral_quartic.md), with the
actual second derivatives

\[
W_{ij}=m_{ij}+y_{ijk}\phi^k,
\qquad
\bar W^{ij}=\bar m^{ij}+\bar y^{ijk}\bar\phi_k.
\tag{2}
\]

There are no additional local fermion-mass, auxiliary/scalar, or
auxiliary-linear restoring terms.  The field-independent part of the
determinant polynomial is a vacuum normalization, which the Ward identity
does not fix.  This closes the physical local **one-loop
pure-superpotential bulk** restoration in the original linear off-shell
normalization.  Gauge terms, composite-source restoration and complete
\(Q_1,Q_2,Q_3\) remain separate calculations.

## 1. All original mass-insertion words are evaluated

The bilinear Majorana mass vertices are the same original chiral blocks
as the scalar-background Yukawa vertices, with \(y\phi\) replaced by
\(m\).  The ultraviolet local potential has total mass/background
degree four.  Its complete ordered words therefore have four entries
chosen from

\[
(m_{ij}),\quad (y_{ijk}\phi^k),\quad
(\bar m^{ij}),\quad(\bar y^{ijk}\bar\phi_k).
\]

All \(4^4=256\) words are explicitly retained in the certificate.
Their numbers by scalar-field degree are

| Scalar fields | Original bilinear mass insertions | Ordered words |
| --- | ---: | ---: |
| 0 | 4 | 16 |
| 1 | 3 | 64 |
| 2 | 2 | 96 |
| 3 | 1 | 64 |
| 4 | 0 | 16 |

The spinor numerator depends on the actual chirality at each position,
and is calculated in the original formal barred/hatted Clifford algebra.
The finite coefficient of each literal flavour trace is \(1/24\) for
four equal chiralities, \(-5/24\) for the two alternating chiralities,
and \(-1/12\) otherwise, in units \(1/(16\pi^2)\).
Only cyclic trace identities are applied, leaving 70 cyclic words.

The full original scalar/auxiliary Hessian gives 64 ordered closed paths
after the same choices of masses and scalar backgrounds.  Each path
retains its two scalar and two auxiliary propagators.  Their poles cancel
the corresponding fermion poles for every cyclic flavour word.  This
checks the mass extension before commuting any matrices or assigning a
scalar mass eigenvalue.

Thus the full finite local determinant polynomial, in units
\(1/(16\pi^2)\), is exactly

\[
\begin{aligned}
\operatorname{tr}\Bigg\{&
\frac{(m_{ij}+y_{ijk}\phi^k)^4
 +(\bar m^{ij}+\bar y^{ijk}\bar\phi_k)^4}{24}\\
&-\frac13(m_{ij}+y_{ijk}\phi^k)^3
              (\bar m^{ij}+\bar y^{ijk}\bar\phi_k)\\
&-\frac13(m_{ij}+y_{ijk}\phi^k)
              (\bar m^{ij}+\bar y^{ijk}\bar\phi_k)^3\\
&-\frac13(m_{ij}+y_{ijk}\phi^k)^2
              (\bar m^{ij}+\bar y^{ijk}\bar\phi_k)^2\\
&-\frac5{12}(m_{ij}+y_{ijk}\phi^k)
              (\bar m^{ij}+\bar y^{ijk}\bar\phi_k)
              (m_{ij}+y_{ijk}\phi^k)
              (\bar m^{ij}+\bar y^{ijk}\bar\phi_k)
\Bigg\}.
\end{aligned}
\tag{3}
\]

Every parenthesized array in (3) is a matrix in the fixed original
Majorana flavour basis.  Its products use the fixed identity pairing of
that continuation.  A product of two holomorphic arrays is not being
declared a covariant complex-flavour contraction.  All its ordered terms
are actual regulator terms which the finite restoration cancels.

The argument uses original bilinear mass insertions in the ultraviolet
expansion.  It never substitutes a four-dimensional massive propagator
for the original BMHV propagator.  The separately verified one-flavour
resummation has the nontrivial original denominator

\[
(k^2+W''\bar W'')^2-\hat k^2(W''+\bar W'')^2,
\]

so that replacement would give a different calculation.

## 2. The complete massive auxiliary covariance

At zero auxiliary background, but arbitrary scalar background, the full
original bosonic Hessian acts on
\((\phi,\bar\phi,F,\bar F)\):

\[
\begin{pmatrix}
0&-k^2 1&(W_{ij})&0\\
-k^2 1&0&0&(\bar W^{ij})\\
(W_{ij})&0&0&1\\
0&(\bar W^{ij})&1&0
\end{pmatrix}.
\tag{4}
\]

It anticommutes with the diagonal matrix having block signs
\((+1,-1,-1,+1)\).  Its inverse therefore anticommutes with the same
matrix.  Since the covariance is minus that inverse, its exact zero
blocks are

\[
\begin{gathered}
\langle\phi\phi\rangle=\langle\bar\phi\bar\phi\rangle=0,
\qquad
\langle FF\rangle=\langle\bar F\bar F\rangle=0,\\
\langle F\bar\phi\rangle=\langle\bar\phi F\rangle=0,
\qquad
\langle\bar F\phi\rangle=\langle\phi\bar F\rangle=0.
\end{gathered}
\tag{5}
\]

The remaining blocks are retained.  In particular
\(\langle\phi F\rangle\) and
\(\langle\bar\phi\bar F\rangle\) are generally nonzero.
The executable inverts the entire matrix with noncommuting symmetric
mass matrices and records all sixteen covariance blocks, not just the
zeros.  The block-sign proof establishes (5) for arbitrary flavour
matrices and also for the differential-operator Hessian with
nonconstant scalar backgrounds.

Zero auxiliary background is only the expansion point used to calculate
the coefficients of the auxiliary fields.  The auxiliary fields are
not eliminated.  Differentiating the full determinant with respect to
\(F\) inserts its original scalar/scalar Hessian block.  Its trace
contracts with \(\langle\phi\phi\rangle=0\); the barred derivative
is zero for the corresponding reason.  Since (5) holds for every scalar
background, all scalar derivatives of these zero one-auxiliary
amplitudes are also zero.  The same-chirality second auxiliary
derivatives vanish as well.  The mixed \(F\bar F\) derivative is
nonzero and is retained.

The fermion determinant has no auxiliary-background dependence.  Thus
there is no missing one-loop local term linear in \(F\) or
\(\bar F\), even with arbitrary masses.

## 3. Original massive graph audit

Using all nonzero blocks of the full covariance, and allowing every
Majorana chirality on internal fermion lines, the independent census
finds zero one-loop one-particle-irreducible graphs in all eighteen
channels consisting of:

- The four auxiliary/scalar two-point choices.
- The two same-chirality auxiliary two-point choices.
- The two same-chirality fermion two-point choices.
- All six auxiliary/scalar/scalar three-point choices.
- All four same-chirality fermion/fermion/scalar three-point choices.

The zeros are species statements that remain valid after arbitrarily
many original bilinear mass insertions.  For example, two external
same-chirality fermions require two same-chirality Yukawa vertices; their
connecting scalar line is one of the zero blocks (5).  The nonzero mixed
auxiliary and opposite-chirality fermion channels are separately
recorded and are not discarded.

For opposite-chirality external fermions, no momentum-independent mass
or Yukawa bilinear is a barred Lorentz scalar.  The independent massless
review also checks all eight full open local triangle words, including
the hatted angular contraction.  Mass insertions lower the ultraviolet
degree and cannot create a new renormalizable local Yukawa coefficient.

## 4. Why no remaining mass-dependent local term is missing

At one loop, the finite physical breaking obtained from an evanescent
numerator is local.  Its ultraviolet Taylor coefficient is polynomial
in masses and external momenta.  This permits the following complete
dimension audit:

| Local structure | Allowed mass degree | Calculation |
| --- | ---: | --- |
| Scalar derivative bilinear | 0 | Original quadratic packet |
| Fermion derivative bilinear | 0 | Original quadratic packet |
| Mixed auxiliary bilinear | 0 | Original quadratic packet |
| Same-chirality auxiliary bilinear | 0 | Exact zero covariance/graph audit |
| Fermion mass bilinear | 1 | Exact scalar-species zero; opposite chirality has no scalar tensor |
| Auxiliary/scalar bilinear | 1 | Full original covariance and graph audit |
| Auxiliary linear term | 2 | Exact full-determinant derivative zero |
| Auxiliary/scalar/scalar or local Yukawa vertex | 0 | Complete original triangle audit |
| Scalar potential with one, two, three, or four fields | 3, 2, 1, or 0 | All 256 original mass/background words |
| Field-independent term | 4 | Independent vacuum normalization |

The local kinetic coefficients therefore do not acquire a new mass
dependence.  Their finite restoring terms remain exactly

\[
\begin{aligned}
\frac1{16\pi^2}\Bigg[&
\frac16\bar y^{imn}y_{jmn}
  \partial_\mu\bar\phi_i\partial^\mu\phi^j\\
&+\frac1{12}\sum_{m,n}y_{imn}y_{jmn}
  \partial_\mu\phi^i\partial^\mu\phi^j\\
&+\frac1{12}\sum_{m,n}\bar y^{imn}\bar y^{jmn}
  \partial_\mu\bar\phi_i\partial^\mu\bar\phi_j
\Bigg],
\end{aligned}
\tag{6}
\]

where \(\mu\) is a barred spacetime index.  The physical
field-dependent potential restoring action is minus (3).

The linear coefficients \(w_i,\bar w^i\) do not enter the original
Hessian.  Their one-ended vertices cannot lie in a loop
one-particle-irreducible graph.  They therefore generate no additional
one-loop bulk counterterm in this off-shell calculation.  This argument
does not choose a vacuum or substitute an auxiliary field equation.

The original matter-antifield vertices still have a single dynamical
endpoint because the off-shell supersymmetry transformations remain
linear and independent of \(W\).  A loop attached to such a vertex has
a bridge.  No additional one-loop one-particle-irreducible antifield
counterterm is required in this sector.

## 5. All one-flavour scalar coefficients

For one flavour, let the original mass and cubic couplings be
\(m,\bar m,y,\bar y\).  The following table is the complete finite
effective-action potential in units \(1/(16\pi^2)\); its
field-dependent negative is the restoring potential:

| Scalar monomial | Exact coefficient |
| --- | --- |
| \(1\) | \((m^4+\bar m^4)/24-(m^3\bar m+m\bar m^3)/3-3m^2\bar m^2/4\) |
| \(\phi\) | \(y[m^3/6-m^2\bar m-\bar m^3/3-3m\bar m^2/2]\) |
| \(\bar\phi\) | \(\bar y[\bar m^3/6-m\bar m^2-m^3/3-3m^2\bar m/2]\) |
| \(\phi^2\) | \(y^2[m^2/4-m\bar m-3\bar m^2/4]\) |
| \(\phi\bar\phi\) | \(-y\bar y[m^2+\bar m^2+3m\bar m]\) |
| \(\bar\phi^2\) | \(\bar y^2[\bar m^2/4-m\bar m-3m^2/4]\) |
| \(\phi^3\) | \(y^3[m/6-\bar m/3]\) |
| \(\phi^2\bar\phi\) | \(-y^2\bar y[m+3\bar m/2]\) |
| \(\phi\bar\phi^2\) | \(-y\bar y^2[\bar m+3m/2]\) |
| \(\bar\phi^3\) | \(\bar y^3[\bar m/6-m/3]\) |
| \(\phi^4\) | \(y^4/24\) |
| \(\phi^3\bar\phi\) | \(-y^3\bar y/3\) |
| \(\phi^2\bar\phi^2\) | \(-3y^2\bar y^2/4\) |
| \(\phi\bar\phi^3\) | \(-y\bar y^3/3\) |
| \(\bar\phi^4\) | \(\bar y^4/24\) |

The first row is not determined by the supersymmetry Ward identity.
Choosing zero finite vacuum counterterm means omitting the constant part
of minus (3).  Choosing cancellation of the complete Gaussian vacuum
contribution instead includes that constant.  The field-dependent
restoration is the same in both choices.

## 6. Verification and scope

```bash
python stage30/q3_massive_superpotential.py --check
```

The certificate retains all 256 ordered mass/background words, all 64
original scalar/auxiliary paths, all sixteen massive covariance blocks,
the eighteen exact zero channels and the nonzero channels, all fifteen
one-flavour coefficients, and an independent noncommuting-matrix
polynomial comparison.  The finite local identities can first be
calculated at infrared-safe masses and nonexceptional momenta and then
continued as polynomial local counterterms to degenerate or zero masses.

The result is a complete one-loop **pure-superpotential bulk** restoring
action for (1), with the declared original continuation and off-shell
normalization.  It supplies needed inputs for general gauge theory; it
does not supply the mixed gauge/Yukawa restoring terms, arbitrary
composite source contacts, complete two- or three-loop bulk restoration,
or physically normalized \(Q_1,Q_2,Q_3\).
