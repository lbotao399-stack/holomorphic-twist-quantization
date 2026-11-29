# Independent review of the massive superpotential extension

Reviewer: root agent, independently of the author of
`q3_massive_superpotential.py`. This is an internal review.

The extension follows from original bilinear mass insertions. It does
not presume that the original BMHV fermion propagator is the usual
four-dimensional massive propagator. The latter substitution would be
incorrect for this continuation.

## 1. Full auxiliary covariance

The Hessian in the calculation has nonzero entries only between the
two sets of original fluctuations
\((\phi,\bar F)\) and \((\bar\phi,F)\). Consequently its
inverse has the same off-diagonal block structure. This proves all eight
stated zero covariance blocks for arbitrary symmetric, noncommuting
mass matrices, including their scalar-background additions.

The nonzero mixings cannot be dropped. Direct solution of the four
original Hessian equations gives, for example,

\[
\begin{aligned}
\langle\phi\bar\phi\rangle
 &=\left[k^2 1+(\bar W^{ij})(W_{ij})\right]^{-1},\\
\langle\phi F\rangle
 &=-\left[k^2 1+(\bar W^{ij})(W_{ij})\right]^{-1}
    (\bar W^{ij}),\\
\langle F\bar F\rangle
 &=-k^2\left[k^2 1+(\bar W^{ij})(W_{ij})\right]^{-1}.
\end{aligned}
\]

The reversed barred formulas have the reversed matrix order. These
expressions use the fixed matrix pairing already declared in the main
note. They are exact inverse-Hessian identities, with every auxiliary
field retained as an independent argument.

In particular, a trace with one \(F\)-variation of the Hessian uses
the zero scalar covariance \(\langle\phi\phi\rangle\). It
vanishes for an arbitrary scalar background, so differentiating it with
respect to any scalar field cannot produce a missing local
\(F\phi\) or \(F\phi\phi\) term. Two same-chirality auxiliary
variations also vanish. The mixed \(F\bar F\) variation remains.

This argument concerns Taylor coefficients about zero auxiliary
background. It is not an auxiliary equation of motion and does not set
the auxiliary fields to their stationary values.

## 2. Mass-dependent local terms

A renormalizable physical local scalar potential has total dimension
four. Therefore the original ultraviolet mass/background expansion
requires exactly four entries from the holomorphic and antiholomorphic
mass/background matrices. Their 256 ordered words, including the 70
cyclic trace classes, retain the original noncommuting order.

Their numbers at each scalar degree are the binomial counts

\[
2^4\binom40=16,\quad
2^4\binom41=64,\quad
2^4\binom42=96,\quad
2^4\binom43=64,\quad
2^4\binom44=16.
\]

The original mass vertices have precisely the same chiral blocks as
the scalar-background vertices. Thus the independently verified
sixteen-word angular factors apply to each of these literal mass words.
The original auxiliary paths cancel the ordinary pole trace by trace.
No mass diagonalization or commuting-matrix assumption is required.

The local derivative terms and \(F\bar F\) term have already used
their full engineering dimension and hence admit no positive mass
power. Their local regulator-breaking coefficients are the original
massless ones. The possible lower-dimensional structures require
separate checks; the main note supplies them rather than importing
massless exclusions:

- A same-chirality fermion two-point graph requires a zero same-
  chirality scalar covariance between its two original Yukawa vertices.
- An opposite-chirality fermion mass bilinear is not a scalar under the
  barred Lorentz group.
- The complete auxiliary-linear and auxiliary/scalar terms vanish by
  the full Hessian identity above.
- All remaining local cubic auxiliary or Yukawa terms are mass degree
  zero and obey the separately checked original triangle exclusions.

The coefficient \(w_i\) has no Hessian entry. Its one-ended original
vertex is a bridge in any putative loop graph, so there is no overlooked
one-loop one-particle-irreducible dependence on that coefficient.

## 3. Scope and normalization

The field-dependent part of the displayed finite potential must be
canceled in the specified restored bulk action. Its field-independent
part is a vacuum normalization; the Ward identity cannot determine it.
The calculation correctly separates those statements.

The review finds the extension complete for the physical local
one-loop **pure-superpotential bulk coefficient**, in the original
linear off-shell continuation and declared finite normalization. The
full matrices use the original fixed hatted flavour pairing, so the
separate restoring polynomials need not be gauge covariant. Mixed gauge
terms and gauge-dependent source restoration remain separate.

This result does not compute source normal products, current matching,
or two-/three-loop restoring actions. In particular, none of the 256
mass/background words is being counted as a solved general \(Q_3\)
graph. The author's complete exact certificate and the independent
massless Clifford review are the numerical checks; the new mass
extension is additionally supported by the covariance and dimension
proofs above.
