# A constant hatted spinor is not fixed by its normalized scalar pairing

The original source convention in Stage 25 specifies the commuting
hatted spinor by \(s_0^T\hat C s_0=1\), with symmetric \(\hat C\) and
antisymmetric \(\hat C\Gamma^m\). This gives

\[
s_0^T\hat C\Gamma^m s_0=0,
\qquad
s_0^T\hat C\Gamma^{[m}\Gamma^{n]}s_0=0.
\]

It does **not** give the analogous rank-three identity. Transposing the
three-gamma word gives

\[
\left(\hat C\Gamma^{[m}\Gamma^n\Gamma^{p]}\right)^T
=\hat C\Gamma^{[m}\Gamma^n\Gamma^{p]}.
\tag{1}
\]

Antisymmetrization has weight \(1/3!\). Thus a commuting spinor can
have a nonzero rank-three bilinear. Two such bilinears can have all
three hatted indices contracted between different fermion paths.
Taking a scalar Clifford trace separately on each path would remove
this tensor without proving that its coefficient vanishes.

## Exact counterexample and complete quartic identity

The program constructs eight real, antisymmetric, sixteen-dimensional
matrices obeying the original sign convention

\[
\{\Gamma^m,\Gamma^n\}=-2\delta^{mn},\qquad \hat C=1.
\]

For an arbitrary commuting sixteen-component spinor, the complete
quartic identity is

\[
\boxed{
\sum_{1\le m<n<p\le8}
\left(s_0^T\Gamma^m\Gamma^n\Gamma^p s_0\right)^2
=7\left[
(s_0^T s_0)^2-
\left(s_0^T\Gamma^1\Gamma^2\Gamma^3\Gamma^4
                 \Gamma^5\Gamma^6\Gamma^7\Gamma^8s_0\right)^2
\right].}
\tag{2}
\]

Summing over all ordered triples instead multiplies both sides by six.
Every one of the 3,876 degree-four monomial coefficients in the
sixteen independent commuting spinor entries is checked exactly.
The program also checks the complete Clifford relations, transpose
identities and every rank-three trace.

The two unit spinors with nonzero entries respectively
\((1,0,\ldots,0)\) and
\((1/\sqrt2,1/\sqrt2,0,\ldots,0)\) obey the same original scalar
normalization. In the displayed realization their eight-gamma
bilinears are respectively zero and one. Therefore (2) gives

| normalized commuting spinor | increasing-triple sum | ordered-triple sum |
|---|---:|---:|
| first vector | \(7\) | \(42\) |
| second vector | \(0\) | \(0\) |

All rank-one and rank-two bilinears vanish for both. Every normalized
rank-three matrix trace is zero in this realization. Consequently a
trace on each fermion path predicts zero for both states and disagrees
with the first one.

## Consequence and limit

The constant-spinor normalization alone does not determine the
contracted rank-three tensor. It is independent continuation data.
This integer-dimensional counterexample is not an analytic
continuation to \(d-4=-2\epsilon\), and it assigns no two-loop
coefficient. Its role is to disprove a general algebraic replacement
of the stated constant spinor by a normalized trace.

For a particular graph sum, one may instead prove that every
independent rank-three coefficient is zero before taking its physical
limit. The proposed leading mixed-source cancellation of adjacent
equal-momentum hatted slashes is such a separate, graph-specific
argument. The present certificate does not assume that cancellation
and does not obstruct it.

```bash
python stage28/chiral_hat_state.py --check
```
