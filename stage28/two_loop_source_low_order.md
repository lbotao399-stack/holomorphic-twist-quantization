# Vanishing of the lowest-coupling ordinary source counterterms

The original source is the completed
\(\mathfrak f^A\mathfrak f^B\mathfrak f^C\), including its
\(\lambda_-^\ddagger\) terms. At one loop, its ordinary source
counterterms at orders \(g^0\) and \(g^1\) vanish through degree one
in the rigid supersymmetry ghost. This statement includes open
antifield outputs. It concerns the ordinary source, before taking
its quantum variation.

Consequently, in the specified zero-finite-source prescription,

\[
\left.(S_{\mathrm{ct}}^{(1)},\delta\mathcal O^{(1)})
\right|_{g^3,\,\Xi^1}=0.
\]

The bulk counterterms here have their ordinary perturbative degrees:
quadratic terms begin at \(g^2\), and cubic terms begin at \(g^3\).
The other source and classical-partner terms are not assigned zero.

## 1. The full ordinary two-curvature bubble

Use the already defined original curvature vector
\(H_\mu(k)=\delta\mathfrak f_{\mathrm{lin}}(k)/\delta V_\mu(k)\).
Its exact manuscript sigma matrices give

\[
k^\mu H_\mu(k)=0,\qquad
H(k)\cdot H(q)=0,\qquad
p\cdot H(k)=-k\cdot H(p).
\]

Contract both original source vectors with the complete cubic
Yang–Mills vertex. With all three vertex momenta incoming, they are
\(k,p-k,-p\). The full numerator is

\[
\begin{aligned}
H_\mu(k)H_\nu(p-k)
\bigl[&\delta^{\mu\nu}(2k-p)^\rho
+\delta^{\nu\rho}(2p-k)^\mu
+\delta^{\rho\mu}(-p-k)^\nu\bigr]
&=-2\bigl(k\cdot H(p)\bigr)H^\rho(p).
\end{aligned}
\]

The internal loop is the full dimensional loop. Its external
momentum may have both barred and hatted components. Barred rotational
covariance gives

\[
\int\frac{\mathrm d^{\,4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{\bar k_\mu}{k^2(k-p)^2}
=\bar p_\mu\,\text{a scalar function of }p^2.
\]

The displayed numerator therefore integrates to zero, since
\(p\cdot H(p)=0\). If the output vector index is hatted, the only
surviving original cubic tensor is proportional to
\(H(k)\cdot H(p-k)=0\), before integration. No assumption that the
open subgraph's hatted external momentum vanishes has been made.

This argument proves zero for the complete meromorphic amplitude,
including its poles and every positive power of \(\epsilon\).
The executable retains and records the nonzero unintegrated numerator.

## 2. The original antifield vertex

The nonlinear supersymmetry transformation also supplies the
original vertex \(\Lambda^\ddagger\Sigma^{\mu\nu}\Xi V_\mu V_\nu\).
It must be included in the ordinary source calculation. Its bubble
has the full matrix numerator

\[
\sum_{\mu,\nu}H_\mu(k)H_\nu(p-k)\Sigma^{\mu\nu}.
\]

After loop integration, the tensor multiplying
\(\Sigma^{\mu\nu}\) is a scalar multiple of
\(H_\mu(p)H_\nu(p)\). The possible covariance term is zero because
the original curvature matrix multiplied by its transpose is zero.
The remaining tensor is symmetric, whereas
\(\Sigma^{\mu\nu}=-\Sigma^{\nu\mu}\). Every one of its original
sixteen matrix entries is therefore zero. The full unintegrated
matrix is nonzero and is retained in the certificate.

The alternative source with one completed-source antifield and
two linear curvatures has the ordinary cubic-vector bubble of
Section 1. Its antifield is an unchanged spectator, so that bubble
also vanishes with its open antifield index retained.

## 3. Source-only contractions and the full species census

At degree \(g^0\), a one-loop source-only contraction pairs two
linear curvatures. Its numerator is
\(H(k)\cdot H(-k)=0\). This covers the one-field output and the
completed-source antifield output.

At degree \(g^1\), a source-only contraction can contain one nonlinear
curvature. All its pairings fall into three cases:

| Contracted factors | Exact reason for zero |
| --- | --- |
| Two linear curvatures | \(H(k)\cdot H(-k)=0\) |
| The two fields of the nonlinear curvature | Its antisymmetric vector tensor has zero metric contraction |
| One nonlinear-curvature field and one linear curvature | The one-propagator integrand is odd in its loop momentum |

These identities also hold with an auxiliary scalar mass in that
propagator. The result does not depend on discarding a mass pole.

The executable enumerates all connected one-loop graphs with two
external fields at degree \(g^1\), using the original vector,
gaugino, ghost and auxiliary species. It includes the original
gauge-antifield vertices, both nonlinear supersymmetry-antifield
vertices and the quadratic \(\bar c\)-gaugino gauge-fixing mixing.
The allowed rigid-ghost degree is zero or one. Every antifield is
retained as an external source variable.

Only the two-line bubbles in Sections 1 and 2 and the source-only
contractions above are one-particle irreducible. A linear action
antifield vertex has a single propagating leg and is attached by a
bridge, so cannot add a one-particle-irreducible graph. The census
also finds no missed graph using the gauge-fixing mixing.

The exact certificate has **97 checks**. The proof covers every
placement of the original source factors and retains their free
colour indices. It removes the mixed first-order bulk/source bracket
at the stated degree. The variations of the \(g^2\) and higher
source counterterms and the second-order classical-partner
counterterms require the separate source-forest identification.

```bash
python stage28/two_loop_source_low_order.py --check
```
