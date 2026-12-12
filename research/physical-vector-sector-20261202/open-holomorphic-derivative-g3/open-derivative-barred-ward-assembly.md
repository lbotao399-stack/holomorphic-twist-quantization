# Barred source Ward difference and its bulk scale test

Use the same open-color first relative holomorphic derivative and two
nonexceptional single-longitudinal probes as the [triangle and box
calculation](open-derivative-barred-triangle-box-partners.md). All coefficients
below use its source normalization and strip the common rigid ghost and
loop factor. The difference is incoming minus outgoing. It is an
amputated source-sector result, not the complete one-loop differential.

## Ordinary barred source terms

Add the five signed higher-propagator source partners, the genuine
bubbles, and the nonlinear Euler variation of the lower antifield
source. In particular the latter has internal momentum q+p1, not q.
The analytic bubble result before numerical kinematics contains just
two logarithms after the exact spectator-scale cancellation:
$$
 \frac{3F_2}{8}(2q_1 E_1-3(p_1)_1 E_q)\log\frac{\mu^2}{q^2}
 -\frac{3F_2}{8}(3a-2b)E_1\log\frac{\mu^2}{(q+p_1)^2}
 -\frac{3F_2}{4}\big[(q_1+3(p_1)_1-2b)E_1+3(p_1)_1E_q\big].
$$
Here $q,p_1,p_2$ are the gluino and vector momenta, subscripts
$1,2$ on their components mean $+\dot 1,+\dot 2$, $a=q_1+(p_1)_1$,
$b=(p_2)_1$,
$E_q=q_2\bar\lambda_{\dot 1}-q_1\bar\lambda_{\dot 2}$,
$E_1=(p_1)_2\bar\lambda_{\dot 1}-(p_1)_1\bar\lambda_{\dot 2}$, and
$F_2=(p_2)_2V_1^{(2)}-(p_2)_1V_2^{(2)}$.
All momenta in the logarithms are Euclidean; the source transfer has
not been set to zero.

| Probe | Signed ordinary barred source pole | Independent bulk pole | Finite source part at mu²=1 | Finite source part at mu²=2 |
|---|---:|---:|---:|---:|
| 1 | 6 | -6 | -9.684989247 + 5.301211047 i | -5.526106163 + 5.301211047 i |
| 2 | 3 - 6i | -3 + 6i | -1.147883237 + 11.161911461 i | 0.931558304 + 7.003028377 i |

The two ordinary source poles agree exactly with
$-3(a-b)E_1F_2/2$, the negative of the independently computed bulk
canonical plus coupling bracket. The measured finite scale variation
is the source pole times $\log 2$. Both checks use all ordinary barred
radial terms, including the convergent contributions to the boxes.

## Local terms and why the bulk cannot be replaced by a local fit

For this fixed SU(3) color choice with the first vector longitudinal
but otherwise arbitrary momenta and second polarization, direct
contraction of the independent Taylor and parameter-first hat tables gives
$$
\text{hatted unmarked difference}=
 \frac{F_2}{64}\left[(13q_1+5(p_1)_1-8b)E_1-33(p_1)_1 E_q\right].
$$
The upper antifield entry is identically zero on this witness, not in
the general tensor. The incoming connection minus outgoing rigid part
is exactly $-(p_1)_1 F_2(2E_q+E_1)/8$.
The bare marked local amplitude, kept separate, is
$$
 -\frac{F_2}{8}\left[(14q_1+13(p_1)_1-15b)E_1+9(p_1)_1E_q\right].
$$
These are exact polynomials in the routed jets, not fits to the two
samples, and are not an independent computation of the finite bulk
contribution.

Let $P(k)$ be the signed ordinary source pole on this projection,
with $k$ indicating all three momenta and with the first longitudinal
polarization equal to its momentum. Let $A(k;\mu)$ be the finite
ordinary barred source difference. At a common rescaling $k\mapsto
u k$, with fixed $\mu$, each massless dimensionally continued graph
scales as $u^{3-2\epsilon}$ (the momentum in the longitudinal
polarization counts as one power). In the subtracted finite part this
implies
$$
 A(u k;\mu)=u^3\big[A(k;\mu)-P(k)\log(u^2)\big].
$$
Equivalently, all parameter variances and bubble invariants inside the
logarithms rescale by $u^2$, whereas the rational terms are
homogeneous. This is an obstruction to completing this **partial**
source Ward difference with only local finite polynomials: a nonzero
pole on either witness forces a logarithmic bulk contribution with the
opposite scale slope, irrespective of the freedom to add local
counterterms. It does not determine the momentum dependence or
constant term of that contribution. In particular the already paired
marked bulk defect and its finite restoring counterterm are not the
ordinary off-shell bulk form factors needed in this test.

The next direct calculation is the one-loop bulk BV bracket with the
tree source, at the same nonzero transfer. The quadratic bulk
antifield/field and field/field form factors enter the cubic tree
source, and the cubic bulk form factors act on the quadratic source.
The relative signs and the scale slope above provide checks on that
calculation, not a means of assigning its finite amplitude.

Replay from the Stage 36 work directory after generating the barred
partner shards and earlier exact marked and explicit hat tables:

```sh
python check-open-derivative-barred-ward-assembly.py out out/open-relative-barred-sector
```
