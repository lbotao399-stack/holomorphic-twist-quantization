# \(g^3 t^2\) source-antifield spectator triangles for BMHV \(bb\)

Use the [repaired \(g^2t^2\) conventions](bmhv-bb-xi2-curvature-terminal.md),
with \(O_b=\kappa^{AB}\widehat f_A\widehat f_B/16\),
\(\widehat f_A=\bar f_{++,A}+2it\theta_A\),
\(\theta_A=\lambda_A^{\ddagger-}\), and \(\xi=t(-1,0,0,0)^T\).
Define \(K=g^2C_{\rm adj}/(4\pi)^2\) and
\(G=\theta_A C^A{}_{DF}V^D_{+\dot a}\bar\lambda^{\dot a F}\).
All external momenta and vector polarizations are physical
four-dimensional ones, with no on-shell restriction. The external
fields in this row are one vector, one gaugino and one antifield.

We keep the antifield on the unvaried source letter \(2it\theta\).
The marked variation on the other letter is
\[
 H_{f,A}^{\rm conn}=-2ig C_{ABC}\hat V_m^B e_+\Gamma^m\lambda^C
\]
after stripping \(t\). Its linear hat derivative has only one
propagating end, and does not contribute a primitive loop with
the antifield spectator. With the connection mark the only ordinary
cycles in this row are two gaugino currents or one gaugino current
and one three-vector vertex. The exterior gaugino on the mark would
give the same-reference single-hat bilinear, which vanishes.
A four-vector vertex cannot absorb the marked fermion.

## Local UV extraction, not a kinematic restriction

This three-leg row is logarithmic after extracting the
evanescent numerator and has no derivatives in its surviving local
polynomial. Set external momenta to zero **only in the UV Taylor
integrand**, keeping an auxiliary positive mass-squared \(\Delta\)
in its radial denominators. For generic nonexceptional external
momenta the UV subtraction improves the difference by one power of
loop momentum, so the evanescent remainder vanishes in the limit
\(d=4-2\epsilon\to4\). The auxiliary mass is not part of the action
or of any finite counterterm. Let \(h=d-4\). The radial identities
used for both graphs are
\[
 h\int\frac{d^d k}{(2\pi)^d}\frac{k^2}{(k^2+\Delta)^3}
     \longrightarrow -\frac{2}{(4\pi)^2},\qquad
 \int\frac{d^d k}{(2\pi)^d}\frac{\hat k^2}{(k^2+\Delta)^3}
     \longrightarrow -\frac{1}{2(4\pi)^2}.
\]
Barred angular second moments carry \(1/d\), before taking the limit.
Write \(e_+\bar{\not V}\lambda^F=i V_{+\dot a}\bar\lambda^{\dot a F}\).

## S1. Two gaugino currents

With the marked \(\lambda^C(k)\) and \(\hat V^B(-k)\),
the first current carries the exterior barred \(V^D\) and
takes \(\lambda^C(-k)\) to an ordered \(\lambda^I(k)\).
The second takes \(\lambda^I(-k)\) and \(\hat V^B(k)\), and
emits \(\lambda^F\). Linearizing in the exterior field cancels
the second current's \(1/2\); the two Wick orientations at the
first current cancel its \(1/2\). No closed fermion cycle or odd
Wick crossing occurs in this ordering. The two ordinary action
insertions have product of expansion signs \(+\). The colour is
\[
 C_{ABC}C_{CDI}C_{IBF}=-\tfrac12 C_{\rm adj} C_{ADF}.
\]
After the two \(-i\) covariance factors, the overall scalar is
\(-i g^3 C_{\rm adj}C_{ADF}\) for the marked single letter.

The one-hat-slash terms are odd. The two-hat-slash term is
\(h\hat k^2 e_+\bar{\not V}\) and gives zero in the finite limit:
\(h\) is explicit and the hatted radial integral is already finite.
The two-barred-slash term reduces as
\[
 \sum_m e_+\Gamma^m\bar{\not k}\bar{\not V}\bar{\not k}
           \hat\gamma_m=-h\,e_+\bar{\not k}\bar{\not V}\bar{\not k}.
\]
This yields \(2h\,e_+\bar{\not V}k^2/d\) under the angular integral.
Its finite radial-spin factor is \(-e_+\bar{\not V}/(4\pi)^2\).
The single-letter amplitude is therefore
\(-gK C_{ADF}V^D_{+\dot a}\bar\lambda^{\dot a F}\).
Including the two source markings and the \(2i\theta/16\)
spectator normalization gives \(\mathcal A_{\rm S1}=-i gK G/4\).

## S2. Three-vector vertex and one gaugino current

Use the same marked momenta. The three-vector action vertex
receives \(\hat V^B(k)\), \(V^I(-k)\), and the exterior barred \(V^D\).
The ordinary gaugino current joins \(V^I(k)\) to \(\lambda^C(-k)\)
and emits \(\lambda^F\). The six vector permutations reduce, after
contracting the exterior vector, to the ordered tensor with one
source hat index \(m\) and internal current index \(j\):
\[
 ig C_{BID}\left[-2\hat g_{mj}(\bar k\cdot V^D)
                       +V_j^D\hat k_m\right].
\]
Both terms are needed: the first has a hatted current index and
the second a barred one. The colour contraction is
\(C_{ABC}C_{BID}C_{CIF}=+\tfrac12 C_{\rm adj}C_{ADF}\).
The scalar from the mark, one covariance, and the \(ig\) vector
vertex is \((-2i)(-i)i=-2i\); the two action expansion signs
multiply to \(+\). Thus the scalar including colour is again
\(-i g^3 C_{\rm adj} C_{ADF}\).

The first tensor yields \(2h(\bar k\cdot V)e_+\bar{\not k}\),
and the second yields \(\hat k^2 e_+\bar{\not V}\), up to odd
hat momenta. They give \(-1\) and \(-1/2\) in units
\(e_+\bar{\not V}/(4\pi)^2\). Hence the single-letter amplitude is
\(-3gK C_{ADF}V^D_{+\dot a}\bar\lambda^{\dot a F}/2\),
and \(\mathcal A_{\rm S2}=-3i gK G/8\).

The verified spectator sum is
\[
 \boxed{\mathcal A_{\rm source\,antifield}=-\tfrac58\,i g K G.}
\]
It reproduces the magnitude of the manuscript's single-letter
connection prediction for this application by direct tensor
reduction. The [replay](replay-bmhv-bb-g3-spectators.py) checks
the colour factors in \(\mathrm{SU}(2)\) and \(\mathrm{SU}(3)\),
the barred Clifford sum, and the signed rational arithmetic.
It is a subtotal, not evidence that the nonspectator diagrams cancel.

## Bulk \(t^2\) antifield terminal in this projection

The projected \(\theta\) component of the bare \(t^2\) bulk
\(\Delta_0\) terminal vanishes for **either** choice of connection
index \(M\), not just for a barred connection attached to the mark.
As in the two-leg calculation, the two trace terms cancel and the
chiral closure vector vanishes. In the first term
\(\gamma^M\gamma^N\xi_0(\bar\xi_0\gamma_N\lambda)\),
the barred-barred contribution vanishes by the commuting chiral
Fierz contraction. A mixed pair of indices contains a single hat
matrix between the reference spinors and vanishes. A pair of
hatted indices leaves the four-dimensional spinor proportional
to \(\xi_0\); its minus component, selected by \(\theta\), is zero.
This rules out the primitive \(\Delta_0\) diagrams with this
exterior antifield directly at the bulk defect, even when an
ordinary three-vector vertex transports a hatted connection.
This is not a statement about all bulk-bridge subtraction terms
or exterior antifields in other components.
