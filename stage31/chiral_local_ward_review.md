# Complete local scalar–auxiliary source-Ward coefficient

The complete eighteen-class ordinary insertion determines the local
\(\phi F\) term of the two-loop source-Ward operation for
\(\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\), at
zero gauge coupling, zero masses, and coupling degree \(y^3\bar y\).
This conclusion does not require an assumption about a possible
finite two-loop antifield correction.

The two-fermion ordinary/partner/lower-source contribution is also
calculated below. Its completion still requires control of the finite
two-loop antifield sector. Neither statement identifies a complete
physical \(Q_2\).

## 1. All eleven nonzero scalar–auxiliary flavour coefficients

The original source indices \(i,j\) remain independent. The output
indices \(k,\ell\) and the four internal flavour indices are summed.
The complete local \(\phi F\) contribution is

\[
\begin{aligned}
&\frac{i\sqrt2\,\phi^kF^\ell}{(16\pi^2)^2}
\sum_{a,b,c,d}\Bigg[
\frac1{12}\bar y^{abc}y_{\ell ia}y_{bdj}y_{cdk}
+\frac1{27}\bar y^{abc}y_{\ell ad}y_{ibc}y_{djk}\\
&\quad+\frac1{72}\bar y^{abc}y_{\ell ia}y_{bcd}y_{djk}
+\frac1{72}\bar y^{abc}y_{\ell id}y_{abj}y_{cdk}
-\frac1{12}\bar y^{abc}y_{\ell ad}y_{ibd}y_{cjk}\\
&\quad+\frac1{72}\bar y^{abc}y_{\ell id}y_{abd}y_{cjk}
+\frac16\bar y^{abj}y_{\ell ac}y_{icd}y_{bdk}
+\frac1{24}\bar y^{abj}y_{\ell ac}y_{ibd}y_{cdk}\\
&\quad+\frac1{12}\bar y^{abj}y_{\ell ic}y_{acd}y_{bdk}
+\frac1{72}\bar y^{abj}y_{\ell ic}y_{abd}y_{cdk}
+\frac14\bar y^{abc}y_{\ell ad}y_{ibk}y_{cdj}
\Bigg].
\end{aligned}
\tag{1}
\]

The terms are, in order, four-Yukawa classes
\(2,4,5,6,8,9,12,13,14,15\) and auxiliary class \(0\)
of the [complete ordinary table](chiral_ordinary_complete.md).
The remaining seven classes have no such local term. The original
auxiliary field in (1) remains off shell.

For one chiral multiplet the exact sum is

\[
\frac1{12}+\frac1{27}+\frac1{72}+\frac1{72}
-\frac1{12}+\frac1{72}+\frac16+\frac1{24}
+\frac1{12}+\frac1{72}+\frac14
=\frac{137}{216}.
\tag{2}
\]

Thus the complete one-multiplet local \(\phi F\) term is
\[
\frac{137\,i\sqrt2\,\bar y y^3}{216(16\pi^2)^2}\phi F.
\tag{3}
\]

The independent sum of ordinary overall source-counterterm residues is
\(1/9+4/12+1/4=25/36\), agreeing with the complete ordinary
certificate. Those strict poles are removed before the local finite
coefficients in (1) are used.

## 2. Fresh original-species census of the other Ward terms

The exact second-order source identity is

\[
\begin{aligned}
s_2\mathcal O={}&
(\Gamma^{(2)},\mathcal O)
+(\Gamma^{(1)},R^{(1)}\mathcal O)
+(S,R^{(2)}\mathcal O)\\
&-R^{(1)}s_1\mathcal O-R^{(2)}s_0\mathcal O.
\end{aligned}
\tag{4}
\]

The executable implements a fresh labelled matcher, propagator-species
test, connectivity test, and one-particle-irreducibility test. It imports
none of the preceding source-census or graph modules.

| Actual source | Additional original vertices at the required coupling degree | Irreducible \(\phi F\) contractions | Irreducible two-Majorana contractions |
|---|---|---:|---:|
| Actual cubic-antiscalar partner | Three holomorphic vertices, including every Yukawa/auxiliary choice | 0 | 288 |
| Calculated local \(\phi F\) lower source | One holomorphic and one antiholomorphic vertex | 0 | 0 |
| Calculated local \(\psi_+\psi_-\) lower source | One holomorphic and one antiholomorphic vertex | 0 | 16 |
| Calculated local \(\bar\phi F\) lower source | Two holomorphic vertices | 0 | 0 |
| Retained one-field evanescent antiscalar source | Two holomorphic and one antiholomorphic vertex | 0 | 0 |

For the actual partner's \(\phi F\) pool, the fresh count is
exactly 60 connected reducible and 12 disconnected contractions.
There is no irreducible graph. No original auxiliary is removed to
obtain this result.

The \(\bar\phi F\) lower source has no antiauxiliary endpoint in
its allowed action pool, so its \(F\) must be external and leaves
a source bridge. The other scalar/auxiliary lower-source counts are
checked with every allowed cubic pool. A one-field evanescent source
also has a bridge in every connected loop correction. Its hatted
coefficient is retained; no vanishing evanescent numerator is assumed.

Consequently \(R^{(2)}s_0\mathcal O\) and
\(R^{(1)}s_1\mathcal O\) have zero irreducible \(\phi F\)
coefficient at this coupling degree, for every original flavour tensor.

## 3. Exact lower-source two-fermion tensor

The sixteen nonzero lower-source graphs all have a genuine triangle:
two fermion propagators from the two original source rows, joined by
one scalar propagator between a holomorphic and an antiholomorphic
Yukawa vertex. Both source rows are left chiral. One fermion chain
therefore has a hatted numerator, and the other a barred numerator.

At ordered output momenta \(0,p\), the scalar and one fermion
carry \(k\), and the other fermion carries \(k+p\). The exact
mixed tensor is

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{\hat k_M\,\overline{(k+p)}_\mu}
 {(k^2)^2(k+p)^2}\\
&=-\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\hat p_M\bar p_\mu}{p^2}
\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
 {2(1-2\epsilon)\Gamma(1-2\epsilon)}.
\end{aligned}
\tag{5}
\]

The reversed barred/hatted row order has the corresponding exchanged
indices. In the Feynman integral the means are \(-xp\) and
\((1-x)p\). The mixed covariance is zero; the mean product
is \(-x(1-x)\hat p_M\bar p_\mu\). Its beta integral is
\(\Gamma(1-\epsilon)\Gamma(2-\epsilon)/\Gamma(3-2\epsilon)\),
which gives (5).

The scalar coefficient in (5) is finite and tends to \(-1/2\).
The complete matrix multiplying it still contains the explicit
external hatted momentum and both open output spinor indices.
Therefore its local coefficient with no explicit external hatted
momentum is zero. This does not set its continued amplitude to zero.

## 4. What the bulk brackets exclude, and what remains

The inherited one-loop bulk restoration is explicitly antifield-free.
The original gaugeless off-shell transformations are linear, so their
original antifield vertices have one dynamical leg. A loop connected
to such a vertex has a bridge. The same statement applies to the
completed source's explicit auxiliary antifield. Thus the calculated
one-loop ordinary source has no antifield output, and
\((\Gamma^{(1)},R^{(1)}\mathcal O)\) contributes neither
of the local bilinear outputs considered here.

For \((\Gamma^{(2)},\mathcal O)\), differentiation with respect
to the source's explicit \(\bar F^\ddagger\) leaves the original
spectator \(\bar\phi_i\). That term cannot give \(\phi^kF^\ell\)
or two fermions. A finite antifield term acting on \(\psi_+^j\)
likewise leaves this spectator.

There is one further possibility for the two-fermion block: a finite
two-loop restoring term involving the antifield of \(\bar\phi_i\),
the rigid supersymmetry ghost, and one matter fermion. Its allowed
contribution has the form

\[
(\Gamma^{(2)}_{\mathrm{finite,antifield}},\bar\phi_i)\,
\psi_+^j.
\tag{6}
\]

The absence of original one-particle-irreducible antifield loops does
not, by itself, fix such a finite restoring term. Its compatibility
with an additional classical-linear-antifield normalization has not
been demonstrated here.

The distinction has a concrete realization. For one chiral multiplet,
a finite second-order BV canonical change can be generated by
\[
\frac{\hbar^2\bar y y^3}{(16\pi^2)^2}
\int d^4x\,\bar\phi^\ddagger\phi.
\]
Its change of the action contains the
\(\bar\phi^\ddagger Q_0\phi\) term together with the action
and antifield terms required by the canonical change. Since
\(Q_0\phi=-i\sqrt2\psi_-\), it changes the two-fermion
action on the fixed original source. The original loop diagrams
still have their source bridges; this finite local vertex is not
excluded by that graph argument. Fixing independent homogeneous
finite changes to zero excludes adding an arbitrary extra canonical
mixing, but it does not calculate whether the particular required
two-loop restoring solution contains such a mixing.

Equation (6) cannot change (1): renormalizable dimension and Grassmann
parity require the variation of the dimension-one antiscalar to have
a one-fermion output. Multiplication by the source \(\psi_+^j\)
therefore gives two fermions, rather than \(\phi F\).
The local scalar–auxiliary result is complete even while (6) remains
unfixed.

## 5. Calculated local two-fermion density

The ordinary part follows by replacing each
\(\phi^kF^\ell\) in (1) with
\(\psi_+^\ell\psi_-^k\), using the exact original transformation

\[
Q_0(\phi^k\psi_+^\ell)
=i\sqrt2(\phi^kF^\ell+\psi_+^\ell\psi_-^k).
\tag{7}
\]

For an amputated two-Majorana vertex, the flavour coefficient with
outputs exchanged multiplies \(s_+^Ts_-\), and the original
coefficient multiplies \(-s_-^Ts_+\). Flavour symmetry is not
assumed.

The separately completed actual partner contributes the density

\[
\begin{aligned}
&-\frac{i\sqrt2}{8(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{jab}
\left[
y_{icd}y_{kac}y_{\ell bd}
+y_{ikc}y_{acd}y_{bd\ell}
+y_{i\ell c}y_{acd}y_{bdk}\right]\\
&\qquad\times
\Psi^{k\alpha}
\left[C_d\frac{1+\gamma_5}{2}\right]_{\alpha\beta}
\Psi^{\ell\beta}.
\end{aligned}
\tag{8}
\]

Its factor \(1/8\) is the calculated vertex coefficient \(1/4\)
times the Majorana density factor \(1/2\). Its complete charge
matrix is distinct from the source-row products.

For one chiral multiplet the calculated ordinary, actual-partner,
and lower-source density is

\[
\frac{i\sqrt2\,\bar y y^3}{(16\pi^2)^2}
\left[
\frac{137}{216}(\psi_+\psi_-+\phi F)
-\frac38\Psi^\alpha
\left[C_d\frac{1+\gamma_5}{2}\right]_{\alpha\beta}
\Psi^\beta
\right].
\tag{9}
\]

The \(\phi F\) term in (9) is complete under the stated source
prescription. The two-fermion term must still be supplemented by
the possible finite antifield contribution (6). It becomes complete
only after an additional classical-linear-antifield normalization
has been established and shown compatible with the required
two-loop bulk restoration.

The full finite two-fermion Ward operation also requires the exchanged
scalar/fermion momentum routing of every ordinary class. The additional
primitive exchange was calculated and found to have a different finite
hatted coefficient; that result cannot be generalized to the other
classes without their own calculations.

## Reproduction and scope

    python stage31/chiral_local_ward_review.py --check

The fresh species census, full mixed tensor, local flavour sum, and
ordered fermion variation are reproducible in the certificate. The
eighteen ordinary integrals and complete actual-partner matrix are
inputs from their separately calculated packets. The present result
does not cover general scalar momentum, arbitrary derivative sources,
masses, gauge interactions, every source-Ward output, or physical-current
normalization.
