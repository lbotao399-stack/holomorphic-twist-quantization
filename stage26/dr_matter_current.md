# Exact BMHV matter-current residue: a prerequisite, not E2/E3 completion

## Scope and verdict

`dr_matter_current.py` computes an original-fermion current triangle in dimensional
regularization with the Breitenlohner–Maison–'t Hooft–Veltman (BMHV) gamma-five
algebra. Its input is the kinetic action and the vector vertex, not the
heat-kernel answer. All tensor algebra, all twelve components of the three
momenta, and the dimension-dependent integrals are exact. No external field is
put on shell and no cohomology reduction is made.

**This calculation does not yet earn E2 or E3 credit.** It provides the current
anomaly needed for a matter-sector calculation. It does not determine the
finite matching of the composite source `bar_phi*Psi`, its evanescent insertion,
or the complete chiral supersymmetry-breaking action insertion. In particular,
bulk supersymmetry restoration does not by itself establish supersymmetry
restoration for this composite source. The supersymmetric completion suggested
by the current anomaly is not a replacement for that proof.

## 1. The original Dirac amplitude

For this calculation only, use Euclidean matrices
\(\gamma_E^\mu=i\gamma_{\rm manuscript}^\mu\), so that
\[
\{\gamma_E^\mu,\gamma_E^\nu\}=2\delta^{\mu\nu},\qquad
\operatorname{tr}(\gamma_5\gamma_E^\mu\gamma_E^\nu
\gamma_E^\rho\gamma_E^\sigma)=4\epsilon^{\mu\nu\rho\sigma},
\quad \epsilon^{0123}=1.
\]
The exact matrices are imported from `stage25/conventions.py`; the program
independently checks all Clifford and four-index trace identities. The
continuation has
\[
\widehat\gamma^m=\gamma_5\otimes\Gamma^m,\qquad
\{\Gamma^m,\Gamma^n\}=2\widehat\delta^{mn},\qquad
\operatorname{tr}_{\widehat{}}1=1,
\qquad d=4-2\varepsilon,\quad \widehat\delta^m{}_m=-2\varepsilon.
\]
Thus gamma-five anticommutes with the four physical gamma matrices and commutes
with the hatted ones. The BMHV axial Ward insertion is
\[
2\bar\psi\gamma_5\widehat\gamma^m\widehat\nabla_m\psi.
\]
For vector coupling \(\nabla=\partial-igA^At_A\), weight \(e^{-S_E}\), and
propagator \(-i\not k/k^2\), the ordered amplitude has denominator
\[
k^2(k+p)^2(k+p+q)^2.
\]
Its spinor numerator, after removing the Fourier factor `i` of the Ward
insertion, is
\[
\operatorname{tr}\!\left[
2\gamma_5\widehat{\not k}\,\not k\,
\gamma_E^\mu(\not k+\not p)\,
\gamma_E^\nu(\not k+\not p+\not q)
\right].
\]
Only one or three hatted propagator numerators can survive the hatted trace.
The three-hat branch vanishes. The three one-hat branches, divided by
\(\widehat k^2\), are exactly
\[
\begin{aligned}
&2\operatorname{tr}\!\left[
\gamma_5\gamma_E^\mu(\bar{\not k}+\not p)
\gamma_E^\nu(\bar{\not k}+\not p+\not q)\right],\\
&2\operatorname{tr}\!\left[
\bar{\not k}\gamma_E^\mu\gamma_5
\gamma_E^\nu(\bar{\not k}+\not p+\not q)\right],\\
&2\operatorname{tr}\!\left[
\bar{\not k}\gamma_E^\mu(\bar{\not k}+\not p)
\gamma_E^\nu\gamma_5\right].
\end{aligned}
\]
Their sum is
\[
\boxed{-8\epsilon^{\mu\nu\rho\sigma}p_\rho q_\sigma.}
\]
Every loop-momentum term cancels before integration. Both vector contractions
vanish identically. The exchanged orientation is the Bose transform
\((\mu,p)\leftrightarrow(\nu,q)\), and carries the reversed representation
trace. Cyclicity identifies the two traces, without choosing a representation.

The scalar sign from the closed fermion loop, two gauge vertices, three
propagators, and the derivative in the insertion is
\[
(-1)\,i^2\,(-i)^3\,i=-1.
\]
The factor 2 of the insertion is already in the displayed numerator; the two
orientations are both included and are not divided by another symmetry factor.

## 2. Exact dimensional integral

At nonexceptional Euclidean external momenta, introduce Feynman parameters
\(x_0+x_1+x_2=1\). Translation of the loop momentum does not change its hatted
part. The denominator becomes \((\ell^2+\Delta)^3\), where
\[
\Delta=x_0x_1p^2+x_1x_2q^2+x_0x_2(p+q)^2.
\]
The factor from denominator combination is \(\Gamma(3)=2\). The exact radial
integral, with all dimension dependence retained, is
\[
\begin{aligned}
\mu^{2\varepsilon}\int\frac{d^{4-2\varepsilon}\ell}{(2\pi)^{4-2\varepsilon}}
\frac{\widehat\ell^2}{(\ell^2+\Delta)^3}
&=\frac{\mu^{2\varepsilon}}{(4\pi)^{2-\varepsilon}}
\frac{-2\varepsilon}{4}\Gamma(\varepsilon)\Delta^{-\varepsilon},\\
\lim_{\varepsilon\to0}
\mu^{2\varepsilon}\int\frac{d^{4-2\varepsilon}k}{(2\pi)^{4-2\varepsilon}}
\frac{\widehat k^2}{k^2(k+p)^2(k+p+q)^2}
&=\boxed{-\frac1{32\pi^2}}.
\end{aligned}
\]
The simplex has area \(1/2\), cancelling the factor 2. Consequently the residue
is independent of \(\Delta\). This is the local ultraviolet residue; a positive
infrared mass gives the same result. Setting the hatted dimension to zero
before extracting the pole would incorrectly give zero; that operation is a
negative control in the program.

More generally, for a positive integer \(r\), the fully contracted master is
\[
\lim_{\varepsilon\to0}
\mu^{2\varepsilon}\int\frac{d^{4-2\varepsilon}\ell}{(2\pi)^{4-2\varepsilon}}
\frac{(\widehat\ell^2)^r}{(\ell^2+\Delta)^{r+2}}
=-\frac1{16\pi^2r(r+1)}.
\]
For \(2j\) free barred indices, the coefficient of the complete sum of pairings
is
\[
\lim_{\varepsilon\to0}
\mu^{2\varepsilon}\int\frac{d^{4-2\varepsilon}\ell}{(2\pi)^{4-2\varepsilon}}
\frac{\widehat\ell^2\bar\ell_{\mu_1}\cdots\bar\ell_{\mu_{2j}}}
{(\ell^2+\Delta)^{j+3}}
=-\frac{\displaystyle\sum_{\text{pairings}}\prod_{(a,b)}\delta_{\mu_a\mu_b}}
{16\pi^2\,2^j(j+2)!}.
\]
These identities follow from the factor
\(\Gamma(r-\varepsilon)/\Gamma(-\varepsilon)\) in the hatted Gaussian moment.
The program checks the first twelve scalar cases by two independent reductions
and the first thirteen tensor coefficients. The formulas themselves hold at
every stated integer rank; the finite checks are not their proof.

## 3. What current the residue determines

In units \(g^2/(16\pi^2)\), one orientation gives \(-4\) and the axial sum gives
\(-8\), multiplying
\(\operatorname{tr}_{\mathcal R}(t_At_B)
\epsilon^{\mu\nu\rho\sigma}p_\rho q_\sigma\).
Since the second gauge-field derivative of
\(\epsilon^{\mu\nu\rho\sigma}F_{\mu\nu}F_{\rho\sigma}\) is
\(8\epsilon^{\mu\nu\rho\sigma}p_\rho q_\sigma\), this gives
\[
\partial_\mu j_5^\mu
=-\frac{g^2}{16\pi^2}\operatorname{tr}_{\mathcal R}
\left(\epsilon^{\mu\nu\rho\sigma}F_{\mu\nu}F_{\rho\sigma}\right)
\]
in the displayed orientation and gamma-five convention.

For the **left global current of this vectorlike regulator**, preserve the
vector gauge Ward identities and use the half-axial contribution:
\[
\partial_\mu j_{\rm left}^\mu
=-\frac{g^2}{32\pi^2}\operatorname{tr}_{\mathcal R}
\left(\epsilon^{\mu\nu\rho\sigma}F_{\mu\nu}F_{\rho\sigma}\right).
\]
Identifying this current with the Konishi current of genuinely chiral gauged
matter requires gauge-preserving finite current matching. The companion
[`superpotential_current_allocation.md`](superpotential_current_allocation.md)
now derives its full non-Abelian parity-odd Bardeen counterterm and both
variations in the free matrix-valued exterior algebra. It shifts the consistent
flavour anomaly by the required factor of three while cancelling the mixed
dynamical-gauge anomaly. The complete matter representation must obey the
repository's gauge-anomaly condition. Parity-even chiral restoration and the
supersymmetric composite-source matching remain open. A scalar loop has no parity-odd
spinor trace and cannot alter the displayed two-gauge-field tensor, but that
fact does not supply the supersymmetric composite-source matching.

## 4. The superpotential term and the exact remaining obstruction

The manuscript's completed letter is
\(\Psi^i=\psi_+^i+i\sqrt2\bar F^{\ddagger i}\). The literal auxiliary action
contains
\[
\bar F_iF^i+\bar F_i\frac{\partial\bar W}{\partial\bar\phi_i}.
\]
With the manuscript BV signs,
\[
Q_-\psi_+^i=i\sqrt2F^i,\qquad
Q_-\bar F^{\ddagger i}=-F^i-\frac{\partial\bar W}{\partial\bar\phi_i},
\]
so its gauge-invariant classical contraction obeys
\[
\boxed{
Q_-(\bar\phi_i\Psi^i)
=-i\sqrt2\bar\phi_i\frac{\partial\bar W}{\partial\bar\phi_i}.
}
\]
The program checks the cancellation with a complete polynomial in three fields
of degree at most three, including independent coefficients for every monomial.
Euler's formula is checked separately. These classical identities hold for
arbitrary representation tensors for which the superpotential is gauge
invariant. They are not new quantum superpotential amplitudes.

To turn the current residue into the required operator calculation, the
following equalities still have to be established in one fixed prescription:

1. The chiral BMHV action and all its antifield terms determine the complete
   evanescent breaking, including hatted kinetic and interaction terms.
2. The completed composite source has a specified evanescent extension; both
   its direct insertion and the double insertion with the action breaking are
   evaluated, with Grassmann signs and the required source contact terms.
3. Finite current and source counterterms produce a supersymmetric Konishi
   multiplet in the same prescription. Its spinor descendant is then compared
   with `bar_phi*Psi` rather than inferred from the axial component alone.
4. The other matter pairs and mixed superpotential channels are calculated.

The distinction is necessary: the standard Konishi anomaly and the renormalized
operator mixing of its supersymmetric descendants are different questions.
For an explicit analysis of that distinction, see Eden, Jarczak, Sokatchev and
Stanev, *Operator mixing in N=4 SYM: The Konishi anomaly revisited*,
[arXiv:hep-th/0501077](https://arxiv.org/abs/hep-th/0501077).

## Reproduction

```bash
python stage26/dr_matter_current.py
```

The recorded JSON has 410 exact checks and the three complete trace pieces for
each pair of vector indices. None of these checks reads a heat-kernel coefficient.
No score change is proposed by this note.
