# Scalar Majorana source: the BMHV local vector–gaugino row at \(\xi g^2\)

This is the original untwisted pure \(\mathcal N=1\) SYM calculation for \(O(x)=\tfrac12\Lambda(x)^T C_d\Lambda(x)\), with one arbitrary physical external vector \(V_\mu^b(p)\), one physical gaugino \(\Lambda^d(q)\), and one commuting rigid supersymmetry ghost \(\xi\). The chosen representative is the paper's uniform four-dimensional pole subtraction and its particular bulk restoration, with zero finite composite redefinitions for \(O\) and its classical output. This is one off-shell local row at fixed field and coupling degree, not \(s_1\) as an operator or the first differential on BPS cohomology.

## Census and separate terms

At one loop, retain all bridgeless graphs as in the paper's local Ward prescription for \(E_O\) and \(-\hbar^{-1}[\Delta_\xi O]\). In a bridgeless connected one-loop graph each participating vertex has two incident loop edges. The direct quadratic source has one vector and one gaugino, both internal. The remaining bulk vertices have total excess valence two. A single ordinary quartic cannot consume the source gaugino in pure SYM, leaving two cubic topologies: two gaugino–vector vertices, or one three-vector and one gaugino–vector vertex. A direct cubic source needs one ordinary cubic, and the mixed-hat gaugino bubble is the only nonvanishing assignment; the two ordinary three-vector assignments vanish by hat parity or antisymmetry. A Fierz-defect insertion and the bilinear \(O\) together need one ordinary cubic. Both \(O\) gauginos must lie on the loop; external \(\Lambda\) leaves the defect and external \(V\) leaves the ordinary gaugino–vector vertex. All other assignments either have an inadmissible propagator endpoint or are bridge terms, not a second copy of the displayed triangle.

Use \(B=\bar\gamma_\mu,\ P=\not p,\ Q=\not q\), and strip the common \(g^2\operatorname{tr}_{\rm ad}(T^bT^d)/(4\pi)^2\), the exterior spinors \(\bar\xi,\Lambda^d\), and \(\hbar\). The individually integrated results are in the [cubic source](xi-one-evanescent.md), [quadratic fermion chain](xi-one-fermion-chain.md), [quadratic gauge chain](xi-one-three-vector.md), and [bulk Fierz insertion](xi-one-bulk-fierz.md) notes:

| Connected local contribution | \(p_\mu I\) | \(q_\mu I\) | \(BP\) | \(BQ\) |
| --- | ---: | ---: | ---: | ---: |
| Direct cubic \(E_O\): mixed-hat bubble | \(0\) | \(0\) | \(0\) | \(1\) |
| Direct quadratic \(E_O\): two gaugino vertices | \(-2\) | \(-3\) | \(1/2\) | \(0\) |
| Direct quadratic \(E_O\): three-vector plus gaugino | \(9/2\) | \(3\) | \(-3\) | \(-3/2\) |
| Bulk Fierz defect, including the minus sign of the source Ward identity | \(2\) | \(0\) | \(-2\) | \(0\) |
| Sum | \(9/2\) | \(0\) | \(-9/2\) | \(-1/2\) |

The direct source subtotal is \(-5[B,P]/4-BQ/2\). The bulk contribution is separately transverse and equals \(-[B,P]\); it does not vanish.

## Subtractions and finite convention

Use the explicit one-loop formula and uniform pole cancellation in current Chapter 3, equations `bmhv-s1` and `bmhv-sing-cancel`. In that prescription connected uncut classical-output loops and the reducible bulk restoration bridges cancel as stated there; the table is the surviving local of the displayed two evanescent insertions. Here we do not change the continuation of the pole counterterms or distribute an \(\epsilon\)-dependent factor to one source only. For the finite bulk term use the particular choice from current Chapter 2, equation `bmhv-full-finite-ct`: its \(\xi^0\) piece is pure \(F^2\), so its antibracket with \(O\) is zero; the quadratic-antifield summand is of degree \(\xi^2\) and cannot enter the checked \(\xi^1\) row. Fix the finite composite scheme by \(\mathcal O_1=(s_0\mathcal O)_1=0\) in the displayed local formula. Other choices can change the representative by the finite source commutator and bulk finite reparametrizations; those are not set to zero in schemes where they are actually required.

In this convention the checked local coefficient is
\[
  \frac{g^2\,\operatorname{tr}_{\rm ad}(T^bT^d)}{(4\pi)^2}
  \,\bar\xi\left[-\tfrac94[\bar\gamma_\mu,\not p]
                      -\tfrac12\bar\gamma_\mu\not q\right]\Lambda^d.
\]
The last part is proportional to the free gaugino equation of motion; it was not discarded in computing the off-shell row. The remaining tensor is transverse in \(p\) and proportional to the linear-curvature part of the classical variation of this source. That is not evidence of a nontrivial class: the starting scalar source is not \(s_0\)-closed in this full physical complex, and neither its matter analogues nor a finite heat-kernel source comparison are established here.

The orientations, relative bulk sign, and aggregate were independently audited. Run `node replay-bulk-and-sum.js` for the exact momentum-basis and table checks. A matching off-shell heat-kernel row for this same source is not supplied by the distinct auxiliary-source diagnostic.

The subsequent [raw off-shell heat/BMHV comparison](scalar-source-raw-bmhv-heat-matching.md) reproduces the entire difference of residual polynomials from the independent finite ordinary matching terms. Separately normalized restoring actions remain to be compared.
