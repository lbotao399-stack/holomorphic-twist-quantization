# Direct physical supercharge calculation

Starting point: main e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14; the general BMHV matter continuation is cross-checked against its successor 5f644be161759c6cadf22d22153c27545ad7f9b0. The manuscript's projected two-letter and fan results are regression checks, not a substitute for off-shell vector-sector Wick calculations. In particular Chapters 3–4 already contain specific BMHV and standard-gauge cut boxes, and Stage 31 already documents the finite bilinear heat-kernel restoration. The same Stage 31 before its selected ghost-channel test leaves the bulk \(cVV\) component of the cut defect and the unprojected trilinear primitive open. The two-loop general kernel principally computes the \(3\to2\) representative in a twist-adapted scheme; full standard-gauge, scheme-dependent \(s_2\) is separate.

## What is being computed

The full operator here is the differential induced on renormalized local insertions after matching the same physical theory, not a lone vertex renormalization or an anomaly in the conserved SUSY charge. Retain the ordinary BRST, rigid supersymmetry and translation ghost sources in the physical master action before isolating the chosen supercharge; the Ward identities needed for that isolation must first hold on the full extended system. At one loop keep bulk restoration, composite mixing, the graphs with one marked operator and all defect/cut placements. At two loops keep one-loop counterterm insertions, forests, evanescent mixing (including evanescent-times-pole terms), and connected higher-source contacts where required. Report the bulk BV derivation, the renormalized composite representative, and the induced twisted/BPS component separately.

Begin with pure semisimple SYM as a control; extend to any anomaly-free unitary representation and invariant renormalizable superpotential, using the current manuscript's single-Majorana chiral-projector BMHV continuation for complex representations. The earlier sterile-partner prescription is a useful independent check but not the same unrenormalized scheme. Abelian factors, when included, must come with their own normalization conditions and Ward identities. A nonvanishing gauge anomaly obstructs this comparison rather than giving a scheme choice.

## Graph census and test contract

For a connected graph with one marked bare vertex of field valence \(n\), bulk vertices of valences \(r_i\) and \(h\) loops, half-edge counting requires
\[
 E=n+\sum_i(r_i-2)-2h.
\]
Here \(E\) counts all external ordinary BV slots and field antifields, with the constant rigid coefficients recorded separately; include nonlinear terms from the operator vertex at each actual valence. A marked edge replaces a propagator, not the underlying incidence. Count the retained auxiliary/nonminimal variables as dictated by the fixed gauge; treat quadratic free mixing in the inverse or enumerate explicit insertions, never both. Ghost degree, Grassmann parity, color, coupling, and orientations are subsequent filters, not substitutes for incidence.

For an ordinary one-loop two-field source with four physical output fields, the cubic/quartic bulk candidates are four cubics, two cubics plus one quartic, or two quartics. The source's nonlinear three-field part adds three cubics or one cubic plus one quartic; its four-field part adds two cubics or one quartic. Derived from the equation above; none is declared zero merely by cohomology. Attach external vectors independently at the original insertion and its nonlinear contacts, throughout the internal paths and vertices, and in the output. Use generic nonexceptional physical momenta before Taylor extraction. Label each configuration with origin, color/Grassmann signs, numerator, regularized integral, subtractions/finite local part, and comparison status. For a full fixed-jet row require every entry computed or ruled out by a graph-level reason, then verify the Slavnov–Taylor identity and the twist reduction.

With weakly equivalent schemes at the same couplings and a normalized operator map \(T=1+\hbar R_1+\hbar^2 R_2+\dots\) from DR to heat kernel, 
\[
 s_1^{HK}-s_1^{DR}=[R_1,s_0],\qquad
 s_2^{HK}-s_2^{DR}=[R_2,s_0]+R_1s_1^{DR}-s_1^{HK}R_1 .
\]
These follow from \(s^{HK}T=T s^{DR}\), not from comparing raw diagrams. If renormalized couplings are not identified, fix their matching first. Use the manuscript's C111 signs in comparisons and state any temporary changes of weight convention.

## First checkpoint

[Ordered four-vector box and marked kinetic insertion](ordered-vector-box.md): a physical, unprojected gaugino-sector computation in both regularizations, including the finite evanescent tensor and the off-shell four-vector kinetic-source channel. No claim to have computed the restored full \(s_1\). Next isolate the linear vector-antifield row and bulk \(cVV\)/\(\xi VV\bar\lambda\) completion, then assemble a nonlinear composite row with incoming and outgoing vector components. Only move the claimed full-operator result to \(s_2\) after one-loop graph census, finite scheme map and checks are explicit.

[Original Majorana Ward-source triangle and cut](majorana-ward-source.md): explicit two-vector momentum polynomial in both regulators for the original gaugino field-rescaling insertion. This is a \(\xi^0\) total-BV source component and does not calculate the physical supersymmetry charge.

[Complete pure-SYM 1PI Cartan quartic](cartan-quartic.md): all vector, FP and Majorana graphs on the constant-Cartan UV slice are included. The heat-minus-BMHV finite contact is nonzero although the combined Cartan log residue vanishes. This supplies one local vector-antifield action coefficient, not the complete physical charge.

[Physical SUSY-ghost BMHV source bubble](xi-one-evanescent.md) and [physical SUSY-ghost heat-kernel cut](xi-one-heat-cut.md): explicit unprojected terms linear in the rigid supercharge ghost, in two different off-shell source tests. The BMHV direct cubic-source part of the specified scalar-source vector–gaugino row is evaluated at order \(g^2\); the quadratic source, bulk insertion and finite Ward matching are still separate.

[Complete local scalar-source BMHV vector–gaugino row at \(\xi g^2\)](xi-one-complete-dr-row.md): both direct quadratic topologies and the separately nonzero bulk Fierz insertion are now included, and the particular finite-counterterm convention is fixed. This is one local momentum row of the original Ward differential, not full \(s_1\), the heat-kernel match for this source, or \(Q_1\) on cohomology.

[Same-source Costello finite-scale cut row](xi-one-scalar-heat-cut-row.md): both canonical cut graphs are evaluated, including the ghost–auxiliary edge from the pinned unsplit gauge. [Scalar input-source and gaugino kinetic matching](scalar-source-input-matching.md) fixes their ordinary two-gaugino finite normalization, not the finite map on the classical Ward output. The full off-shell cross-regulator Ward comparison is still open.

[Barred BMHV two-vector outgoing conversion](nonlinear-scalar-two-vector-barred-bmhv.md): all eight ordinary marked families, with the auxiliary source unchanged. The full-minus-barred finite conversion is \(-3/2\) in the stripped output units. This closes the outgoing basis column only, not the nonlinear Ward identity.

[Adjacent two-vector curvature-antifield cuts](nonlinear-scalar-two-vector-adjacent-curvature-cut.md): two Costello class-(a) diagrams at order g³, with exact off-shell finite-scale integrals and their two local regulator representatives. Other cut locations and the auxiliary sector remain separate.

[Non-adjacent curvature-antifield cut and complete two-vector cycle census](nonlinear-scalar-two-vector-nonadjacent-cut.md): the curvature cut sum includes a bulk-to-bulk cut on the same source cycle. The canonical unsplit standard-gauge incidence replay identifies seven primitive families, with four auxiliary rows left to integrate.

[Complete two-vector auxiliary cuts](nonlinear-scalar-two-vector-auxiliary-cuts.md): all four auxiliary/BRST paths are now integrated, completing the seven primitive cut families in the chosen gauge. The cut sums are 3 log(32/27) at finite scale and 3 log(3/4) for the direct UV convention, in the specified stripped units. These are not the restored physical charge.

[Two-vector raw sewing in Costello and ordinary BMHV matching](nonlinear-scalar-two-vector-raw-sewing.md): all four bulk contact families and the two incoming variations account for the cut-prescription difference. Independently evaluating the direct BMHV bulk evanescent insertions and restoring the full Ward differential remain separate.

[Independent nonlinear bulk BMHV Fierz computation](nonlinear-scalar-two-vector-bulk-fierz.md): all three signed Majorana cycles, followed by the independent barred-source conversion, yield raw BMHV −7/2. This confirms the ordinary cross-regulator sewing identity before finite restoration.

[Mixed gauge–rigid ST projector for nonlinear curvature](mixed-gauge-rigid-curvature-projector.md): an independent local noncommuting color test separates the two already-calculated rigid coefficients from the missing ordinary (V^\ddagger Vc) comparison.

[Source-free BMHV Fierz bubble, triangle, and box](source-free-bmhv-fierz-vector-rows.md): derives the transverse and both nonlinear vector tensors directly. The coefficient in the positive-insertion convention has the opposite sign to the printed frontal formula; the sign audit is explicit and the manuscript is unchanged.

[Source-free BMHV Ward sign resolution](source-free-bmhv-ward-sign-audit.md): the ordered (V\Lambda) pair is odd. The manuscript’s negative unamputated loop coefficient remains correct; a direct transverse propagator test fixes the opposite sign of the pure gauge-kinetic restoring term in the stated convention.

[Source-free BMHV three-gaugino triangle](source-free-bmhv-three-gaugino-fierz.md): the ordered Majorana kernel has antisymmetric adjoint color; the fully labeled local physical spin projection vanishes. This exhausts the field-only primitive one-rigid-ghost Fierz channels in pure SYM, not the full Ward algebra.

[Nonlinear vector BRST vertex in the common standard gauge](vector-brst-cubic-common-gauge.md): each terminal vector contribution cancels against its auxiliary partner at the local degree-zero jet. This fixes the remaining ordinary input to the mixed gauge–rigid curvature projection.

[Complete pure physical vector–gaugino vertex and gaugino BRST partner](vector-gaugino-cubic-matching.md): the two ordinary physical triangles sum to (d/2) in normalized angular units, while the local nonlinear gaugino-BRST partner vanishes in standard gauge. Their finite matching fixes the projected gauge–kinetic residual.

[Massless matter in the vector–gaugino cubic](matter-vector-gaugino-cubic-matching.md): signed scalar and matter-fermion currents cancel the symmetric flavor traces. The degree-zero finite terms distinguish the manuscript's sterile regulator from real full-dimensional or fixed-frame single-Majorana continuations.

[Opposite-chirality transverse translation projector](rigid-opposite-chirality-translation-projector.md): no primitive bare BMHV defect graph contributes to this two-rigid-ghost vector-antifield row. The projected finite algebra is a separate normalization check.

[Sterile-partner gauge breaking in the gaugino Ward identity](sterile-matter-gauge-breaking-gaugino.md): both signed Psi–Z paths reduce to a hatted square times the exterior ghost momentum. Their radial residue fixes the projected DR finite restoring coefficient without fitting the ordinary cubic vertex.

[Local curvature-squared scalar source at nonzero transfer](curvature-squared-local-scalar-source.md): the ordinary marked seagull supplies an independent source-derivative entry, invisible to integrated sources, with a finite two-profile contact. This is the incoming side of the matched Ward map.
