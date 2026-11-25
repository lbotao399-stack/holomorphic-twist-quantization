# Stage 22: physical existence, explicit Wick rules, and proof repairs

This revision answers three separate questions: existence of the full physical quantization, restriction to the chosen supercharge, and comparison with direct holomorphic quantization. Their hypotheses and evidence are recorded separately.

## Read first

| Question | Source |
|---|---|
| What does the split propagator mean as a Feynman rule? | [split-wick-rules.tex](split-wick-rules.tex), included in Chapter 4 of the monograph |
| Does the physical theory have an all-order symmetry-preserving quantization? | [physical-quantization-and-ghosts.tex](physical-quantization-and-ghosts.tex), with [source and hypothesis notes](physical-quantization-notes.md) |
| What happens to the other supersymmetry ghosts? | The coefficient-algebra restriction proposition in the same section |
| Are smeared holomorphic sources finite, and how is operator mixing realized? | [source-realization-note.tex](source-realization-note.tex) |
| What must change in the operator and coupling theorems? | [quantum-comparison-repairs.tex](quantum-comparison-repairs.tex) and [transfer audit](transfer-audit.md) |
| Do the classical quartic vertices satisfy the graph criteria? | [quartic-vertex-check.tex](quartic-vertex-check.tex), an analytic all-representation proof |
| What has actually been checked, and what remains conditional? | [graph-comparison-status.tex](graph-comparison-status.tex) |

## Proof repairs

- The full extended-BRST existence argument is independent of the split-graph cancellation claim. It uses power counting, local anomaly cohomology, and the all-order gauge-anomaly theorem under the stated semisimple, flat-space, perturbative assumptions.
- Rigid supersymmetry and translation ghosts are external coefficients with their Chevalley–Eilenberg differential. They do not have Wick propagators. Restriction to the nilpotent chosen supercharge is a differential graded coefficient map. Extension in the opposite direction is not automatic.
- The source formula has the required factor of `hbar`; a source for a nonclosed operator requires its differential graded partner. Statistical parity, not ghost degree, controls the Koszul signs.
- Classical exactness guarantees an exact **choice of quantum completion**. It does not make every prescribed quantum lift exact. The recursive obstruction equations and a counterexample are given.
- The admissible `H^0` is the tangent quotient. Formal stabilizers can change higher coupling coefficients, so the finite ambiguity is a formal group action, not an independent copy of that quotient at each order.
- The finite-jet BPS source hypotheses of Wang’s theorem are checked explicitly: arbitrary holomorphic derivative decorations and vertex valence are allowed, with compact smooth tests. This proves distributional UV convergence for the direct holomorphic insertion graphs.
- The formal operator change has an explicit finite local source-action realization on a preserved local finite-jet sector; no extension to an ordinary bulk SP transformation is needed.
- Bulk graph counting is stated with explicit component hypotheses. Composite-source vertices require their own argument.

## Exact checks

Run from the repository root with Python 3 and SymPy installed:

```bash
python stage22/check_split_wick.py
python stage22/colour-bubble-check.py
python stage22/homotopy-bridge-manuscript.py
python stage22/homotopy-bridge-check.py --flavours 1
python stage22/homotopy-bridge-check.py --flavours 3
python stage22/check_symbolic_vertices.py --flavours 1 --output stage22/symbolic_vertices_1.json
python stage22/check_symbolic_vertices.py --flavours 3 --output stage22/symbolic_vertices_3.json
```

The vertex programs keep eight momentum components independent and use exact multivariate polynomials over Gaussian rationals. Each engine passes 22 zero identities, including separate cubic CME identities, B-projection identities and both placements of the marked heat/contact and heat/holomorphic bubbles. The unprojected external legs and formal coupling markers are retained. Standard-gauge controls are nonzero. See the checked-in JSON and logs for the full result.

The chiral Wick program checks all 256 ordered pairs using the manuscript's displayed homotopy. The engine's homotopy is a different contraction: a diagonal entry of `h d0` is `1/2` in the engine and `2/3` in the manuscript. A diagonal field rescaling cannot remove this difference. The direct-action certificate now independently verifies the manuscript full-momentum free SDR and gauge paths. The chiral canonical family and its cubic identities pass symbolically in both engines. The interacting graph certificates still retain their stated field-convention, colour and source scope.

The classical quartic vertices are now covered by a separate all-representation analytic proof. The new [complete colour calculation](colour-bubble-status.tex) classifies and tests the three quadratic gauge/matter bubble tensors: all 16 internal colour assignments, 12 split zeros and 6 nonzero standard controls, with eight momenta and the homotopy parameter independent. Its reference colour factors are all exactly 4, so these engine bubble identities extend to arbitrary matter representations. Superpotential colour tensors, arbitrary composite vertices and the full interacting convention map retain their separate scope. The source note proves finite-jet locality under the same local gauge-family renormalization theorem used in the monograph and its stated finite power-log cutoff expansions, then constructs explicit finite source adaptation. The completed quantum-complex/BPS-page comparison uses these local transfer results and does not require the stronger raw-graph equalities. Stages 1–21 are historical derivations and computations; the revised monograph and this stage state the current proof boundaries.

## Build the monograph

```bash
python stage22/build_monograph.py --passes 3
```

The helper uses installed TeX resources, generates a private format when needed, and checks unresolved references before replacing `monograph/main.pdf`. The monograph uses its original New PX fonts when available and a Palatino-compatible fallback otherwise. The build needs no TeX package download.

The direct manuscript free certificate passes 40 chiral and 30 vector Boolean identities. Each homotopy-family engine passes 23 free-family identities and 20 cubic zero identities with 12 independent polynomial variables, plus nonzero controls.
