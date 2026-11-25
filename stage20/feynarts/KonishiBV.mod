(*
	KonishiBV.mod
		FeynArts classes model for the one-loop graphs of
		Q_1 tr( psi_+ D_{+(a} D_{+b)} phib )   in the split gauge of the twisted original theory
		(N=1 SYM + adjoint chiral multiplet, Stage 12 engine).

	Every class is a LINE KIND of the split gauge: a propagator between two definite
	component fields, read off from the engine (stage20/w_balance.py, line pairs; stage20/diagrams_psi_DDphib.py).
	"particle" end = first field named, "antiparticle" end = second field.

	  S[1]   O     the operator source (external, incoming)
	  S[2]   c     the ghost, external outgoing leg (c -> lambda-bar via d c)
	  heat-kernel (marked) lines  K:  x  -- x^+
	  S[11]  psi_1 -- psi_1^+          S[12]  Fb^+ -- Fb
	  S[13]  psib^+ -- psib            S[14]  phib^+ -- phib
	  holomorphic propagators   P:
	  S[21]  psi -- psib               (physical Weyl-fermion line)
	  S[22]  Fb^+ -- psib
	  S[23]  psib^+ -- phib

	All classes are scalars for FeynArts' bookkeeping (generic model Lorentz.gen, S-S-S couplings only);
	the line style carries the statistics.  Vertices: the operator O with its two letters, and the four BRST
	vertices X^+[X, c] with the ghost external.  Each vertex is listed once for every assignment of its two
	internal legs to the line kinds that can end on them.
*)

M$ClassesDescription = {
  S[1] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "O",
            PropagatorType -> {GrayLevel[.35], Straight}, PropagatorArrow -> None },
  S[2] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "c",
            PropagatorType -> GhostDash, PropagatorArrow -> None },

  S[11] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> ComposedChar["\\psi", "1"],
             PropagatorType -> {RGBColor[.149, .357, .592], Thickness[.012], Straight}, PropagatorArrow -> Forward },
  S[12] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> ComposedChar["F", Null, Null, "\\bar"],
             PropagatorType -> {RGBColor[.149, .357, .592], Thickness[.012], ScalarDash}, PropagatorArrow -> Forward },
  S[13] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> ComposedChar["\\psi", Null, Null, "\\bar"],
             PropagatorType -> {RGBColor[.149, .357, .592], Thickness[.012], Straight}, PropagatorArrow -> Forward },
  S[14] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> ComposedChar["\\phi", Null, Null, "\\bar"],
             PropagatorType -> {RGBColor[.149, .357, .592], Thickness[.012], ScalarDash}, PropagatorArrow -> Forward },

  S[21] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "\\psi",
             PropagatorType -> Straight, PropagatorArrow -> Forward },
  S[22] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> ComposedChar["F", Null, "+", "\\bar"],
             PropagatorType -> Straight, PropagatorArrow -> Forward },
  S[23] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> ComposedChar["\\phi", Null, Null, "\\bar"],
             PropagatorType -> ScalarDash, PropagatorArrow -> Forward }
}

M$CouplingMatrices = {
	(* the operator: letter psi on S[11], S[12] or S[21]; letter phib on -S[23] or -S[14] *)
  C[ S[1], S[11], -S[23] ] == {{1}},
  C[ S[1], S[12], -S[23] ] == {{1}},
  C[ S[1], S[21], -S[23] ] == {{1}},
  C[ S[1], S[11], -S[14] ] == {{1}},
  C[ S[1], S[12], -S[14] ] == {{1}},
  C[ S[1], S[21], -S[14] ] == {{1}},
	(* psi_1^+ [psi_1, c]:  psi_1^+ on -S[11];  psi_1 on S[21] *)
  C[ -S[11], S[21], S[2] ] == {{gs}},
	(* Fb^+ [Fb, c]:  Fb on -S[12];  Fb^+ on S[22] *)
  C[ -S[12], S[22], S[2] ] == {{gs}},
	(* psib^+ [psib, c]:  psib^+ on S[13] or S[23];  psib on -S[13], -S[21] or -S[22] *)
  C[ S[23], -S[21], S[2] ] == {{gs}},
  C[ S[23], -S[22], S[2] ] == {{gs}},
  C[ S[23], -S[13], S[2] ] == {{gs}},
  C[ S[13], -S[21], S[2] ] == {{gs}},
  C[ S[13], -S[22], S[2] ] == {{gs}},
	(* phib^+ [phib, c]:  phib^+ on S[14];  phib on -S[23] *)
  C[ S[14], -S[23], S[2] ] == {{gs}}
}
