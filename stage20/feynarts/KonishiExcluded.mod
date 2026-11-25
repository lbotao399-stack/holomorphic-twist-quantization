(*
	KonishiExcluded.mod
		FeynArts classes model used only to DRAW the two kinds of graph that do not contribute to
		Q_1 tr(psi_+ D D phib) in the split gauge:
		(a) the gauge field A_{+a} of the covariant derivative contracted with a vertex;
		(b) a box with an outgoing gauge field.
		Line kinds as in KonishiBV.mod; V[1] = A_{+a} (no propagator in the split gauge),
		V[2] = the heat-kernel line A -- A^+ (the only line that touches A_{+a}).
		The internal lines of the box, S[24], S[25], are generic and unlabelled.
*)

M$ClassesDescription = {
  S[1] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "O",
            PropagatorType -> {GrayLevel[.35], Straight}, PropagatorArrow -> None },
  S[2] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "c",
            PropagatorType -> GhostDash, PropagatorArrow -> None },
  V[1] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> ComposedChar["A", "+\\dot a"],
            PropagatorType -> Sine, PropagatorArrow -> None },
  V[2] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> ComposedChar["A", "+\\dot a"],
            PropagatorType -> {RGBColor[.149, .357, .592], Thickness[.012], Sine}, PropagatorArrow -> None },
  S[21] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "\\psi",
             PropagatorType -> Straight, PropagatorArrow -> Forward },
  S[23] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> ComposedChar["\\phi", Null, Null, "\\bar"],
             PropagatorType -> ScalarDash, PropagatorArrow -> Forward },
  S[24] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> " ",
             PropagatorType -> Straight, PropagatorArrow -> None },
  S[25] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> " ",
             PropagatorType -> Straight, PropagatorArrow -> None }
}

M$CouplingMatrices = {
	(* (a) the letter A_{+a} of the operator on the heat-kernel line, to A^+[A, c]; its own A has no line *)
  C[ S[1], -S[23], V[2] ] == {{1}},
  C[ S[2], V[2], V[1] ] == {{gs}},
  C[ S[23], S[2], V[1] ] == {{gs}},
	(* (b) a box with an outgoing A *)
  C[ S[1], S[21], -S[23] ] == {{1}},
  C[ -S[21], S[24], S[2] ] == {{gs}},
  C[ -S[24], S[25], S[2] ] == {{gs}},
  C[ -S[25], S[23], V[1] ] == {{gs}}
}
