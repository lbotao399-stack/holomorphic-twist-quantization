(*
  Sec2Ward.mod
  FeynArts 3.12 classes model for generating Section 2 vector PDF Feynman diagrams.
*)

M$ClassesDescription = {
  S[1] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "V",
            PropagatorType -> Sine, PropagatorArrow -> None },
  S[2] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "lam",
            PropagatorType -> Straight, PropagatorArrow -> None },
  S[3] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "fer",
            PropagatorType -> Straight, PropagatorArrow -> Forward },
  S[4] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "gh",
            PropagatorType -> GhostDash, PropagatorArrow -> Forward },
  S[5] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "ins",
            PropagatorType -> {GrayLevel[.35], Straight}, PropagatorArrow -> None }
}

M$CouplingMatrices = {
  C[ S[1], S[1], S[1] ] == {{gs}},
  C[ S[1], S[1], S[1], S[1] ] == {{gs^2}},
  C[ -S[4], S[4], S[1] ] == {{gs}},
  C[ S[2], S[2], S[1] ] == {{gs}},
  C[ -S[3], S[3], S[1] ] == {{gs}},
  C[ S[5], S[2], S[1] ] == {{gs}},
  C[ S[5], S[2], S[2] ] == {{gs}}
}
