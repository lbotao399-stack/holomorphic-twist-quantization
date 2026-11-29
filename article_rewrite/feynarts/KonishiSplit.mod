(*
  KonishiSplit.mod
  FeynArts 3.12 classes model for the one-loop two-background graphs of
  s_1^{hol}(pi(O_Kon)) in BPS-decoupled split gauge Q_split^{GF}.
  Process: S[1] (O_Kon) -> S[2] (ghost c^A(p_1)) + S[2] (ghost c^B(p_2)).
*)

M$ClassesDescription = {
  S[1] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "O",
            PropagatorType -> {GrayLevel[.35], Straight}, PropagatorArrow -> None },
  S[2] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "c",
            PropagatorType -> GhostDash, PropagatorArrow -> None },

  (* BV field-antifield cut lines K_eps - K_L (tagged in crimson, no propagator arrow): *)
  S[11] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Kpsi",
             PropagatorType -> {RGBColor[.74, .14, .16], Thickness[.012], Straight}, PropagatorArrow -> None },
  S[12] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "KFb",
             PropagatorType -> {RGBColor[.74, .14, .16], Thickness[.012], Straight}, PropagatorArrow -> None },
  S[13] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Kbpsi",
             PropagatorType -> {RGBColor[.74, .14, .16], Thickness[.012], Straight}, PropagatorArrow -> None },
  S[14] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Kbphi",
             PropagatorType -> {RGBColor[.74, .14, .16], Thickness[.012], Straight}, PropagatorArrow -> None },

  (* Split-gauge propagators P^split(eps, L): *)
  S[21] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Ppsi",
             PropagatorType -> Straight, PropagatorArrow -> Forward },
  S[22] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "PFb",
             PropagatorType -> Straight, PropagatorArrow -> Forward },
  S[23] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Pbphi",
             PropagatorType -> ScalarDash, PropagatorArrow -> Forward }
}

M$CouplingMatrices = {
  C[ S[1], S[11], -S[23] ] == {{1}},
  C[ S[1], S[12], -S[23] ] == {{1}},
  C[ S[1], S[21], -S[23] ] == {{1}},
  C[ S[1], S[11], -S[14] ] == {{1}},
  C[ S[1], S[12], -S[14] ] == {{1}},
  C[ S[1], S[21], -S[14] ] == {{1}},

  C[ -S[11], S[21], S[2] ] == {{gs}},
  C[ -S[12], S[22], S[2] ] == {{gs}},
  C[ S[23], -S[21], S[2] ] == {{gs}},
  C[ S[23], -S[22], S[2] ] == {{gs}},
  C[ S[23], -S[13], S[2] ] == {{gs}},
  C[ S[13], -S[21], S[2] ] == {{gs}},
  C[ S[13], -S[22], S[2] ] == {{gs}},
  C[ S[14], -S[23], S[2] ] == {{gs}}
}
