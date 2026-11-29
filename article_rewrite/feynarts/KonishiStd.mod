(*
  KonishiStd.mod
  FeynArts 3.12 classes model for the one-loop two-background graphs of
  s_1^{phys}(O_Kon) in half-supersymmetric standard gauge Q_std^{GF}.
  Process: S[1] (O_Kon) -> S[2] (ghost c^A(p_1)) + S[3] (gaugino bar_lambda^{dot a B}(p_2)).
*)

M$ClassesDescription = {
  S[1] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "O",
            PropagatorType -> {GrayLevel[.35], Straight}, PropagatorArrow -> None },
  S[2] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "c",
            PropagatorType -> GhostDash, PropagatorArrow -> None },
  S[3] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "lbar",
            PropagatorType -> Straight, PropagatorArrow -> None },

  (* BV field-antifield cut lines K_eps - K_L (tagged in crimson, no propagator arrow): *)
  S[11] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Kpsi",
             PropagatorType -> {RGBColor[.74, .14, .16], Thickness[.012], Straight}, PropagatorArrow -> None },
  S[12] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Kbphi",
             PropagatorType -> {RGBColor[.74, .14, .16], Thickness[.012], Straight}, PropagatorArrow -> None },
  S[13] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Kbpsi",
             PropagatorType -> {RGBColor[.74, .14, .16], Thickness[.012], Straight}, PropagatorArrow -> None },
  S[14] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Kphi",
             PropagatorType -> {RGBColor[.74, .14, .16], Thickness[.012], Straight}, PropagatorArrow -> None },

  (* Standard-gauge propagators P(eps, L): *)
  S[21] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Pdirac",
             PropagatorType -> Straight, PropagatorArrow -> Forward },
  S[22] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Pscal",
             PropagatorType -> ScalarDash, PropagatorArrow -> Forward }
}

M$CouplingMatrices = {
  C[ S[1], S[11], -S[22] ] == {{1}},
  C[ S[1], S[12], S[21] ] == {{1}},
  C[ S[1], S[21], -S[22] ] == {{1}},

  C[ -S[11], S[21], S[2] ] == {{gs}},
  C[ -S[12], -S[22], S[2] ] == {{gs}},
  C[ S[13], -S[21], S[2] ] == {{gs}},
  C[ S[14], S[22], S[2] ] == {{gs}},

  C[ -S[21], S[22], S[3] ] == {{gs}},
  C[ -S[13], S[22], S[3] ] == {{gs}},
  C[ -S[21], -S[14], S[3] ] == {{gs}}
}
