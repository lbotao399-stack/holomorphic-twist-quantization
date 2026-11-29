(*
  GaugeDressing.mod
  FeynArts 3.12 classes model for the one-loop three-background gauge-field dressing graphs
  in half-supersymmetric standard gauge Q_std^{GF}.
*)

M$ClassesDescription = {
  S[1] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "O",
            PropagatorType -> {GrayLevel[.35], Straight}, PropagatorArrow -> None },
  S[2] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "c",
            PropagatorType -> GhostDash, PropagatorArrow -> None },
  S[3] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "lbar",
            PropagatorType -> Straight, PropagatorArrow -> None },
  S[4] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "V",
            PropagatorType -> Sine, PropagatorArrow -> None },
  S[5] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "phib",
            PropagatorType -> ScalarDash, PropagatorArrow -> None },

  (* BV cut edge *)
  S[11] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Kcut",
             PropagatorType -> {RGBColor[.74, .14, .16], Thickness[.012], Straight}, PropagatorArrow -> None },

  (* Ordinary propagators *)
  S[21] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Pferm",
             PropagatorType -> Straight, PropagatorArrow -> Forward },
  S[22] == { SelfConjugate -> False, Mass -> 0, PropagatorLabel -> "Pscal",
             PropagatorType -> ScalarDash, PropagatorArrow -> Forward },
  S[23] == { SelfConjugate -> True, Mass -> 0, PropagatorLabel -> "Pglu",
             PropagatorType -> Sine, PropagatorArrow -> None }
}

M$CouplingMatrices = {
  (* 2-leg operator vertices *)
  C[ S[1], S[21], S[21] ] == {{1}},
  C[ S[1], S[23], -S[22] ] == {{1}},

  (* 3-leg nonlinear operator-connection vertex O^(3) emitting external V_+ *)
  C[ S[1], S[4], S[23], -S[22] ] == {{gs}},

  (* Cubic bulk vertices *)
  C[ -S[21], S[22], S[3] ] == {{gs}},
  C[ -S[11], S[22], S[3] ] == {{gs}},
  C[ S[23], S[11], S[5] ] == {{gs}},
  C[ -S[22], S[11], S[4] ] == {{gs}},
  C[ -S[21], S[11], S[2] ] == {{gs}},
  C[ -S[11], S[21], S[4] ] == {{gs}},
  C[ -S[21], -S[21], S[5] ] == {{gs}},
  C[ -S[11], -S[21], S[5] ] == {{gs}},
  C[ S[22], S[11], S[5] ] == {{gs}},

  (* Quartic scalar-gluon seagull vertex I^(4)(V_mu, bar_phi; V_nu, phi^ddagger/phi) *)
  C[ S[4], S[5], S[23], S[11] ] == {{gs^2}}
}
