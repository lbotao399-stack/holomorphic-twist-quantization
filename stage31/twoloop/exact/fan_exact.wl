(* Stage 31: exact per-cut fan integrals.  With the cut line at proper time 1 (units of eps) the fan integrand is
   G_c = t_c t_k0 t_k1 t_k2 / U^4,  U = A B + C (A + B),  A = t_k0 + t_r1, B = t_k2 + t_r2, C = t_k1  (theta graph).
   Series lines are merged: for fixed A = t + s (t, s >= 1) the weight int_1^{A-1} t dt = ((A-1)^2 - 1)/2, int_1^{A-1} dt = A - 2. *)
w1[x_] := ((x - 1)^2 - 1)/2;   (* line with weight t, merged with a weightless partner, both >= 1 *)
cin[P_, Q_] = Integrate[c/(P + c Q)^4, {c, 1, Infinity}, Assumptions -> P > 0 && Q > 0];
(* cut k1 (C = 1): weights t_k0, t_k2 *)
Ik1 = Integrate[w1[a] w1[b]/(a b + a + b)^4, {a, 2, Infinity}, {b, 2, Infinity}];
Print["Ik1 = ", FullSimplify[Ik1], "  N: ", N[Ik1, 20]];
(* cut k0 (t_k0 = 1, A = 1 + t_r1, weight 1): weights t_k1 (C), t_k2 (in B) *)
Ik0 = Integrate[Integrate[w1[b] cin[a b, a + b], {b, 2, Infinity}, Assumptions -> a > 1], {a, 2, Infinity}];
Print["Ik0 = ", FullSimplify[Ik0], "  N: ", N[Ik0, 20]];
(* cut r1 (t_r1 = 1, A = t_k0 + 1, weight t_k0 = A - 1): weights t_k1 (C), t_k2 (in B) *)
Ir1 = Integrate[Integrate[(a - 1) w1[b] cin[a b, a + b], {b, 2, Infinity}, Assumptions -> a > 1], {a, 2, Infinity}];
Print["Ir1 = ", FullSimplify[Ir1], "  N: ", N[Ir1, 20]];
tot = FullSimplify[2 Ik0 + Ik1 + 2 Ir1];
Print["sum 2 Ik0 + Ik1 + 2 Ir1 = ", tot];
