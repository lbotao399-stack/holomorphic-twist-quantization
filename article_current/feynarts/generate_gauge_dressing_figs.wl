(* Generate vector PDF Feynman diagrams for one-loop gauge-field V_mu dressing (Figure 7.2)
   using FeynArts 3.12:
     D_1: 4-vertex box O_{12} -> bar_lambda^{dot a} + V_mu + bar_Phi_3
     D_2: 4-vertex box O_{12} -> c + V_mu + bar_Phi_3
     D_3: 3-vertex quartic-seagull triangle I^(4)(V_mu, bar_phi; V_nu, phi)
     D_4: 3-vertex nonlinear operator-connection triangle O^(3)(V_+, V_nu, bar_phi)
*)
here = DirectoryName[$InputFileName];
artDir = ParentDirectory[here];
SetDirectory[here];
Quiet[Get["FeynArts`"]];

font   = "STIXGeneral";
ghostc = RGBColor[0.12, 0.12, 0.15];
cutc   = RGBColor[0.74, 0.13, 0.16];
opcol  = RGBColor[0.10, 0.14, 0.24];
xicol  = RGBColor[0.48, 0.14, 0.56];

lab[x_]  := Style[x, FontFamily -> font, FontSlant -> Italic, FontSize -> 14.0];
labS[x_] := Style[x, FontFamily -> font, FontSlant -> Italic, FontSize -> 11.8];
up[x_]   := Style[x, FontFamily -> font, FontSlant -> Plain,  FontSize -> 15.0];
rmS[x_]  := Style[x, FontFamily -> font, FontSlant -> Plain,  FontSize -> 10.2];
bar[x_]  := OverBar[x];
dag      = "\[DoubleDagger]";

psip   = Subscript["\[Psi]", up["+"]];
psib   = bar["\[Psi]"];
psibd  = Superscript[bar["\[Psi]"], up[dag]];
phi    = "\[Phi]";
phid   = Superscript["\[Phi]", up[dag]];
phib   = bar["\[Phi]"];
phibK  = Subscript[bar["\[Phi]"], labS["K"]];
cgh    = Superscript[Style[FromCharacterCode[16^^1D520], FontFamily -> font, FontSlant -> Plain], "A"];
adotU  = Overscript[Style["a", FontFamily -> font, FontSlant -> Italic, FontSize -> 11.0], Style[".", FontFamily -> font, FontSlant -> Plain, FontSize -> 11.0]];
lbar   = Superscript[bar["\[Lambda]"], Row[{adotU, "A"}]];
Vmu    = Subsuperscript["V", "\[Mu]", "E"];
Vnu    = Subscript["V", "\[Nu]"];
Vp     = Subsuperscript["V", up["+"], "E"];
gamBoxLam = Subscript[Style["\[CapitalGamma]", FontFamily -> font, FontSlant -> Plain, FontWeight -> Bold, FontSize -> 15.5], Row[{rmS["box,"], bar["\[Lambda]"]}]];
gamBoxC   = Subscript[Style["\[CapitalGamma]", FontFamily -> font, FontSlant -> Plain, FontWeight -> Bold, FontSize -> 15.5], Row[{rmS["box,"], Style[FromCharacterCode[16^^1D520], FontFamily -> font, FontSlant -> Plain, FontSize -> 10.6]}]];
gamSeag   = Subscript[Style["\[CapitalGamma]", FontFamily -> font, FontSlant -> Plain, FontWeight -> Bold, FontSize -> 15.5], rmS["seagull"]];
gamFpp    = Subscript[Style["\[CapitalGamma]", FontFamily -> font, FontSlant -> Plain, FontWeight -> Bold, FontSize -> 15.5], Subsuperscript[labS["f"], rmS["++"], rmS["(2)"]]];

tops = CreateTopologies[1, 1 -> 3, ExcludeTopologies -> {Tadpoles, SelfEnergies, WFCorrections}, Adjacencies -> {3, 4}];

insBoxLam = InsertFields[tops[[{14}]], {S[1]} -> {S[3], S[4], S[5]}, Model -> FileNameJoin[{here, "GaugeDressing"}],
                         GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
insBoxC   = InsertFields[tops[[{14}]], {S[1]} -> {S[2], S[4], S[5]}, Model -> FileNameJoin[{here, "GaugeDressing"}],
                         GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
insSeag   = InsertFields[tops[[{1}]],  {S[1]} -> {S[3], S[4], S[5]}, Model -> FileNameJoin[{here, "GaugeDressing"}],
                         GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
insOp3    = InsertFields[tops[[{5}]],  {S[1]} -> {S[5], S[4], S[3]}, Model -> FileNameJoin[{here, "GaugeDressing"}],
                         GenericModel -> "Lorentz", InsertionLevel -> {Classes}];

Print["Generated FeynArts 1->3 insertions: ",
      Length[Cases[#, FeynmanGraph[_, Classes == _][__], Infinity]] & /@ {insBoxLam, insBoxC, insSeag, insOp3}];

B0 = {5.8, 10.0}; B1 = {11.3, 14.7}; B2 = {15.6, 10.0}; B3 = {11.3, 5.3};
boxShapeRules = {
  {5., 10.}  -> B0,
  {14., 15.} -> B1,
  {14., 10.} -> B2,
  {14., 5.}  -> B3,
  {20, 17.}  -> {19.8, 16.4},
  {20, 10.}  -> {20.6, 10.0},
  {20, 3.}   -> {19.8, 3.6}
};

T0 = {6.5, 10.0}; T1 = {13.2, 14.1}; T2 = {13.2, 5.9};
seagShapeRules = {
  {6.6000000000000005, 10.} -> T0,
  {14.6, 12.8} -> T1,
  {14.6, 8.6}  -> T2,
  {20, 17.}    -> {20.0, 15.6},
  {20, 10.}    -> {20.3, 7.6},
  {20, 3.}     -> {20.0, 3.5}
};

op3ShapeRules = {
  {10.6, 10.}  -> T0,
  {14.6, 12.8} -> T1,
  {14.6, 7.2}  -> T2,
  {20, 17.}    -> {20.0, 15.6},
  {20, 10.}    -> {6.5, 15.8},
  {20, 3.}     -> {20.0, 4.4}
};

cutEdge[p1_, p2_] := Module[{u = Normalize[p2 - p1], n, mid = (p1 + p2)/2, sep = 0.18, gap = 0.40, sl = 0.68},
  n = {-u[[2]], u[[1]]};
  {
    cutc, CapForm["Butt"], AbsoluteThickness[1.25],
    Line[{p1 + sep n, mid - gap u + sep n}],
    Line[{p1 - sep n, mid - gap u - sep n}],
    Line[{mid + gap u + sep n, p2 + sep n}],
    Line[{mid + gap u - sep n, p2 - sep n}],
    CapForm["Round"], AbsoluteThickness[1.55],
    Line[{mid - 0.35 u - sl n, mid - 0.04 u + sl n}],
    Line[{mid + 0.04 u - sl n, mid + 0.35 u + sl n}]
  }
];

opVertex[pos_] := Module[{r = 0.64, d},
  d = r / Sqrt[2];
  {
    {EdgeForm[{opcol, AbsoluteThickness[1.45]}], White, Disk[pos, r]},
    {opcol, CapForm["Butt"], AbsoluteThickness[1.25],
     Line[{pos + {-d, -d}, pos + {d, d}}],
     Line[{pos + {-d, d}, pos + {d, -d}}]}
  }
];

xiStub[vpos_, dir_, len_:2.15, r0_:0.38] := Module[{u = Normalize[dir], p0, p1},
  p0 = vpos + r0 u;
  p1 = vpos + (r0 + len) u;
  {
    {xicol, AbsoluteDashing[{3.8, 2.5}], AbsoluteThickness[1.35], Line[{p1, p0}]},
    {xicol, Disk[p1, 0.22]},
    Text[Style[lab["\[Xi]"], FontSize -> 13.0, FontColor -> xicol], p1 + 0.85 u]
  }
];

paintShaped[ins_, rules_] := Module[{fgp, r},
  fgp = Paint[ins, ColumnsXRows -> 1, SheetHeader -> None, Numbering -> None, AutoEdit -> False, DisplayFunction -> Identity];
  fgp = fgp /. rules;
  r = Render[fgp];
  First @ Cases[r[[1]], Tooltip[p_, ___] :> p, Infinity]
];

restyle[p_] := Module[{q = p},
  q = DeleteCases[q, {GrayLevel[0.35], _Line}, Infinity];
  q = DeleteCases[q, _Text, Infinity];
  q = q /. {RGBColor[r_ /; r > 0.5, _, _], Thickness[_], Line[{a_, b_}]} :> cutEdge[a, b];
  q = q /. {Thickness[0.005] -> AbsoluteThickness[1.32], Thickness[0.012] -> AbsoluteThickness[2.5]};
  q = q /. {Dashing[{a_ /; a < 0.01, _}], Line[{p1_, p2_}]} :> {ghostc, Disk[#, 0.11] & /@
            Table[p1 + t (p2 - p1), {t, 0, 1, 1/Round[Norm[p2 - p1]/0.46]}]};
  q = q /. {PointSize[_], pts__Point} :> {Black, Disk[#[[1]], 0.34] & /@ {pts}};
  q
];

endlab[a_, b_, ctrPt_, la_, lb_, dist_:1.32, t1_:0.24, t2_:0.76] := Module[{d = b - a, n, s},
  n = Normalize[{-d[[2]], d[[1]]}]; s = If[n.((a + b)/2 - ctrPt) < 0, -1, 1];
  {Text[labS[la], a + t1 d + dist s n], Text[labS[lb], a + t2 d + dist s n]}
];

ctrB = (B0 + B1 + B2 + B3)/4;
ctrT = (T0 + T1 + T2)/3;
calO = Style[FromCharacterCode[16^^1D4AA], FontFamily -> font, FontSlant -> Plain, FontSize -> 17.0];

(* Panel 1: 4-vertex box (bar_lambda, V_mu, bar_phi_K) *)
picD1 = Graphics[{
  restyle[paintShaped[insBoxLam, boxShapeRules]],
  opVertex[B0], xiStub[B2, {0.55, 0.83}, 2.15, 0.36],
  Text[gamBoxLam, {4.6, 16.0}],
  Text[Subscript[calO, labS["\[Omega]"]], B0 - {1.75, 0}],
  Text[Subscript[labS["I"], rmS["Yuk"]],  B1 + {-0.85, 1.05}],
  Text[Subscript[labS["I"], labS["V"]],   B2 + {1.05, -1.02}],
  Text[Subscript[labS["I"], labS[OverBar["W"]]], B3 + {-0.75, -1.08}],
  Text[lab[lbar],  {21.25, 16.55}],
  Text[lab[Vmu],   {21.85, 10.00}],
  Text[lab[phibK], {21.25, 3.45}],
  endlab[B0, B1, ctrB, psip,  psib,  1.25],
  endlab[B1, B2, ctrB, phi,   phib,  1.25, 0.25, 0.76],
  endlab[B2, B3, ctrB, psibd, psib,  1.34, 0.30, 0.76],
  endlab[B0, B3, ctrB, psip,  psib,  1.25]
}, PlotRange -> {{2.0, 23.0}, {2.2, 17.4}}, ImageSize -> 335, Background -> None];

(* Panel 2: 4-vertex box (c, V_mu, bar_phi_K) *)
picD2 = Graphics[{
  restyle[paintShaped[insBoxC, boxShapeRules]],
  opVertex[B0],
  Text[gamBoxC, {4.6, 16.0}],
  Text[Subscript[calO, labS["\[Omega]"]], B0 - {1.75, 0}],
  Text[Subscript[labS["I"], rmS["BRST"]], B1 + {-0.95, 1.08}],
  Text[Subscript[labS["I"], labS["V"]],   B2 + {1.05, -1.02}],
  Text[Subscript[labS["I"], labS[OverBar["W"]]], B3 + {-0.75, -1.08}],
  Text[lab[cgh],   {21.15, 16.55}],
  Text[lab[Vmu],   {21.85, 10.00}],
  Text[lab[phibK], {21.25, 3.45}],
  endlab[B0, B1, ctrB, psip,  psib,  1.25],
  endlab[B1, B2, ctrB, psibd, psib,  1.32, 0.30, 0.76],
  endlab[B2, B3, ctrB, psip,  psib,  1.30, 0.30, 0.76],
  endlab[B0, B3, ctrB, psip,  psib,  1.25]
}, PlotRange -> {{2.0, 23.0}, {2.2, 17.4}}, ImageSize -> 335, Background -> None];

(* Panel 3: 3-vertex quartic-seagull triangle S^(4) *)
picD3 = Graphics[{
  restyle[paintShaped[insSeag, seagShapeRules]],
  opVertex[T0], xiStub[T1, {0.0, 1.0}, 1.85, 0.36],
  Text[gamSeag, {4.9, 16.0}],
  Text[calO, T0 - {1.48, 0}],
  Text[Subscript[labS["I"], rmS["SUSY"]], T1 + {-1.10, 0.95}],
  Text[Superscript[labS["S"], rmS["(4)"]], T2 + {-0.80, -1.12}],
  Text[lab[lbar], {21.35, 15.75}],
  Text[lab[Vmu],  {21.65, 7.65}],
  Text[lab[phib], {21.35, 3.35}],
  endlab[T0, T1, ctrT, phib, phi,  1.32],
  endlab[T0, T2, ctrT, Vnu,  Vnu,  1.38],
  endlab[T1, T2, ctrT, phid, phi,  1.38]
}, PlotRange -> {{2.0, 23.0}, {2.2, 17.4}}, ImageSize -> 335, Background -> None];

(* Panel 4: 3-vertex nonlinear operator-connection triangle O^(3) *)
picD4 = Graphics[{
  restyle[paintShaped[insOp3, op3ShapeRules]],
  opVertex[T0], xiStub[T1, {0.0, 1.0}, 1.85, 0.36],
  Text[gamFpp, {4.5, 16.0}],
  Text[Superscript[calO, rmS["(3)"]], T0 - {1.78, 0.0}],
  Text[lab[Vp], {8.05, 15.85}],
  Text[Subscript[labS["I"], labS["V"]],   T1 + {-0.90, 0.95}],
  Text[Subscript[labS["I"], rmS["Yuk"]], T2 + {-0.80, -1.08}],
  Text[lab[phib], {21.35, 15.75}],
  Text[lab[lbar], {21.35, 4.25}],
  endlab[T0, T1, ctrT, Vnu,  Vnu,   1.38],
  endlab[T0, T2, ctrT, phib, phi,   1.32],
  endlab[T1, T2, ctrT, psibd, psib, 1.42]
}, PlotRange -> {{2.0, 23.0}, {2.2, 17.4}}, ImageSize -> 335, Background -> None];

rowDressing = GraphicsRow[{picD1, picD2, picD3, picD4}, Spacings -> 0, ImageSize -> 1340];

Export[FileNameJoin[{artDir, "fig_gauge_dressing.pdf"}], rowDressing];
Export[FileNameJoin[{here, "preview_dressing.png"}],     rowDressing, ImageResolution -> 180, Background -> White];
Print["Exported polished fig_gauge_dressing.pdf successfully!"];
