(* Stage 20: the four one-loop graphs of Q_1 tr(psi_+ D_{+(a}D_{+b)} phib), generated and painted by FeynArts
   (model KonishiBV.mod), then restyled: STIX fonts, field names at both ends of every line, the operator as an
   insertion square, vertex names, momenta.  Also two excluded graphs (gauge-field contraction, box with outgoing A),
   drawn by FeynArts from model KonishiExcluded.mod.
   Run:  wolframscript -file konishi_draw.wl                                                                    *)
here = DirectoryName[$InputFileName];
SetDirectory[here];
Quiet[Get["FeynArts`"]];

font = "STIXGeneral";
marked = RGBColor[0.149, 0.357, 0.592];
ghostc = RGBColor[0.1, 0.1, 0.1];
lab[x_] := Style[x, FontFamily -> font, FontSlant -> Italic, FontSize -> 15];
labS[x_] := Style[x, FontFamily -> font, FontSlant -> Italic, FontSize -> 12];
up[x_] := Style[x, FontFamily -> font, FontSlant -> Plain, FontSize -> 15];
bar[x_] := OverBar[x];
psi1 = Subscript["\[Psi]", "1"]; psi1p = Subsuperscript["\[Psi]", "1", "+"];
psi = "\[Psi]"; psib = bar["\[Psi]"]; psibp = Superscript[bar["\[Psi]"], "+"];
phib = bar["\[Phi]"]; phibp = Superscript[bar["\[Phi]"], "+"];
Fb = bar["F"]; Fbp = Superscript[bar["F"], "+"];

(* ---------------- generate *)
tops = CreateTopologies[1, 1 -> 2, ExcludeTopologies -> {Tadpoles, SelfEnergies, WFCorrections}, Adjacencies -> {3}];
ins = InsertFields[tops, {S[1]} -> {S[2], S[2]}, Model -> FileNameJoin[{here, "KonishiBV"}],
        GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
pick[f4_] := DiagramSelect[ins, MatchQ[Field[4] /. List @@ #, f4 | -f4] &];
graphs = <|"A1" -> pick[S[11]], "A2" -> pick[S[12]],
           "B" -> DiagramSelect[pick[S[21]], MatchQ[Field[6] /. List @@ #, S[13] | -S[13]] &],
           "C" -> DiagramSelect[pick[S[21]], MatchQ[Field[5] /. List @@ #, S[14] | -S[14]] &]|>;
Print["graphs found: ", Length[Cases[#, FeynmanGraph[_, Classes == _][__], Infinity]] & /@ graphs];

(* ---------------- restyle *)
prims[fg_] := First @ Cases[Render[fg][[1]], Tooltip[p_, ___] :> p, Infinity];
restyle[p_] := Module[{q = p},
  q = DeleteCases[q, {GrayLevel[0.35], _Line}, Infinity];                          (* the source line of O *)
  q = DeleteCases[q, _Text, Infinity];                                               (* FeynArts' mid labels *)
  q = q /. {Thickness[0.005] -> AbsoluteThickness[1.35], Thickness[0.012] -> AbsoluteThickness[3.0]};
  q = q /. {Dashing[{a_ /; a < 0.01, _}], Line[{p1_, p2_}]} :> {ghostc, Disk[#, 0.1] & /@
            Table[p1 + t (p2 - p1), {t, 0, 1, 1/Round[Norm[p2 - p1]/0.46]}]};
  q = q /. Dashing[{a_, b_}] :> If[a < 0.01, Sequence @@ {ghostc, AbsoluteDashing[{0.1, 3.1}], CapForm["Round"], AbsoluteThickness[2.5]},
                                   AbsoluteDashing[{5.5, 3.5}]];
  q = q /. {PointSize[_], pts__Point} :> {Black, Disk[#[[1]], 0.36] & /@ {pts}};
  q];
O0 = {6.5, 10.}; I1 = {13., 14.}; I2 = {13., 6.}; ctr = (O0 + I1 + I2)/3;
endlab[a_, b_, la_, lb_] := Module[{d = b - a, n, s},
  n = Normalize[{-d[[2]], d[[1]]}]; s = If[n.((a + b)/2 - ctr) < 0, -1, 1];
  {Text[lab[la], a + 0.2 d + 1.25 s n], Text[lab[lb], a + 0.8 d + 1.25 s n]}];
decor[title_, labs_] := {
  Text[up[Style[title, Bold, FontSize -> 17]], {4.6, 15.6}],
  {EdgeForm[{Black, AbsoluteThickness[1.35]}], White, Rectangle[O0 - 0.62, O0 + 0.62]},
  Text[lab[Style["\[ScriptCapitalO]", FontSize -> 17]], O0 - {1.45, 0}],
  Text[lab[Subscript["I", "1"]], I1 + {-0.75, 0.95}], Text[lab[Subscript["I", "2"]], I2 + {-0.75, -0.95}],
  Text[lab["c"], {20.9, 15.15}], Text[lab["c"], {20.9, 4.85}],
  Text[labS["k"], {17.1, 15.55}], Text[labS[Superscript["k", "\[Prime]"]], {17.1, 4.45}],
  labs};
labels = <|
  "A1" -> {endlab[O0, I1, psi1, psi1p], endlab[I1, I2, psi1, psib], endlab[O0, I2, phib, psibp]},
  "A2" -> {endlab[O0, I1, Fbp, Fb], endlab[I1, I2, Fbp, psib], endlab[O0, I2, phib, psibp]},
  "B"  -> {endlab[O0, I1, psi, psib], endlab[I1, I2, psibp, psib], endlab[O0, I2, phib, psibp]},
  "C"  -> {endlab[O0, I1, psi, psib], endlab[I1, I2, psibp, phib], endlab[O0, I2, phib, phibp]}|>;
titles = <|"A1" -> Subscript["A", "1"], "A2" -> Subscript["A", "2"], "B" -> "B", "C" -> "C"|>;
pic[k_] := Graphics[{restyle[prims[Paint[graphs[k], ColumnsXRows -> 1, SheetHeader -> None, Numbering -> None,
                       DisplayFunction -> Identity]]], decor[titles[k], labels[k]]},
             PlotRange -> {{2.6, 22.0}, {3.3, 16.6}}, ImageSize -> 330, Background -> None];
Do[With[{g = pic[k]},
     Export["konishi_" <> k <> ".pdf", g];
     Export["konishi_" <> k <> ".png", g, ImageResolution -> 220, Background -> White]], {k, Keys[graphs]}];
row = GraphicsRow[pic /@ Keys[graphs], Spacings -> 0, ImageSize -> 1320];
Export["konishi_four.pdf", row];
Export["konishi_four.png", row, ImageResolution -> 160, Background -> White];

(* ---------------- excluded graphs, from KonishiExcluded.mod *)
excl = InsertFields[tops, {S[1]} -> {S[2], S[2]}, Model -> FileNameJoin[{here, "KonishiExcluded"}],
         GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
exA = DiagramSelect[excl, MatchQ[Field[4] /. List @@ #, V[2]] &];
tops4 = CreateTopologies[1, 1 -> 3, ExcludeTopologies -> {Tadpoles, SelfEnergies, WFCorrections, Triangles},
          Adjacencies -> {3}];
box = InsertFields[tops4, {S[1]} -> {S[2], S[2], V[1]}, Model -> FileNameJoin[{here, "KonishiExcluded"}],
        GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
Print["excluded: A-contraction graphs ", Length[Cases[exA, FeynmanGraph[_, Classes == _][__], Infinity]],
      ", boxes ", Length[Cases[box, FeynmanGraph[_, Classes == _][__], Infinity]]];
cross[p_] := {RGBColor[0.75, 0.15, 0.15], AbsoluteThickness[2.6], CapForm["Round"],
              Line[{p - {0.7, 0.7}, p + {0.7, 0.7}}], Line[{p - {0.7, -0.7}, p + {0.7, -0.7}}]};
Aa = Subscript["A", Row[{"+", OverDot["a"]}]]; Aap = Subsuperscript["A", Row[{"+", OverDot["a"]}], "+"];
gA = prims[Paint[exA, ColumnsXRows -> 1, SheetHeader -> None, Numbering -> None, DisplayFunction -> Identity]];
picA = Graphics[{restyle[gA],
                 decor[Style["(a)", Plain], {endlab[O0, I1, Aa, Aap], Text[lab[Aa], I1 + {1.35, -1.6}],
                       Text[lab[phib], O0 + 0.2 (I2 - O0) + {-0.4, -1.2}]}],
                 cross[(I1 + I2)/2]},
           PlotRange -> {{2.6, 22.0}, {3.3, 16.6}}, ImageSize -> 330];
gB = prims[Paint[box, ColumnsXRows -> 1, SheetHeader -> None, Numbering -> None, DisplayFunction -> Identity]];
OB = {5., 10.};
picB = Graphics[{restyle[gB],
                 Text[up[Style["(b)", Plain, Bold, FontSize -> 17]], {2.6, 18.6}],
                 {EdgeForm[{Black, AbsoluteThickness[1.35]}], White, Rectangle[OB - 0.62, OB + 0.62]},
                 Text[lab[Style["\[ScriptCapitalO]", FontSize -> 17]], OB - {1.45, 0}],
                 Text[lab["c"], {20.9, 17.25}], Text[lab["c"], {20.9, 10.}], Text[lab[Aa], {20.4, 1.7}],
                 Text[lab[psi], {9.0, 13.6}], Text[lab[phib], {9.0, 6.3}],
                 cross[{17.3, 4.1}]},
           PlotRange -> {{1.2, 22.2}, {0.6, 19.6}}, ImageSize -> 330];
Export["excluded_A_contraction.pdf", picA]; Export["excluded_A_contraction.png", picA, ImageResolution -> 220, Background -> White];
Export["excluded_box.pdf", picB]; Export["excluded_box.png", picB, ImageResolution -> 220, Background -> White];
Print["done"];
