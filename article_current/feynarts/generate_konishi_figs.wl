(* Generate vector PDF Feynman diagrams for Section 7.2 using FeynArts 3.12:
   1) fig_konishi_std.pdf:   4 triangles S_1, S_2, S_3, S_4 in standard gauge Q_std^{GF}
   2) fig_konishi_split.pdf: 4 triangles A_1, A_2, B, C in split gauge Q_split^{GF}
   Styling:
   - Composite operator insertion O: QFT crossed-circle vertex (otimes), no square box.
   - BV heat-kernel cut K_eps - K_L: crimson double-rail edge interrupted at its midpoint
     by a perpendicular double-slash cut mark (distinct from directed propagators P).
*)
here = DirectoryName[$InputFileName];
artDir = ParentDirectory[here];
SetDirectory[here];
Quiet[Get["FeynArts`"]];

font   = "STIXGeneral";
ghostc = RGBColor[0.12, 0.12, 0.15];
cutc   = RGBColor[0.74, 0.13, 0.16];
opcol  = RGBColor[0.10, 0.14, 0.24];

lab[x_]  := Style[x, FontFamily -> font, FontSlant -> Italic, FontSize -> 14.5];
labS[x_] := Style[x, FontFamily -> font, FontSlant -> Italic, FontSize -> 12];
up[x_]   := Style[x, FontFamily -> font, FontSlant -> Plain,  FontSize -> 15];
bar[x_]  := OverBar[x];
dag      = "\[DoubleDagger]";

psip  = Subscript["\[Psi]", Style["+", FontFamily -> font, FontSlant -> Plain]];
psipd = Subsuperscript["\[Psi]", "", Row[{Style[dag, FontFamily -> font, FontSlant -> Plain], Style["+", FontFamily -> font, FontSlant -> Plain]}]];
psi   = "\[Psi]";
psib  = bar["\[Psi]"];
psibd = Superscript[bar["\[Psi]"], Style[dag, FontFamily -> font, FontSlant -> Plain]];
phi   = "\[Phi]";
phid  = Superscript["\[Phi]", Style[dag, FontFamily -> font, FontSlant -> Plain]];
phib  = bar["\[Phi]"];
phibd = Superscript[bar["\[Phi]"], Style[dag, FontFamily -> font, FontSlant -> Plain]];
Fb    = bar["F"];
Fbd   = Superscript[bar["F"], Style[dag, FontFamily -> font, FontSlant -> Plain]];
cgh    = Style[FromCharacterCode[16^^1D520], FontFamily -> font, FontSlant -> Plain];
cA     = Superscript[cgh, "A"];
cB     = Superscript[cgh, "B"];
adotU  = Overscript[Style["a", FontFamily -> font, FontSlant -> Italic, FontSize -> 11.0], Style[".", FontFamily -> font, FontSlant -> Plain, FontSize -> 11.0]];
lbarB  = Superscript[bar["\[Lambda]"], Row[{adotU, "B"}]];

tops = CreateTopologies[1, 1 -> 2, ExcludeTopologies -> {Tadpoles, SelfEnergies, WFCorrections}, Adjacencies -> {3}];

(* ---------------- 1. Standard gauge Q_std^{GF} ---------------- *)
insStd = InsertFields[tops, {S[1]} -> {S[2], S[3]}, Model -> FileNameJoin[{here, "KonishiStd"}],
           GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
graphsStd = <|
  "S1" -> DiagramSelect[insStd, MemberQ[Last /@ (List @@ #), S[11] | -S[11]] &],
  "S2" -> DiagramSelect[insStd, MemberQ[Last /@ (List @@ #), S[12] | -S[12]] &],
  "S3" -> DiagramSelect[insStd, MemberQ[Last /@ (List @@ #), S[13] | -S[13]] &],
  "S4" -> DiagramSelect[insStd, MemberQ[Last /@ (List @@ #), S[14] | -S[14]] &]
|>;
Print["Std graphs per channel: ", Length[Cases[#, FeynmanGraph[_, Classes == _][__], Infinity]] & /@ graphsStd];

(* ---------------- 2. Split gauge Q_split^{GF} ---------------- *)
insSpl = InsertFields[tops, {S[1]} -> {S[2], S[2]}, Model -> FileNameJoin[{here, "KonishiSplit"}],
           GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
pickSpl[f4_] := DiagramSelect[insSpl, MatchQ[Field[4] /. List @@ #, f4 | -f4] &];
graphsSpl = <|
  "A1" -> pickSpl[S[11]],
  "A2" -> pickSpl[S[12]],
  "B"  -> DiagramSelect[pickSpl[S[21]], MatchQ[Field[6] /. List @@ #, S[13] | -S[13]] &],
  "C"  -> DiagramSelect[pickSpl[S[21]], MatchQ[Field[5] /. List @@ #, S[14] | -S[14]] &]
|>;
Print["Split graphs per channel: ", Length[Cases[#, FeynmanGraph[_, Classes == _][__], Infinity]] & /@ graphsSpl];

(* ---------------- Dedicated BV cut-line & crossed-circle operator primitives ---------------- *)
cutEdge[p1_, p2_] := Module[{u = Normalize[p2 - p1], n, mid = (p1 + p2)/2, sep = 0.19, gap = 0.42, sl = 0.72},
  n = {-u[[2]], u[[1]]};
  {
    cutc, CapForm["Butt"], AbsoluteThickness[1.25],
    (* Two parallel rails stopping cleanly at the central cut gap *)
    Line[{p1 + sep n, mid - gap u + sep n}],
    Line[{p1 - sep n, mid - gap u - sep n}],
    Line[{mid + gap u + sep n, p2 + sep n}],
    Line[{mid + gap u - sep n, p2 - sep n}],
    (* Crisp double-slash Cutkosky/BV cut symbol across the gap *)
    CapForm["Round"], AbsoluteThickness[1.55],
    Line[{mid - 0.22 u - sl n + 0.18 u, mid - 0.22 u + sl n - 0.18 u /. _ :> (mid - 0.04 u + sl n)}],
    Line[{mid + 0.04 u - sl n, mid + 0.40 u + sl n}]
  } /. {
    (* Clean exact coordinates for the two parallel angled slashes *)
    Line[{mid - 0.22 u - sl n + 0.18 u, _}] :> Line[{mid - 0.36 u - sl n, mid - 0.04 u + sl n}],
    Line[{mid + 0.04 u - sl n, mid + 0.40 u + sl n}] :> Line[{mid + 0.04 u - sl n, mid + 0.36 u + sl n}]
  }
];

opVertex[pos_] := Module[{r = 0.64, d},
  d = r / Sqrt[2];
  {
    (* Subtle outer halo + crisp crossed-circle QFT composite-operator symbol *)
    {EdgeForm[{opcol, AbsoluteThickness[1.45]}], White, Disk[pos, r]},
    {opcol, CapForm["Butt"], AbsoluteThickness[1.25],
     Line[{pos + {-d, -d}, pos + {d, d}}],
     Line[{pos + {-d, d}, pos + {d, -d}}]}
  }
];

prims[fg_] := First @ Cases[Render[fg][[1]], Tooltip[p_, ___] :> p, Infinity];
restyle[p_] := Module[{q = p},
  q = DeleteCases[q, {GrayLevel[0.35], _Line}, Infinity];
  q = DeleteCases[q, _Text, Infinity];
  (* Convert FeynArts crimson tagged lines into dedicated BV cut-edge symbol *)
  q = q /. {RGBColor[r_ /; r > 0.5, _, _], Thickness[_], Line[{a_, b_}]} :> cutEdge[a, b];
  q = q /. {Thickness[0.005] -> AbsoluteThickness[1.35], Thickness[0.012] -> AbsoluteThickness[2.6]};
  q = q /. {Dashing[{a_ /; a < 0.01, _}], Line[{p1_, p2_}]} :> {ghostc, Disk[#, 0.11] & /@
            Table[p1 + t (p2 - p1), {t, 0, 1, 1/Round[Norm[p2 - p1]/0.46]}]};
  q = q /. Dashing[{a_, b_}] :> If[a < 0.01,
        Sequence @@ {ghostc, AbsoluteDashing[{0.1, 3.1}], CapForm["Round"], AbsoluteThickness[2.5]},
        AbsoluteDashing[{5.5, 3.5}]];
  q = q /. {PointSize[_], pts__Point} :> {Black, Disk[#[[1]], 0.35] & /@ {pts}};
  q];

O0 = {6.5, 10.}; I1 = {13., 14.}; I2 = {13., 6.}; ctr = (O0 + I1 + I2)/3;
endlab[a_, b_, la_, lb_] := Module[{d = b - a, n, s},
  n = Normalize[{-d[[2]], d[[1]]}]; s = If[n.((a + b)/2 - ctr) < 0, -1, 1];
  {Text[lab[la], a + 0.21 d + 1.38 s n], Text[lab[lb], a + 0.79 d + 1.38 s n]}];

decor[title_, extTop_, extBot_, labs_] := {
  Text[up[Style[title, Bold, FontSize -> 16.5]], {4.5, 15.65}],
  opVertex[O0],
  Text[Style[FromCharacterCode[16^^1D4AA], FontFamily -> font, FontSlant -> Plain, FontSize -> 17.5], O0 - {1.50, 0}],
  Text[lab[Subscript["I", "1"]], I1 + {-0.75, 0.98}],
  Text[lab[Subscript["I", "2"]], I2 + {-0.75, -0.98}],
  Text[lab[extTop], {21.25, 15.15}],
  Text[lab[extBot], {21.35, 4.85}],
  Text[labS[Subscript["p", "1"]], {17.0, 15.65}],
  Text[labS[Subscript["p", "2"]], {17.0, 4.35}],
  labs};

labelsStd = <|
  "S1" -> {endlab[O0, I1, psip, psipd], endlab[I1, I2, psip, psib], endlab[O0, I2, phib, phi]},
  "S2" -> {endlab[O0, I1, phib, phibd], endlab[I1, I2, phib, phi], endlab[O0, I2, psip, psib]},
  "S3" -> {endlab[O0, I1, psip, psib], endlab[I1, I2, psibd, psib], endlab[O0, I2, phib, phi]},
  "S4" -> {endlab[O0, I1, phib, phi], endlab[I1, I2, phid, phi], endlab[O0, I2, psip, psib]}
|>;
titlesStd = <|
  "S1" -> Subscript["S", "1"], "S2" -> Subscript["S", "2"],
  "S3" -> Subscript["S", "3"], "S4" -> Subscript["S", "4"]
|>;

labelsSpl = <|
  "A1" -> {endlab[O0, I1, psip, psipd], endlab[I1, I2, psip, psib], endlab[O0, I2, phib, psibd]},
  "A2" -> {endlab[O0, I1, Fbd, Fb],     endlab[I1, I2, Fbd, psib],  endlab[O0, I2, phib, psibd]},
  "B"  -> {endlab[O0, I1, psip, psib],  endlab[I1, I2, psibd, psib],endlab[O0, I2, phib, psibd]},
  "C"  -> {endlab[O0, I1, psip, psib],  endlab[I1, I2, psibd, phib],endlab[O0, I2, phib, phibd]}
|>;
titlesSpl = <|
  "A1" -> Subscript["A", "1"], "A2" -> Subscript["A", "2"],
  "B"  -> "B",                 "C"  -> "C"
|>;

picStd[k_] := Graphics[{
  restyle[prims[Paint[graphsStd[k], ColumnsXRows -> 1, SheetHeader -> None, Numbering -> None, DisplayFunction -> Identity]]],
  decor[titlesStd[k], cA, lbarB, labelsStd[k]]},
  PlotRange -> {{2.5, 22.8}, {3.1, 16.8}}, ImageSize -> 335, Background -> None];

picSpl[k_] := Graphics[{
  restyle[prims[Paint[graphsSpl[k], ColumnsXRows -> 1, SheetHeader -> None, Numbering -> None, DisplayFunction -> Identity]]],
  decor[titlesSpl[k], cA, cB, labelsSpl[k]]},
  PlotRange -> {{2.5, 22.8}, {3.1, 16.8}}, ImageSize -> 335, Background -> None];

rowStd = GraphicsRow[picStd /@ {"S1", "S2", "S3", "S4"}, Spacings -> 0, ImageSize -> 1340];
rowSpl = GraphicsRow[picSpl /@ {"A1", "A2", "B", "C"},   Spacings -> 0, ImageSize -> 1340];

Export[FileNameJoin[{artDir, "fig_konishi_std.pdf"}],   rowStd];
Export[FileNameJoin[{artDir, "fig_konishi_split.pdf"}], rowSpl];
Export[FileNameJoin[{here, "preview_std.png"}],         rowStd, ImageResolution -> 180, Background -> White];
Export[FileNameJoin[{here, "preview_split.png"}],       rowSpl, ImageResolution -> 180, Background -> White];
Print["Exported upgraded fig_konishi_std.pdf and fig_konishi_split.pdf successfully!"];
