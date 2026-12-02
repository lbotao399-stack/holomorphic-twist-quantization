(* Generate publication-grade FeynArts 3.12 vector PDF diagrams for Sections 2 & 4:
   1) fig_tree_ward.pdf         : 3 tree-level Feynman-gauge Ward diagrams (a)-(c)
   2) fig_scale_anomaly.pdf     : 8 diagrams - broken scale-invariance QME (beta function) & quantum dimension (gamma_O)
   3) fig_sym_selfenergies.pdf  : 8 diagrams - 1-loop VV, lambda-lambda, c'-c self-energies, V-lambda-lambda vertex & MSbar CT
   4) fig_sym_brst_ward.pdf     : 8 diagrams - all tree & 1-loop pure-BRST transversality delta<V_mu c'> = 0 graphs
   5) fig_sym_susy_ward_12.pdf  : 14 diagrams - ALL 12 1-loop classes of delta<V_mu lambda_sigma> + Delta_0 + delta S_susy
   6) fig_bmhv_composite.pdf    : 6 diagrams - concrete 1-loop BMHV composite-operator diagrams for f_++ f_++, f_++ bar_lambda, f_++ d_+ c
   7) fig_wick_cut.pdf          : 4 diagrams - Costello Wick expansion & Q_BV boundary cut (a)-(d)
*)
here = DirectoryName[$InputFileName];
artDir = ParentDirectory[here];
SetDirectory[here];
If[DirectoryQ["/Users/libotao/Library/Wolfram/Applications/FeynCalc/FeynArts"],
  PrependTo[$Path, "/Users/libotao/Library/Wolfram/Applications/FeynCalc/FeynArts"]];
Quiet[Get["FeynArts`"]];

font   = "STIXGeneral";
ghostc = RGBColor[0.10, 0.16, 0.42];
cutc   = RGBColor[0.74, 0.13, 0.16];
opcol  = RGBColor[0.10, 0.14, 0.24];
ctcol  = RGBColor[0.14, 0.30, 0.68];
momcol = RGBColor[0.25, 0.28, 0.34];

lab[x_, sz_:13.6]  := Style[x, FontFamily -> font, FontSlant -> Italic, FontSize -> sz];
up[x_, sz_:13.0]   := Style[x, FontFamily -> font, FontSlant -> Plain,  FontSize -> sz];
rmS[x_]            := Style[x, FontFamily -> font, FontSlant -> Plain,  FontSize -> 9.8];
bar[x_]            := OverBar[x];
dag                = "\[DoubleDagger]";

cgh   = up[FromCharacterCode[16^^1D520], 13.6];
calO  = up[FromCharacterCode[16^^1D4AA], 13.0];
calOs = up[FromCharacterCode[16^^1D4AA], 9.8];
calT  = lab[FromCharacterCode[16^^1D4AF], 12.0];
calG  = lab[FromCharacterCode[16^^1D4A2], 12.0];
calE  = up[FromCharacterCode[16^^2130], 14.2];
calL  = up[FromCharacterCode[16^^2112], 13.2];
ehat  = Overscript[lab["\[CurlyEpsilon]", 12.0], up["^", 8.8]];
adotS = Overscript[lab["a", 9.6], up[".", 10.2]];
cghp  = Superscript[cgh, up["\[Prime]", 11.5]];
cA    = Superscript[cgh, lab["A", 10.0]];
cB    = Superscript[cgh, lab["B", 10.0]];
cpB   = Subscript[cghp, lab["B", 10.0]];
Vmu   = Subscript[lab["V"], lab["\[Mu]", 10.2]];
Vnu   = Subscript[lab["V"], lab["\[Nu]", 10.2]];
VmuA  = Subsuperscript[lab["V"], lab["\[Mu]", 10.2], lab["A", 10.0]];
VnuB  = Subsuperscript[lab["V"], lab["\[Nu]", 10.2], lab["B", 10.0]];
lamS  = Subscript[lab["\[Lambda]"], lab["\[Sigma]", 10.2]];
lamSB = Subsuperscript[lab["\[Lambda]"], lab["\[Sigma]", 10.2], lab["B", 10.0]];
lbar  = bar[lab["\[Lambda]"]];
lbarC = Superscript[bar[lab["\[Lambda]"]], lab["C", 10.0]];
lbarE = Superscript[bar[lab["\[Lambda]"]], lab["E", 10.0]];
fhat  = Subscript[Overscript[lab["f"], up["^", 8.8]], up["++", 9.6]];
fpp   = Subscript[lab["f"], up["++", 9.6]];
Qxi   = Subscript[lab["Q"], lab["\[Xi]", 10.2]];
Qlin  = Subscript[lab["Q"], rmS["lin"]];
Qquad = Subscript[lab["Q"], rmS["quad"]];
dmucA = Row[{up["\[Minus]", 12.6], Subscript[up["\[PartialD]", 13.2], lab["\[Mu]", 10.2]], cA}];
dpc   = Row[{up["\[Minus]", 12.4], Subscript[up["\[PartialD]", 13.0], up["+", 9.8]], cgh}];
dV    = Row[{up["\[Minus]", 12.6], up["\[PartialD]", 13.0], up["\[CenterDot]", 12.5], lab["V"]}];
phidd = Superscript[lab["\[CurlyPhi]"], up[dag, 10.4]];
Slc   = Subscript[lab["S", 12.2], Row[{lab["\[Lambda]", 9.4], Superscript[up[FromCharacterCode[16^^1D520], 9.8], up["\[Prime]", 8.8]]}]];

(* Primitives *)
cutEdge[p1_, p2_] := Module[{u = Normalize[p2 - p1], n, mid = (p1 + p2)/2, sep = 0.19, gap = 0.42, sl = 0.68},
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

opVertex[pos_, r_:0.60, col_:opcol] := Module[{d = r / Sqrt[2]},
  {
    {EdgeForm[{col, AbsoluteThickness[1.38]}], White, Disk[pos, r]},
    {col, CapForm["Butt"], AbsoluteThickness[1.18],
     Line[{pos + {-d, -d}, pos + {d, d}}],
     Line[{pos + {-d, d}, pos + {d, -d}}]}
  }
];

insDisk[pos_, r_:0.46, col_:cutc] := {
  {EdgeForm[{col, AbsoluteThickness[1.35]}], RGBColor[0.98, 0.91, 0.91], Disk[pos, r]}
};

momArrow[p1_, p2_, txt_, off_:1.18, ah_:0.045] := Module[{u = Normalize[p2 - p1], n},
  n = {-u[[2]], u[[1]]};
  {
    momcol, AbsoluteThickness[0.95], Arrowheads[ah],
    Arrow[{p1 + 0.28 (p2 - p1) + off n, p1 + 0.72 (p2 - p1) + off n}],
    Text[lab[txt, 12.4], (p1 + p2)/2 + (off + 0.95) n]
  }
];

wavySeg[p1_, p2_, ncyc_:6, amp_:0.40] := Module[{u = Normalize[p2 - p1], n, len = Norm[p2 - p1], pts},
  n = {-u[[2]], u[[1]]};
  pts = Table[p1 + s len u + amp Sin[2 Pi ncyc s] n, {s, 0, 1, 1/(24 ncyc)}];
  {Black, AbsoluteThickness[1.30], Line[pts]}
];

wavyArc[ctr_, rx_, ry_, th1_, th2_, ncyc_:11, amp_:0.34] := Module[{pts},
  pts = Table[
    Module[{th = th1 + s (th2 - th1), base, radn},
      base = ctr + {rx Cos[th], ry Sin[th]};
      radn = Normalize[{Cos[th]/rx, Sin[th]/ry}];
      base + amp Sin[2 Pi ncyc s] radn
    ], {s, 0, 1, 1/200}];
  {Black, AbsoluteThickness[1.30], Line[pts]}
];

ghostSeg[p1_, p2_, arrow_:True] := Module[{mid = (p1 + p2)/2, u = Normalize[p2 - p1], n, ndots},
  n = {-u[[2]], u[[1]]};
  ndots = Max[4, Round[Norm[p2 - p1]/0.52]];
  {
    ghostc,
    Disk[#, 0.115] & /@ Table[p1 + s (p2 - p1), {s, 0, 1, 1/ndots}],
    If[arrow, {Polygon[{mid + 0.36 u, mid - 0.28 u + 0.24 n, mid - 0.28 u - 0.24 n}]}, {}]
  }
];

ghostArc[ctr_, rx_, ry_, th1_, th2_, arrow_:True] := Module[{ndots, thm = (th1 + th2)/2, mid, tang, n},
  ndots = Max[12, Round[0.5 (rx + ry) Abs[th2 - th1]/0.52]];
  mid = ctr + {rx Cos[thm], ry Sin[thm]};
  tang = Sign[th2 - th1] Normalize[{-rx Sin[thm], ry Cos[thm]}];
  n = {-tang[[2]], tang[[1]]};
  {
    ghostc,
    Disk[#, 0.115] & /@ Table[ctr + {rx Cos[th1 + s (th2 - th1)], ry Sin[th1 + s (th2 - th1)]}, {s, 0, 1, 1/ndots}],
    If[arrow, {Polygon[{mid + 0.38 tang, mid - 0.28 tang + 0.24 n, mid - 0.28 tang - 0.24 n}]}, {}]
  }
];

fermSeg[p1_, p2_, arrow_:False] := Module[{mid = (p1 + p2)/2, u = Normalize[p2 - p1], n},
  n = {-u[[2]], u[[1]]};
  {
    Black, AbsoluteThickness[1.32], Line[{p1, p2}],
    If[arrow, {Polygon[{mid + 0.36 u, mid - 0.28 u + 0.24 n, mid - 0.28 u - 0.24 n}]}, {}]
  }
];

fermArc[ctr_, rx_, ry_, th1_, th2_] := {
  Black, AbsoluteThickness[1.32], Circle[ctr, {rx, ry}, {Min[th1, th2], Max[th1, th2]}]
};

restyleFA[p_] := Module[{q = p},
  q = DeleteCases[q, {GrayLevel[0.35], _Line}, Infinity];
  q = DeleteCases[q, _Text, Infinity];
  q = q /. {RGBColor[r_ /; r > 0.5, _, _], Thickness[_], Line[{a_, b_}]} :> cutEdge[a, b];
  q = q /. {Thickness[0.005] -> AbsoluteThickness[1.30], Thickness[0.012] -> AbsoluteThickness[2.4]};
  q = q /. {Dashing[{a_ /; a < 0.01, _}], Line[pts_ /; Length[pts] == 2]} :> {ghostc, Disk[#, 0.115] & /@
            Table[pts[[1]] + s (pts[[2]] - pts[[1]]), {s, 0, 1, 1/Max[3, Round[Norm[pts[[2]] - pts[[1]]]/0.50]]}]};
  q = q /. {Dashing[{a_ /; a < 0.01, _}], Circle[ctr_, rad_, {th1_, th2_}]} :> {ghostc, Disk[#, 0.115] & /@
            Table[ctr + rad {Cos[th], Sin[th]}, {th, th1, th2, (th2 - th1)/Max[8, Round[rad Abs[th2 - th1]/0.52]]}]};
  q = q /. {PointSize[_], pts__Point} :> {Black, Disk[#[[1]], 0.33] & /@ {pts}};
  q
];

paintFA[ins_, shapeRules_:{}] := Module[{fgp, r},
  fgp = Paint[ins, ColumnsXRows -> 1, SheetHeader -> None, Numbering -> None, AutoEdit -> False, DisplayFunction -> Identity];
  If[shapeRules =!= {}, fgp = fgp /. shapeRules];
  r = Render[fgp];
  restyleFA[First @ Cases[r[[1]], Tooltip[p_, ___] :> p, Infinity]]
];

(* Core FeynArts topology & field insertions *)
top1PI   = CreateTopologies[1, 1 -> 1, ExcludeTopologies -> {Tadpoles}];
topAll11 = CreateTopologies[1, 1 -> 1];
top12    = CreateTopologies[1, 1 -> 2, ExcludeTopologies -> {Tadpoles, SelfEnergies, WFCorrections}, Adjacencies -> {3}];

insVVall   = InsertFields[top1PI[[{2}]], {S[1]} -> {S[1]}, Model -> FileNameJoin[{here, "Sec2Ward"}], GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
insVVglu   = DiagramSelect[insVVall, FreeQ[List @@ #, S[4] | -S[4] | S[2] | S[3] | -S[3]] &];
insVVgho   = DiagramSelect[insVVall, !FreeQ[List @@ #, S[4] | -S[4]] &];
insVVlam   = DiagramSelect[insVVall, !FreeQ[List @@ #, S[2]] &];
insTad     = InsertFields[topAll11[[{1}]], {S[1]} -> {S[1]}, Model -> FileNameJoin[{here, "Sec2Ward"}], GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
insVVtad   = DiagramSelect[insTad, FreeQ[List @@ #, S[4] | -S[4] | S[2] | S[3] | -S[3]] &];
insGhSE    = InsertFields[top1PI, {S[4]} -> {S[4]}, Model -> FileNameJoin[{here, "Sec2Ward"}], GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
insLamSE   = InsertFields[top1PI, {S[2]} -> {S[2]}, Model -> FileNameJoin[{here, "Sec2Ward"}], GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
insTriVLL  = InsertFields[top12, {S[1]} -> {S[2], S[2]}, Model -> FileNameJoin[{here, "Sec2Ward"}], GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
insTriOLam = InsertFields[top12, {S[5]} -> {S[2], S[2]}, Model -> FileNameJoin[{here, "Sec2Ward"}], GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
insTriOVL  = InsertFields[top12, {S[5]} -> {S[2], S[1]}, Model -> FileNameJoin[{here, "Sec2Ward"}], GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
insBubF2   = DiagramSelect[insVVall, !FreeQ[List @@ #, S[3] | -S[3]] &];

seRange = {{-1.4, 21.8}, {3.2, 16.6}};
seSize  = 270;
tag[s_] := Text[up[Style[s, Bold, FontSize -> 13.5]], {0.5, 15.2}];
bot[e_] := Text[e, {10.0, 4.3}];

(* ==========================================================================
   1. fig_tree_ward.pdf: Three tree-level Feynman-gauge Ward diagrams (a)+(b)+(c)=0
      with explicit external commuting supersymmetry ghost leg \xi
   ========================================================================== *)
xicol = RGBColor[0.48, 0.14, 0.56];
xiLeg[vpos_, len_:3.4] := {
  {xicol, AbsoluteDashing[{4.2, 2.8}], AbsoluteThickness[1.40], Line[{vpos + {0, len}, vpos}]},
  {xicol, Disk[vpos + {0, len}, 0.23]},
  Text[Style[lab["\[Xi]", 13.8], FontColor -> xicol], vpos + {0, len + 0.92}]
};

aL = {3.8, 9.4};  aR = {14.6, 9.4};
bL = {23.6, 9.4}; bR = {34.4, 9.4};
cL = {42.8, 9.4}; cM = {49.8, 9.4}; cR = {56.8, 9.4};

rowTreeWard = Graphics[{
  (* (a) *)
  xiLeg[aL], fermSeg[aL, aR, False], opVertex[aL, 0.60, opcol], {Black, Disk[aR, 0.28]}, momArrow[aL, aR, "p", 1.12, 0.014],
  Text[up[Style["(a)", Bold, FontSize -> 14.2]], {1.3, 14.3}],
  Text[Row[{Qxi, VmuA}], {3.8, 7.0}], Text[lamSB, {16.3, 9.4}],
  Text[Subscript[lab["P", 12.2], lab["\[Lambda]\[Lambda]", 10.4]], {9.2, 7.3}],

  (* + *)
  Text[up[Style["+", Bold, FontSize -> 18.0]], {19.1, 9.4}],

  (* (b) *)
  xiLeg[bR], wavySeg[bL, bR, 7, 0.40], {Black, Disk[bL, 0.28]}, opVertex[bR, 0.60, opcol], momArrow[bL, bR, "p", 1.20, 0.014],
  Text[up[Style["(b)", Bold, FontSize -> 14.2]], {20.9, 14.3}],
  Text[VmuA, {21.8, 9.4}], Text[Row[{Qxi, lamSB}], {34.4, 7.0}],
  Text[Subscript[lab["P", 12.2], up["VV", 9.8]], {29.0, 7.3}],

  (* + *)
  Text[up[Style["+", Bold, FontSize -> 18.0]], {38.6, 9.4}],

  (* (c) *)
  xiLeg[cM], ghostSeg[cL, cM, True], fermSeg[cM, cR, False],
  opVertex[cL, 0.60, opcol], insDisk[cM, 0.48, cutc], {Black, Disk[cR, 0.28]},
  Text[up[Style["(c)", Bold, FontSize -> 14.2]], {40.4, 14.3}],
  Text[dmucA, {42.8, 7.0}],
  Text[Style[Slc, FontColor -> cutc], {49.8, 7.15}],
  Text[Subscript[lab["P", 11.8], Row[{cgh, cghp}]], {46.3, 11.2}],
  Text[Subscript[lab["P", 11.8], lab["\[Lambda]\[Lambda]", 10.0]], {53.3, 11.2}],
  Text[lamSB, {58.5, 9.4}],

  (* = 0 *)
  Text[up[Style["=  0", Bold, FontSize -> 17.5]], {63.7, 9.4}]
}, PlotRange -> {{-0.2, 67.2}, {5.6, 15.6}}, ImageSize -> 1140];
Export[FileNameJoin[{artDir, "fig_tree_ward.pdf"}], rowTreeWard];
Export[FileNameJoin[{here, "preview_tree_ward.png"}], rowTreeWard, ImageResolution -> 170, Background -> White];

(* ==========================================================================
   2. Three separated-point correlator scale-QME figures (with delta^(d) BV cuts):
      - fig_scale_bulk.pdf      : (a1)-(a4) bulk QME -> beta-function trace anomaly
      - fig_scale_letter.pdf    : (b1)-(b4) single-letter QME -> gamma_Phi^(1)
      - fig_scale_composite.pdf : (c1)-(c4) composite QME -> gamma_{bar_lam lam}^(1)
   ========================================================================== *)
Ddil = Style[Subscript[up["\[CapitalDelta]", 11.4], rmS["dil,0"]], FontColor -> cutc];

(* Part 1: Bulk QME with explicit delta^(d) antibracket cut edge *)
scA1 = Graphics[{
  wavySeg[{0.8, 10.0}, {4.2, 10.0}, 3, 0.36], cutEdge[{4.2, 10.0}, {7.8, 10.0}],
  wavyArc[{11.4, 10.0}, 3.6, 3.0, 0, Pi, 6, 0.32], wavyArc[{11.4, 10.0}, 3.6, 3.0, Pi, 2 Pi, 6, 0.32],
  wavySeg[{15.0, 10.0}, {19.0, 10.0}, 3, 0.36],
  {Black, Disk[{4.2, 10.0}, 0.30], Disk[{7.8, 10.0}, 0.30], Disk[{15.0, 10.0}, 0.30]},
  tag["(a1)"], Text[VmuA, {-0.4, 10.0}], Text[VnuB, {20.4, 10.0}], Text[Ddil, {6.0, 12.3}],
  bot[Row[{up["gluon (+19/6)", 11.2]}]]}, PlotRange -> seRange, ImageSize -> seSize];
scA2 = Graphics[{
  wavySeg[{0.8, 10.0}, {4.2, 10.0}, 3, 0.36], cutEdge[{4.2, 10.0}, {7.8, 10.0}],
  ghostArc[{11.4, 10.0}, 3.6, 3.0, Pi, 0, True], ghostArc[{11.4, 10.0}, 3.6, 3.0, 0, -Pi, True],
  wavySeg[{15.0, 10.0}, {19.0, 10.0}, 3, 0.36],
  {Black, Disk[{4.2, 10.0}, 0.30], Disk[{7.8, 10.0}, 0.30], Disk[{15.0, 10.0}, 0.30]},
  tag["(a2)"], Text[VmuA, {-0.4, 10.0}], Text[VnuB, {20.4, 10.0}], Text[Ddil, {6.0, 12.3}],
  bot[Row[{up["ghost (+1/6)", 11.2]}]]}, PlotRange -> seRange, ImageSize -> seSize];
scA3 = Graphics[{
  wavySeg[{0.8, 10.0}, {4.2, 10.0}, 3, 0.36], cutEdge[{4.2, 10.0}, {7.8, 10.0}],
  fermArc[{11.4, 10.0}, 3.6, 3.0, 0, 2 Pi],
  wavySeg[{15.0, 10.0}, {19.0, 10.0}, 3, 0.36],
  {Black, Disk[{4.2, 10.0}, 0.30], Disk[{7.8, 10.0}, 0.30], Disk[{15.0, 10.0}, 0.30]},
  tag["(a3)"], Text[VmuA, {-0.4, 10.0}], Text[VnuB, {20.4, 10.0}], Text[Ddil, {6.0, 12.3}],
  bot[Row[{up["gaugino (\[Minus]4/3)", 11.2]}]]}, PlotRange -> seRange, ImageSize -> seSize];
scA4 = Graphics[{
  wavySeg[{2.0, 10.0}, {10.0, 10.0}, 5, 0.40], wavySeg[{10.0, 10.0}, {18.0, 10.0}, 5, 0.40],
  opVertex[{10.0, 10.0}, 0.60, cutc],
  tag["(a4)"], Text[VmuA, {0.2, 10.0}], Text[VnuB, {19.8, 10.0}],
  Text[Style[Row[{up["+", 11.8], Subscript[lab["\[Beta]", 12.2], rmS["1"]], up["/(2", 11.6], lab["g", 12.0], up[") ", 11.6], Superscript[lab["F", 12.2], rmS["2"]]}], FontColor -> cutc], {10.0, 12.6}],
  bot[Style[up["trace anomaly", 11.4], FontColor -> cutc]]}, PlotRange -> seRange, ImageSize -> seSize];

rowScaleBulk = GraphicsGrid[{{scA1, scA2, scA3, scA4}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_scale_bulk.pdf"}], rowScaleBulk];
Export[FileNameJoin[{here, "preview_scale_bulk.png"}], rowScaleBulk, ImageResolution -> 170, Background -> White];

(* Part 2: Single-letter QME with explicit delta^(d) BV cut *)
gC2u = Row[{Superscript[lab["g", 11.2], rmS["2"]], Subscript[lab["C", 11.2], rmS["2"]], up["/(16", 11.0], Superscript[up["\[Pi]", 11.2], rmS["2"]], up[")", 11.0]}];
scB1 = Graphics[{
  fermSeg[{1.0, 10.0}, {4.2, 10.0}, False], cutEdge[{4.2, 10.0}, {7.8, 10.0}],
  wavyArc[{11.4, 10.0}, 3.6, 2.9, 0, Pi, 6, 0.32], fermArc[{11.4, 10.0}, 3.6, 2.9, Pi, 2 Pi],
  fermSeg[{15.0, 10.0}, {18.8, 10.0}, False],
  {Black, Disk[{4.2, 10.0}, 0.30], Disk[{7.8, 10.0}, 0.30], Disk[{15.0, 10.0}, 0.30]},
  tag["(b1)"], Text[lab["\[Lambda]"], {-0.2, 10.0}], Text[lbar, {20.2, 10.0}],
  Text[Ddil, {6.0, 12.3}],
  bot[Row[{up["left (\[Minus]", 11.0], gC2u, up[")", 11.0]}]]}, PlotRange -> seRange, ImageSize -> seSize];
scB2 = Graphics[{
  fermSeg[{1.0, 10.0}, {5.0, 10.0}, False],
  wavyArc[{8.6, 10.0}, 3.6, 2.9, 0, Pi, 6, 0.32], fermArc[{8.6, 10.0}, 3.6, 2.9, Pi, 2 Pi],
  cutEdge[{12.2, 10.0}, {15.8, 10.0}], fermSeg[{15.8, 10.0}, {18.8, 10.0}, False],
  {Black, Disk[{5.0, 10.0}, 0.30], Disk[{12.2, 10.0}, 0.30], Disk[{15.8, 10.0}, 0.30]},
  tag["(b2)"], Text[lab["\[Lambda]"], {-0.2, 10.0}], Text[lbar, {20.2, 10.0}],
  Text[Ddil, {14.0, 12.3}],
  bot[Row[{up["right (\[Minus]", 11.0], gC2u, up[")", 11.0]}]]}, PlotRange -> seRange, ImageSize -> seSize];
scB3 = Graphics[{
  fermSeg[{2.0, 10.0}, {10.0, 10.0}, False], fermSeg[{10.0, 10.0}, {18.0, 10.0}, False],
  opVertex[{10.0, 10.0}, 0.56, ctcol],
  tag["(b3)"], Text[lab["\[Lambda]"], {0.4, 10.0}], Text[lbar, {19.6, 10.0}],
  Text[Style[Subsuperscript[lab["S", 12.0], Row[{rmS["ct,"], lab["\[Lambda]", 9.6]}], OverBar[rmS["MS"]]], FontColor -> ctcol], {10.0, 12.7}],
  bot[Row[{Subscript[up["\[CapitalDelta]", 11.4], lab["d", 9.6]], up[" = ", 11.4], lab["d", 11.4], up[" " <> FromCharacterCode[16^^2192] <> " 0", 11.4]}]]}, PlotRange -> seRange, ImageSize -> seSize];
scB4 = Graphics[{
  {ctcol, AbsoluteDashing[{4.5, 3.0}], AbsoluteThickness[1.35], Line[{{2.2, 10.0}, {10.0, 10.0}}]},
  fermSeg[{10.0, 10.0}, {17.8, 10.0}, False],
  opVertex[{10.0, 10.0}, 0.58, ctcol],
  tag["(b4)"], Text[Superscript[lab["\[Lambda]"], up[dag, 10.0]], {0.5, 10.0}], Text[lab["\[Lambda]"], {19.4, 10.0}],
  Text[Style[Row[{up["\[Minus]", 11.8], lab["\[CurlyTheta]", 12.2], Subsuperscript[lab["\[Gamma]", 12.0], lab["\[Lambda]", 9.6], rmS["(1)"]]}], FontColor -> ctcol], {10.0, 12.6}],
  bot[Style[Row[{Subsuperscript[lab["\[Gamma]", 11.4], lab["\[Lambda]", 9.2], rmS["(1)"]], up[" = +", 11.0], gC2u}], FontColor -> ctcol]]}, PlotRange -> seRange, ImageSize -> seSize];

rowScaleLetter = GraphicsGrid[{{scB1, scB2, scB3, scB4}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_scale_letter.pdf"}], rowScaleLetter];
Export[FileNameJoin[{here, "preview_scale_letter.png"}], rowScaleLetter, ImageResolution -> 170, Background -> White];

(* Part 3: Composite-operator QME in separated-point correlators (with delta^(d) BV cuts) *)
O0c = {6.5, 10.0}; I1c = {13.0, 14.0}; I2c = {13.0, 6.0};
scC1 = Graphics[{
  fermSeg[O0c, {10.8, 14.0}, False], cutEdge[{10.8, 14.0}, {14.6, 14.0}],
  fermSeg[O0c, I2c, False], wavySeg[{14.6, 14.0}, I2c, 4, 0.34],
  fermSeg[{14.6, 14.0}, {19.8, 15.0}, False], fermSeg[I2c, {19.8, 5.0}, False],
  opVertex[O0c, 0.60, opcol], {Black, Disk[{10.8, 14.0}, 0.30], Disk[{14.6, 14.0}, 0.30], Disk[I2c, 0.30]},
  Text[up[Style["(c1)", Bold, FontSize -> 13.5]], {2.0, 15.2}],
  Text[Subscript[calO, lab["\[Lambda]", 10.2]], O0c - {1.85, 0}],
  Text[Ddil, {12.7, 15.7}], Text[lbar, {21.0, 15.0}], Text[lab["\[Lambda]"], {21.0, 5.0}],
  Text[Row[{up["+8  (", 11.4], Subscript[up["\[CapitalDelta]", 11.4], rmS["dil,0"]], up[" cut)", 11.4]}], {11.8, 3.7}]
}, PlotRange -> {{0.6, 22.4}, {2.6, 16.6}}, ImageSize -> seSize];

scC2 = Graphics[{
  cutEdge[O0c, I1c], fermSeg[O0c, I2c, False], wavySeg[I1c, I2c, 4, 0.34],
  fermSeg[I1c, {19.8, 15.0}, False], fermSeg[I2c, {19.8, 5.0}, False],
  opVertex[O0c, 0.60, opcol], {Black, Disk[I1c, 0.31], Disk[I2c, 0.31]},
  Text[up[Style["(c2)", Bold, FontSize -> 13.5]], {2.0, 15.2}],
  Text[Subscript[calO, lab["\[Lambda]", 10.2]], O0c - {1.85, 0}],
  Text[Style[Row[{up["2", 10.8], lab["\[CurlyEpsilon]\[CurlyTheta]", 11.0], Subscript[calO, lab["\[Lambda]", 9.0]]}], FontColor -> cutc], {8.8, 13.5}],
  Text[lbar, {21.0, 15.0}], Text[lab["\[Lambda]"], {21.0, 5.0}],
  Text[Row[{up["+8  (2", 11.2], lab["\[CurlyEpsilon]\[CurlyTheta]", 11.2], Subscript[calO, lab["\[Lambda]", 9.2]], up[" cut)", 11.2]}], {11.8, 3.7}]
}, PlotRange -> {{0.6, 22.4}, {2.6, 16.6}}, ImageSize -> seSize];

scC3 = Graphics[{
  fermSeg[{6.8, 10.0}, {18.6, 14.8}, False], fermSeg[{6.8, 10.0}, {18.6, 5.2}, False],
  opVertex[{6.8, 10.0}, 0.62, ctcol],
  Text[up[Style["(c3)", Bold, FontSize -> 13.5]], {2.0, 15.2}],
  Text[Style[Row[{up["\[Delta]", 12.2], Subsuperscript[calO, lab["\[Lambda]", 9.6], rmS["(1)"]]}], FontColor -> ctcol], {3.8, 10.0}],
  Text[lbar, {20.2, 15.0}], Text[lab["\[Lambda]"], {20.2, 5.0}],
  Text[up["\[Minus]8  (CT defect)", 11.4], {12.2, 3.7}]
}, PlotRange -> {{0.6, 22.4}, {2.6, 16.6}}, ImageSize -> seSize];

scC4 = Graphics[{
  fermSeg[{6.8, 10.0}, {18.6, 14.8}, False], fermSeg[{6.8, 10.0}, {18.6, 5.2}, False],
  opVertex[{6.8, 10.0}, 0.60, opcol],
  opVertex[{12.7, 12.4}, 0.44, ctcol], opVertex[{12.7, 7.6}, 0.44, ctcol],
  Text[up[Style["(c4)", Bold, FontSize -> 13.5]], {2.0, 15.2}],
  Text[Subscript[calO, lab["\[Lambda]", 10.2]], {4.7, 10.0}],
  Text[Style[Row[{up["\[Minus]", 11.4], Subscript[lab["\[Gamma]", 11.6], lab["\[Lambda]", 9.4]]}], FontColor -> ctcol], {12.3, 14.2}],
  Text[lbar, {20.2, 15.0}], Text[lab["\[Lambda]"], {20.2, 5.0}],
  Text[Style[Row[{up["\[Minus]2 " <> FromCharacterCode[16^^2192] <> " +6 = \[Minus]", 11.2], Subscript[lab["\[Gamma]", 11.4], Row[{lbar, lab["\[Lambda]", 9.2]}]]}], FontColor -> ctcol], {12.6, 3.7}]
}, PlotRange -> {{0.6, 22.4}, {2.6, 16.6}}, ImageSize -> seSize];

rowScaleComp = GraphicsGrid[{{scC1, scC2, scC3, scC4}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_scale_composite.pdf"}], rowScaleComp];
Export[FileNameJoin[{here, "preview_scale_composite.png"}], rowScaleComp, ImageResolution -> 170, Background -> White];

(* ==========================================================================
   3. fig_sym_selfenergies.pdf: Complete 1-loop self-energies & vertex of N=1 SYM
   ========================================================================== *)
se1 = Graphics[{paintFA[Take[insVVglu, 1]], tag["(a1)"], Text[VmuA, {-0.4, 11.7}], Text[VnuB, {20.4, 11.7}],
  bot[Row[{up["(", 10.8], up["19/12 ", 10.8], Subscript[up["\[Delta]", 11.0], lab["\[Mu]\[Nu]", 8.8]], up[" \[Minus] 11/6 ", 10.8], Subscript[lab["P", 10.8], rmS["L"]], up[")", 10.8], ehat}]]}, PlotRange -> seRange, ImageSize -> seSize];
se2 = Graphics[{paintFA[Take[insVVgho, 1]], tag["(a2)"], Text[VmuA, {-0.4, 11.7}], Text[VnuB, {20.4, 11.7}],
  bot[Row[{up["(", 10.8], up["1/12 ", 10.8], Subscript[up["\[Delta]", 11.0], lab["\[Mu]\[Nu]", 8.8]], up[" + 1/6 ", 10.8], Subscript[lab["P", 10.8], rmS["L"]], up[")", 10.8], ehat}]]}, PlotRange -> seRange, ImageSize -> seSize];
se3 = Graphics[{paintFA[Take[insVVlam, 1]], tag["(a3)"], Text[VmuA, {-0.4, 11.7}], Text[VnuB, {20.4, 11.7}],
  bot[Row[{up["\[Minus]2/3 (", 10.8], Subscript[up["\[Delta]", 11.0], lab["\[Mu]\[Nu]", 8.8]], up[" \[Minus] ", 10.8], Subscript[lab["P", 10.8], rmS["L"]], up[")", 10.8], ehat}]]}, PlotRange -> seRange, ImageSize -> seSize];
se4 = Graphics[{paintFA[Take[insVVtad, 1]], tag["(a4)"], Text[VmuA, {-0.4, 11.7}], Text[VnuB, {20.4, 11.7}],
  bot[up["tadpole = 0", 11.4]]}, PlotRange -> seRange, ImageSize -> seSize];

se5 = Graphics[{paintFA[Take[insLamSE, 1]], tag["(b1)"], Text[Superscript[lab["\[Lambda]"], lab["A", 9.6]], {-0.2, 11.5}], Text[Superscript[lbar, lab["B", 9.6]], {20.4, 11.5}],
  bot[Row[{Subscript[lab["Z", 12.0], lab["\[Lambda]", 10.0]], up[" = 1 \[Minus] ", 11.8], ehat}]]}, PlotRange -> seRange, ImageSize -> seSize];
se6 = Graphics[{paintFA[Take[insGhSE, 1]], tag["(b2)"], Text[cA, {-0.2, 11.5}], Text[cpB, {20.4, 11.5}],
  bot[Row[{Subscript[lab["Z", 12.0], cgh], Subscript[lab["Z", 12.0], cghp], up[" = 1 + ", 11.8], ehat, up["/2", 11.8]}]]}, PlotRange -> seRange, ImageSize -> seSize];
se7 = Graphics[{
  paintFA[Take[DiagramSelect[insTriVLL, !FreeQ[List @@ #, S[1]] &], 1]],
  Text[up[Style["(b3)", Bold, FontSize -> 13.5]], {1.8, 15.2}],
  Text[VmuA, {1.2, 11.5}], Text[lbarC, {20.8, 15.0}], Text[Superscript[lab["\[Lambda]"], lab["B", 9.6]], {20.8, 5.0}],
  Text[Row[{Subscript[lab["Z", 12.0], lab["g", 10.0]], up[" = 1 \[Minus] 3", 11.8], ehat, up["/2", 11.8]}], {11.4, 3.8}]
}, PlotRange -> {{0.2, 22.2}, {2.8, 16.6}}, ImageSize -> seSize];
se8 = Graphics[{
  wavySeg[{2.0, 12.2}, {10.0, 12.2}, 4, 0.36], wavySeg[{10.0, 12.2}, {18.0, 12.2}, 4, 0.36],
  fermSeg[{2.0, 7.6}, {18.0, 7.6}, False],
  opVertex[{10.0, 12.2}, 0.54, ctcol], opVertex[{10.0, 7.6}, 0.54, ctcol],
  tag["(b4)"],
  bot[Style[Superscript[Subscript[lab["S", 12.2], rmS["ct"]], bar[rmS["MS"]]], FontColor -> ctcol]]
}, PlotRange -> seRange, ImageSize -> seSize];

gridSE = GraphicsGrid[{{se1, se2, se3, se4}, {se5, se6, se7, se8}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_sym_selfenergies.pdf"}], gridSE];
Export[FileNameJoin[{here, "preview_sym_selfenergies.png"}], gridSE, ImageResolution -> 170, Background -> White];

(* ==========================================================================
   4. fig_sym_brst_ward.pdf: All tree & 1-loop pure-BRST transversality graphs
   ========================================================================== *)
br1 = Graphics[{ghostSeg[{2.4, 10.0}, {17.6, 10.0}, True], opVertex[{2.4, 10.0}, 0.58, opcol], {Black, Disk[{17.6, 10.0}, 0.30]},
  tag["(a1)"], Text[dmucA, {2.8, 7.5}], Text[cpB, {19.4, 10.0}], bot[Row[{up["tree \[Minus]i/", 11.6], Superscript[lab["p", 11.6], rmS["2"]]}]]}, PlotRange -> seRange, ImageSize -> seSize];
br2 = Graphics[{wavySeg[{2.4, 10.0}, {17.6, 10.0}, 6, 0.40], {Black, Disk[{2.4, 10.0}, 0.30]}, opVertex[{17.6, 10.0}, 0.58, opcol],
  tag["(a2)"], Text[VmuA, {0.6, 10.0}], Text[dV, {17.4, 7.5}], bot[Row[{up["tree +i/", 11.6], Superscript[lab["p", 11.6], rmS["2"]]}]]}, PlotRange -> seRange, ImageSize -> seSize];
br3 = Graphics[{paintFA[Take[insGhSE, 1]], opVertex[{0.5, 10.0}, 0.58, opcol],
  tag["(a3)"], Text[dmucA, {1.6, 7.5}], Text[cpB, {20.6, 10.0}], bot[up["+1/2", 11.8]]}, PlotRange -> seRange, ImageSize -> seSize];
br4 = Graphics[{
  wavyArc[{9.4, 10.0}, 3.6, 3.2, Pi, 2 Pi, 6, 0.34], ghostArc[{9.4, 10.0}, 3.6, 3.2, Pi, 0, True],
  ghostSeg[{13.0, 10.0}, {18.2, 10.0}, True], opVertex[{5.8, 10.0}, 0.58, opcol], {Black, Disk[{13.0, 10.0}, 0.33]},
  tag["(a4)"], Text[Row[{up["["], Vmu, up[","], cgh, up["]"]}], {4.2, 7.3}], Text[cpB, {19.9, 10.0}], bot[Row[{up["\[Minus]", 11.8], lab["x", 12.0]}]]}, PlotRange -> seRange, ImageSize -> seSize];

br5 = Graphics[{paintFA[Take[insVVgho, 1]], opVertex[{19.5, 10.0}, 0.58, opcol],
  tag["(b1)"], Text[VmuA, {0.3, 12.0}], Text[dV, {18.6, 7.4}], bot[up["\[Minus]1/4", 11.8]]}, PlotRange -> seRange, ImageSize -> seSize];
br6 = Graphics[{paintFA[Take[insVVglu, 1]], opVertex[{19.5, 10.0}, 0.58, opcol],
  tag["(b2)"], Text[VmuA, {0.3, 12.0}], Text[dV, {18.6, 7.4}], bot[up["+1/4", 11.8]]}, PlotRange -> seRange, ImageSize -> seSize];
br7 = Graphics[{paintFA[Take[insVVlam, 1]], opVertex[{19.5, 10.0}, 0.58, opcol],
  tag["(b3)"], Text[VmuA, {0.3, 12.0}], Text[dV, {18.6, 7.4}], bot[up["0", 11.8]]}, PlotRange -> seRange, ImageSize -> seSize];
br8 = Graphics[{
  wavySeg[{2.2, 10.0}, {10.0, 10.0}, 4, 0.40], wavySeg[{10.0, 10.0}, {17.8, 10.0}, 4, 0.40],
  opVertex[{10.0, 10.0}, 0.60, ctcol], opVertex[{17.8, 10.0}, 0.58, opcol],
  tag["(b4)"], Text[VmuA, {0.4, 10.0}], Text[Style[Row[{lab["a", 12.4], Subscript[lab["S", 12.4], lab["V", 10.0]]}], FontColor -> ctcol], {10.0, 12.4}],
  Text[dV, {17.8, 7.4}], bot[Style[up["transverse = 0", 11.6], FontColor -> ctcol]]}, PlotRange -> seRange, ImageSize -> seSize];

gridBRST = GraphicsGrid[{{br1, br2, br3, br4}, {br5, br6, br7, br8}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_sym_brst_ward.pdf"}], gridBRST];
Export[FileNameJoin[{here, "preview_sym_brst_ward.png"}], gridBRST, ImageResolution -> 170, Background -> White];

(* ==========================================================================
   5. fig_sym_susy_ward_12.pdf: ALL 12 1-loop classes + Delta_0 + delta S_susy
   ========================================================================== *)
swRange = {{-1.5, 21.8}, {2.6, 17.2}};
swSize  = 265;
swTag[s_] := Text[up[Style[s, Bold, FontSize -> 13.5]], {0.2, 15.8}];
swBot[e_] := Text[e, {10.0, 3.5}];
xiStub[vpos_, dir_, len_:2.45, r0_:0.54] := Module[{u = Normalize[dir], p0, p1},
  p0 = vpos + r0 u;
  p1 = vpos + (r0 + len) u;
  {
    {xicol, AbsoluteDashing[{3.8, 2.5}], AbsoluteThickness[1.35], Line[{p1, p0}]},
    {xicol, Disk[p1, 0.22]},
    Text[Style[lab["\[Xi]", 13.0], FontColor -> xicol], p1 + 0.86 u]
  }
];

(* Row 1: T1, T2a, T2b, T2c *)
swT1 = Graphics[{paintFA[Take[insLamSE, 1]], opVertex[{0.5, 10.0}, 0.56, opcol], xiStub[{0.5, 10.0}, {0.42, 0.91}, 2.40, 0.56],
  swTag["(T1)"], Text[Row[{Qxi, VmuA}], {1.6, 7.4}], Text[lamSB, {20.6, 10.0}], swBot[Subscript[calT, rmS["1"]]]}, PlotRange -> swRange, ImageSize -> swSize];
swT2a = Graphics[{paintFA[Take[insVVgho, 1]], opVertex[{19.5, 10.0}, 0.56, opcol], xiStub[{19.5, 10.0}, {0, 1}, 2.50, 0.56],
  swTag["(T2a)"], Text[VmuA, {0.2, 11.8}], Text[Row[{Qlin, lamSB}], {18.3, 7.4}], swBot[Row[{Subscript[calT, rmS["2"]], up[" (+1/12)", 11.0]}]]}, PlotRange -> swRange, ImageSize -> swSize];
swT2b = Graphics[{paintFA[Take[insVVglu, 1]], opVertex[{19.5, 10.0}, 0.56, opcol], xiStub[{19.5, 10.0}, {0, 1}, 2.50, 0.56],
  swTag["(T2b)"], Text[VmuA, {0.2, 11.8}], Text[Row[{Qlin, lamSB}], {18.3, 7.4}], swBot[Row[{Subscript[calT, rmS["2"]], up[" (+19/12)", 11.0]}]]}, PlotRange -> swRange, ImageSize -> swSize];
swT2c = Graphics[{paintFA[Take[insVVlam, 1]], opVertex[{19.5, 10.0}, 0.56, opcol], xiStub[{19.5, 10.0}, {0, 1}, 2.50, 0.56],
  swTag["(T2c)"], Text[VmuA, {0.2, 11.8}], Text[Row[{Qlin, lamSB}], {18.3, 7.4}], swBot[Row[{Subscript[calT, rmS["2"]], up[" (\[Minus]2/3)", 11.0]}]]}, PlotRange -> swRange, ImageSize -> swSize];

(* Row 2: T3, G1a, G1b, G1c *)
swT3 = Graphics[{
  wavySeg[{1.6, 10.0}, {7.0, 10.0}, 4, 0.38],
  wavyArc[{11.4, 10.0}, 4.4, 3.3, 0, Pi, 7, 0.32], wavyArc[{11.4, 10.0}, 4.4, 3.3, Pi, 2 Pi, 7, 0.32],
  {Black, Disk[{7.0, 10.0}, 0.33]}, opVertex[{15.8, 10.0}, 0.58, opcol], xiStub[{15.8, 10.0}, {0.62, 0.78}, 2.40, 0.58],
  swTag["(T3)"], Text[VmuA, {0.2, 10.0}], Text[Row[{Qquad, lamSB}], {16.8, 7.2}], swBot[Row[{Superscript[Subscript[calT, rmS["2"]], rmS["quad"]], up[" (\[Minus]3/2)", 11.0]}]]}, PlotRange -> swRange, ImageSize -> swSize];

swG1a = Graphics[{
  ghostSeg[{1.2, 10.0}, {5.2, 10.0}, True],
  ghostArc[{8.6, 10.0}, 3.4, 3.0, Pi, 0, True], wavyArc[{8.6, 10.0}, 3.4, 3.0, Pi, 2 Pi, 6, 0.32],
  ghostSeg[{12.0, 10.0}, {15.2, 10.0}, True], fermSeg[{15.2, 10.0}, {18.8, 10.0}, False],
  opVertex[{1.2, 10.0}, 0.54, opcol], {Black, Disk[{5.2, 10.0}, 0.31], Disk[{12.0, 10.0}, 0.31]},
  insDisk[{15.2, 10.0}, 0.44, cutc], xiStub[{15.2, 10.0}, {0, 1}, 2.50, 0.44],
  swTag["(G1a)"], Text[dmucA, {1.6, 7.4}], Text[Style[Slc, FontColor -> cutc], {15.2, 8.0}], Text[lamSB, {20.2, 10.0}],
  swBot[Row[{Superscript[Subscript[calG, rmS["1"]], rmS["lin"]], up[" (+1/2)", 11.0]}]]}, PlotRange -> swRange, ImageSize -> swSize];

swG1b = Graphics[{
  ghostSeg[{1.4, 10.0}, {6.0, 10.0}, True],
  ghostArc[{10.0, 10.0}, 4.0, 3.2, Pi, Pi/2, True], fermArc[{10.0, 10.0}, 4.0, 3.2, 0, Pi/2],
  wavyArc[{10.0, 10.0}, 4.0, 3.2, Pi, 2 Pi, 6, 0.32],
  fermSeg[{14.0, 10.0}, {18.6, 10.0}, False],
  opVertex[{1.4, 10.0}, 0.54, opcol], {Black, Disk[{6.0, 10.0}, 0.31], Disk[{14.0, 10.0}, 0.31]},
  insDisk[{10.0, 13.2}, 0.44, cutc], xiStub[{10.0, 13.2}, {0, 1}, 1.95, 0.44],
  swTag["(G1b)"], Text[dmucA, {1.8, 7.4}], Text[Style[Slc, FontColor -> cutc], {10.0, 11.4}], Text[lamSB, {20.1, 10.0}],
  swBot[Row[{Superscript[Subscript[calG, rmS["1"]], rmS["lin"]], up[" (+1)", 11.0]}]]}, PlotRange -> swRange, ImageSize -> swSize];

swG1c = Graphics[{
  ghostSeg[{1.2, 10.0}, {4.8, 10.0}, True], fermSeg[{4.8, 10.0}, {8.0, 10.0}, False],
  fermArc[{11.4, 10.0}, 3.4, 3.0, 0, Pi], wavyArc[{11.4, 10.0}, 3.4, 3.0, Pi, 2 Pi, 6, 0.32],
  fermSeg[{14.8, 10.0}, {18.8, 10.0}, False],
  opVertex[{1.2, 10.0}, 0.54, opcol], insDisk[{4.8, 10.0}, 0.44, cutc], xiStub[{4.8, 10.0}, {0, 1}, 2.50, 0.44],
  {Black, Disk[{8.0, 10.0}, 0.31], Disk[{14.8, 10.0}, 0.31]},
  swTag["(G1c)"], Text[dmucA, {1.0, 7.4}], Text[Style[Slc, FontColor -> cutc], {5.2, 8.0}], Text[lamSB, {20.2, 10.0}],
  swBot[Row[{Superscript[Subscript[calG, rmS["1"]], rmS["lin"]], up[" (\[Minus]1)", 11.0]}]]}, PlotRange -> swRange, ImageSize -> swSize];

(* Row 3: G2a, G2b, G3a, G3b *)
swG2a = Graphics[{
  ghostArc[{8.2, 10.0}, 3.6, 3.1, Pi, 0, True], wavyArc[{8.2, 10.0}, 3.6, 3.1, Pi, 2 Pi, 6, 0.32],
  ghostSeg[{11.8, 10.0}, {15.2, 10.0}, True], fermSeg[{15.2, 10.0}, {18.8, 10.0}, False],
  opVertex[{4.6, 10.0}, 0.56, opcol], {Black, Disk[{11.8, 10.0}, 0.31]},
  insDisk[{15.2, 10.0}, 0.44, cutc], xiStub[{15.2, 10.0}, {0, 1}, 2.50, 0.44],
  swTag["(G2a)"], Text[Row[{up["["], Vmu, up[","], cgh, up["]"]}], {3.4, 7.2}], Text[Style[Slc, FontColor -> cutc], {15.2, 8.0}], Text[lamSB, {20.2, 10.0}],
  swBot[Row[{Superscript[Subscript[calG, rmS["1"]], rmS["quad"]], up[" (\[Minus]1/2)", 11.0]}]]}, PlotRange -> swRange, ImageSize -> swSize];

swG2b = Graphics[{
  ghostArc[{9.4, 10.0}, 4.0, 3.2, Pi, Pi/2, True], fermArc[{9.4, 10.0}, 4.0, 3.2, 0, Pi/2],
  wavyArc[{9.4, 10.0}, 4.0, 3.2, Pi, 2 Pi, 6, 0.32],
  fermSeg[{13.4, 10.0}, {18.6, 10.0}, False],
  opVertex[{5.4, 10.0}, 0.56, opcol], {Black, Disk[{13.4, 10.0}, 0.31]},
  insDisk[{9.4, 13.2}, 0.44, cutc], xiStub[{9.4, 13.2}, {0, 1}, 1.95, 0.44],
  swTag["(G2b)"], Text[Row[{up["["], Vmu, up[","], cgh, up["]"]}], {4.0, 7.2}], Text[Style[Slc, FontColor -> cutc], {9.4, 11.4}], Text[lamSB, {20.1, 10.0}],
  swBot[Row[{Superscript[Subscript[calG, rmS["1"]], rmS["quad"]], up[" (\[Minus]2)", 11.0]}]]}, PlotRange -> swRange, ImageSize -> swSize];

swG3a = Graphics[{
  wavySeg[{1.6, 10.0}, {6.4, 10.0}, 4, 0.38],
  ghostArc[{10.4, 10.0}, 4.0, 3.2, Pi, 0, True],
  ghostArc[{10.4, 10.0}, 4.0, 3.2, Pi, 3 Pi/2, True], fermArc[{10.4, 10.0}, 4.0, 3.2, 3 Pi/2, 2 Pi],
  {Black, Disk[{6.4, 10.0}, 0.31]}, opVertex[{14.4, 10.0}, 0.56, opcol],
  insDisk[{10.4, 6.8}, 0.44, cutc], xiStub[{10.4, 6.8}, {-0.82, -0.57}, 2.05, 0.44],
  swTag["(G3a)"], Text[VmuA, {0.2, 10.0}], Text[Style[Slc, FontColor -> cutc], {10.4, 8.5}],
  Text[Row[{up["["], cgh, up[","], lamSB, up["]"]}], {17.9, 10.0}],
  Text[Row[{Subscript[calG, rmS["2"]], up[" (\[Minus]1/2)", 11.0]}], {12.4, 3.5}]}, PlotRange -> swRange, ImageSize -> swSize];

swG3b = Graphics[{
  wavySeg[{1.6, 10.0}, {6.4, 10.0}, 4, 0.38],
  fermArc[{10.4, 10.0}, 4.0, 3.2, 0, Pi],
  fermArc[{10.4, 10.0}, 4.0, 3.2, Pi, 3 Pi/2], ghostArc[{10.4, 10.0}, 4.0, 3.2, 3 Pi/2, 2 Pi, True],
  {Black, Disk[{6.4, 10.0}, 0.31]}, opVertex[{14.4, 10.0}, 0.56, opcol],
  insDisk[{10.4, 6.8}, 0.44, cutc], xiStub[{10.4, 6.8}, {-0.82, -0.57}, 2.05, 0.44],
  swTag["(G3b)"], Text[VmuA, {0.2, 10.0}], Text[Style[Slc, FontColor -> cutc], {10.4, 8.5}],
  Text[Row[{up["["], cgh, up[","], lamSB, up["]"]}], {17.9, 10.0}],
  Text[Row[{Subscript[calG, rmS["2"]], up[" (+1)", 11.0]}], {12.4, 3.5}]}, PlotRange -> swRange, ImageSize -> swSize];

(* Row 4: R1 (Delta_0 delta^(d) BV cut bubble) and R2 (delta S_recover susy) *)
swR1 = Graphics[{
  fermSeg[{1.4, 10.0}, {4.6, 10.0}, False], cutEdge[{4.6, 10.0}, {8.2, 10.0}],
  {Black, AbsoluteThickness[1.32], Circle[{11.5, 10.0}, {3.3, 3.0}]},
  wavySeg[{14.8, 10.0}, {18.6, 10.0}, 4, 0.36],
  {Black, Disk[{4.6, 10.0}, 0.30], Disk[{8.2, 10.0}, 0.30], Disk[{14.8, 10.0}, 0.30]},
  xiStub[{4.6, 10.0}, {0, 1}, 2.55, 0.30],
  swTag["(R1)"], Text[lamS, {0.1, 10.0}], Text[Vmu, {20.1, 10.0}],
  Text[Style[Subscript[up["\[CapitalDelta]", 12.0], rmS["0"]], FontColor -> cutc], {6.6, 11.9}],
  swBot[Style[Row[{up["\[LeftAngleBracket]", 11.8], Vmu, lamS, Subscript[up["\[CapitalDelta]", 11.8], rmS["0"]], up["\[RightAngleBracket]", 11.8]}], FontColor -> cutc]]}, PlotRange -> swRange, ImageSize -> swSize];

swR2 = Graphics[{
  wavySeg[{2.2, 10.0}, {10.0, 10.0}, 5, 0.40], fermSeg[{10.0, 10.0}, {17.8, 10.0}, False],
  opVertex[{2.2, 10.0}, 0.56, opcol], opVertex[{10.0, 10.0}, 0.60, ctcol],
  xiStub[{2.2, 10.0}, {0, 1}, 2.40, 0.56],
  swTag["(R2)"], Text[Row[{lab["s", 12.6], up["\[CapitalPhi]", 12.4]}], {2.2, 7.4}],
  Text[Style[Row[{up["\[Delta]", 12.2], Subscript[lab["S", 12.2], rmS["susy"]]}], FontColor -> ctcol], {10.0, 12.4}],
  Text[lamS, {19.5, 10.0}],
  swBot[Style[Row[{lab["a", 12.0], up[" \[Minus] ", 12.0], lab["b", 12.0], up[" = ", 12.0], Superscript[lab["g", 12.0], rmS["2"]], Subscript[lab["C", 12.0], rmS["2"]], up["/(24", 12.0], Superscript[up["\[Pi]", 12.0], rmS["2"]], up[")", 12.0]}], FontColor -> ctcol]]}, PlotRange -> swRange, ImageSize -> swSize];

swBlank = Graphics[{}, PlotRange -> swRange, ImageSize -> swSize];
gridSUSY12 = GraphicsGrid[
  {{swT1, swT2a, swT2b, swT2c},
   {swT3, swG1a, swG1b, swG1c},
   {swG2a, swG2b, swG3a, swG3b},
   {swBlank, swR1, swR2, swBlank}},
  Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_sym_susy_ward_12.pdf"}], gridSUSY12];
Export[FileNameJoin[{here, "preview_sym_susy_ward_12.png"}], gridSUSY12, ImageResolution -> 160, Background -> White];

(* ==========================================================================
   6. fig_bmhv_composite.pdf: 8-panel pure-(c, fhat) BMHV diagram atlas
      across g^2, g^3, g^4 with explicit Dirac-delta BV cuts & xi external legs
   ========================================================================== *)
compRange = {{0.8, 23.2}, {2.3, 17.4}};
compSz = 280;
hbarU  = lab[FromCharacterCode[16^^210F], 11.4];
nablaU = up[FromCharacterCode[16^^2207], 11.4];
SdObrc = Row[{up["{", 10.8], Subscript[lab["S", 11.0], lab["d", 8.8]], up[",", 10.6], calO, Subscript[up["}", 10.8], lab["d", 8.8]]}];
EcutLbl = Style[SdObrc, FontColor -> cutc];
VpD    = Subsuperscript[lab["V", 12.4], up["+", 9.2], lab["D", 9.4]];
VpE    = Subsuperscript[lab["V", 12.4], up["+", 9.2], lab["E", 9.4]];
cD     = Superscript[cgh, lab["D", 9.6]];

(* (a1) Two-gaugino triangle gg-gg on fhat_A fhat_B -> lbar^C V_+^D (1/3 of class) *)
cA1 = Graphics[{
  cutEdge[O0c, I1c], wavySeg[O0c, I2c, 4, 0.34], fermSeg[I1c, I2c, False],
  wavySeg[I1c, {19.6, 15.0}, 4, 0.34], fermSeg[I2c, {19.6, 5.0}, False],
  opVertex[O0c, 0.60, opcol], xiStub[O0c, {-0.55, 0.84}, 2.35, 0.60],
  {Black, Disk[I1c, 0.32], Disk[I2c, 0.32]},
  Text[up[Style["(a1)", Bold, FontSize -> 13.4]], {2.6, 15.8}],
  Text[Row[{fhat, fhat}], O0c - {2.5, -0.1}],
  Text[EcutLbl, {9.2, 13.8}],
  Text[VpD, {21.2, 15.1}], Text[lbarC, {21.2, 4.9}],
  Text[up["gg-gg  (1/3)", 11.0], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

(* (a2) Three-gluon triangle gg-3g + 3g-gg on fhat_A fhat_B -> lbar^C V_+^D (2/3 of class + EOM) *)
cA2 = Graphics[{
  cutEdge[O0c, I1c], wavySeg[O0c, I2c, 4, 0.34], wavySeg[I1c, I2c, 4, 0.34],
  fermSeg[I1c, {19.6, 15.0}, False], wavySeg[I2c, {19.6, 5.0}, 4, 0.34],
  opVertex[O0c, 0.60, opcol], xiStub[O0c, {-0.55, 0.84}, 2.35, 0.60],
  {Black, Disk[I1c, 0.32], Disk[I2c, 0.32]},
  Text[up[Style["(a2)", Bold, FontSize -> 13.4]], {2.6, 15.8}],
  Text[Row[{fhat, fhat}], O0c - {2.5, -0.1}],
  Text[EcutLbl, {9.2, 13.8}],
  Text[lbarC, {21.2, 15.1}], Text[VpD, {21.2, 4.9}],
  Text[up["gg-3g  (2/3 + EOM)", 11.0], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

(* (a3) O(xi^1) ghost-gaugino triangle gg-gh on c^A fhat_B -> lbar^C c^D (1/2 of class) *)
cA3 = Graphics[{
  cutEdge[O0c, I1c], ghostSeg[O0c, I2c, True], wavySeg[I1c, I2c, 4, 0.34],
  fermSeg[I1c, {19.6, 15.0}, False], ghostSeg[I2c, {19.6, 5.0}, True],
  opVertex[O0c, 0.60, opcol], xiStub[O0c, {-0.55, 0.84}, 2.35, 0.60],
  {Black, Disk[I1c, 0.32], Disk[I2c, 0.32]},
  Text[up[Style["(a3)", Bold, FontSize -> 13.4]], {2.6, 15.8}],
  Text[Row[{cA, fhat}], O0c - {2.3, -0.1}],
  Text[EcutLbl, {9.2, 13.8}],
  Text[lbarC, {21.2, 15.1}], Text[cD, {21.2, 4.9}],
  Text[Row[{calO, up["(", 11.0], lab["\[Xi]", 11.0], up[")  gg-gh  (1/2)", 11.0]}], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

(* (a4) O(xi^2) S_{lambda c'} box mix-gg-gg on c^A fhat_B -> lbar^C lbar^E (+1/2 of class; TWO xi legs!) *)
B0c = {6.0, 10.2}; B1c = {11.3, 14.5}; B2c = {15.4, 10.2}; B3c = {11.3, 5.9};
cA4 = Graphics[{
  cutEdge[B0c, B1c], wavySeg[B1c, B2c, 5, 0.33], fermSeg[B2c, B3c, False], ghostSeg[B0c, B3c, True],
  fermSeg[B1c, {19.6, 15.3}, False], fermSeg[B2c, {20.0, 10.2}, False],
  opVertex[B0c, 0.60, opcol], xiStub[B0c, {-0.58, 0.82}, 2.25, 0.60],
  {Black, Disk[B1c, 0.32], Disk[B2c, 0.32]},
  insDisk[B3c, 0.44, cutc], xiStub[B3c, {0.86, -0.51}, 1.85, 0.44],
  Text[up[Style["(a4)", Bold, FontSize -> 13.4]], {2.6, 15.8}],
  Text[Row[{cA, fhat}], B0c - {2.2, -0.1}],
  Text[EcutLbl, {7.9, 14.0}],
  Text[Style[Slc, FontColor -> cutc], B3c + {-1.95, -0.55}],
  Text[lbarC, {21.2, 15.4}], Text[lbarE, {21.4, 10.2}],
  Text[Row[{calO, up["(", 11.0], Superscript[lab["\[Xi]", 11.0], rmS["2"]], up[")  ", 11.0], Slc, up["  (1/2)", 11.0]}], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

(* (b1) Single-letter hat-gluon bubble Ef_nl + [gg] on fhat_B -> nabla_+ lbar (+ g^3 dressing) *)
cB1 = Graphics[{
  wavyArc[{10.6, 10.2}, 3.6, 2.9, 0, Pi, 6, 0.32],
  cutEdge[{7.0, 10.2}, {10.6, 7.3}], fermSeg[{10.6, 7.3}, {14.2, 10.2}, False],
  fermSeg[{14.2, 10.2}, {19.4, 10.2}, False],
  opVertex[{7.0, 10.2}, 0.60, opcol], xiStub[{7.0, 10.2}, {-0.55, 0.84}, 2.35, 0.60],
  {Black, Disk[{14.2, 10.2}, 0.32]},
  Text[up[Style["(b1)", Bold, FontSize -> 13.4]], {2.6, 15.8}],
  Text[fhat, {4.7, 10.1}],
  Text[Overscript[lab["V", 11.4], up["^", 8.2]], {10.6, 14.3}],
  Text[lbarC, {21.0, 10.2}],
  Text[up["hat bubble (1-site EOM)", 10.8], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

(* (b2) Order-g^3 box on c^A fhat_B -> V_+^E lbar^C c^D (dresses nabla_+ lbar) *)
cB2 = Graphics[{
  cutEdge[B0c, B1c], fermSeg[B1c, B2c, False], wavySeg[B2c, B3c, 4, 0.32], ghostSeg[B0c, B3c, True],
  wavySeg[B1c, {19.6, 15.3}, 4, 0.32], fermSeg[B2c, {20.0, 10.2}, False], ghostSeg[B3c, {19.6, 5.1}, True],
  opVertex[B0c, 0.60, opcol], xiStub[B0c, {-0.58, 0.82}, 2.25, 0.60],
  {Black, Disk[B1c, 0.32], Disk[B2c, 0.32], Disk[B3c, 0.32]},
  Text[up[Style["(b2)", Bold, FontSize -> 13.4]], {2.6, 15.8}],
  Text[Row[{cA, fhat}], B0c - {2.2, -0.1}],
  Text[VpE, {21.2, 15.4}], Text[lbarC, {21.4, 10.2}], Text[cD, {21.1, 5.0}],
  Text[Row[{Superscript[lab["g", 11.0], rmS["3"]], up[" box on ", 10.8], cA, fhat}], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

(* (b3) Order-g^3 box & nonlinear triangles on kappa^{AB} fhat_A fhat_B -> V_+ V_+ lbar *)
cB3 = Graphics[{
  cutEdge[B0c, B1c], wavySeg[B1c, B2c, 4, 0.32], wavySeg[B2c, B3c, 4, 0.32], wavySeg[B0c, B3c, 4, 0.32],
  fermSeg[B1c, {19.6, 15.3}, False], wavySeg[B2c, {20.0, 10.2}, 4, 0.32], wavySeg[B3c, {19.6, 5.1}, 4, 0.32],
  opVertex[B0c, 0.60, opcol], xiStub[B0c, {-0.58, 0.82}, 2.25, 0.60],
  {Black, Disk[B1c, 0.32], Disk[B2c, 0.32], Disk[B3c, 0.32]},
  Text[up[Style["(b3)", Bold, FontSize -> 13.4]], {2.6, 15.8}],
  Text[Row[{fhat, fhat}], B0c - {2.4, -0.1}],
  Text[lbarE, {21.2, 15.4}], Text[VpD, {21.4, 10.2}], Text[VpE, {21.2, 5.0}],
  Text[Row[{Superscript[lab["g", 11.0], rmS["3"]], up[" covariantization", 10.8]}], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

(* (b4) Order-g^4 pentagon / nonlinear box on kappa^{AB} fhat_A fhat_B -> V_+^3 lbar (-3/8 closure) *)
P0c = {5.8, 10.2}; P1c = {10.2, 14.8}; P2c = {15.2, 13.2}; P3c = {15.2, 7.2}; P4c = {10.2, 5.6};
cB4 = Graphics[{
  cutEdge[P0c, P1c], wavySeg[P1c, P2c, 3, 0.30], wavySeg[P2c, P3c, 4, 0.30],
  wavySeg[P3c, P4c, 3, 0.30], wavySeg[P0c, P4c, 3, 0.30],
  fermSeg[P1c, {19.4, 15.8}, False], wavySeg[P2c, {19.8, 13.2}, 3, 0.30],
  wavySeg[P3c, {19.8, 7.2}, 3, 0.30], wavySeg[P4c, {19.4, 4.6}, 3, 0.30],
  opVertex[P0c, 0.60, opcol], xiStub[P0c, {-0.58, 0.82}, 2.25, 0.60],
  {Black, Disk[P1c, 0.30], Disk[P2c, 0.30], Disk[P3c, 0.30], Disk[P4c, 0.30]},
  Text[up[Style["(b4)", Bold, FontSize -> 13.4]], {2.6, 15.8}],
  Text[Row[{fhat, fhat}], P0c - {2.4, -0.1}],
  Text[lbarE, {21.0, 15.8}], Text[VpD, {21.3, 13.2}], Text[VpE, {21.3, 7.2}], Text[Subscript[lab["V", 12.0], up["+", 9.0]], {21.0, 4.6}],
  Text[Row[{Superscript[lab["g", 11.0], rmS["4"]], up[" closure (\[Minus]3/8)", 10.8]}], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

gridComp8 = GraphicsGrid[{{cA1, cA2, cA3, cA4}, {cB1, cB2, cB3, cB4}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_bmhv_composite.pdf"}], gridComp8];
Export[FileNameJoin[{here, "preview_bmhv_composite.png"}], gridComp8, ImageResolution -> 170, Background -> White];

(* ==========================================================================
   6b. fig_bmhv_gaugino_equiv.pdf: 4-panel non-abelian gaugino-ghost equivalence
       s_1(fhat_A lbar_bdot^B) == -1/2 s_1(fhat_A (nabla_{+bdot} c)^B) mod im s_0
   ========================================================================== *)
eqP1 = Graphics[{
  cutEdge[O0c, I1c], fermSeg[O0c, I2c, False], wavySeg[I1c, I2c, 4, 0.34],
  fermSeg[I1c, {19.6, 15.0}, False], fermSeg[I2c, {19.6, 5.0}, False],
  opVertex[O0c, 0.60, opcol], xiStub[O0c, {-0.55, 0.84}, 2.35, 0.60],
  {Black, Disk[I1c, 0.32], Disk[I2c, 0.32]},
  Text[up[Style["(a)", Bold, FontSize -> 13.6]], {2.6, 15.8}],
  Text[Row[{fhat, lbar}], O0c - {2.3, -0.1}],
  Text[EcutLbl, {9.2, 13.8}],
  Text[lbarC, {21.2, 15.1}], Text[lbarE, {21.2, 4.9}],
  Text[Row[{SdObrc, up["  gg-gg", 11.0]}], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

eqP2 = Graphics[{
  fermSeg[O0c, {10.6, 14.0}, False], cutEdge[{10.6, 14.0}, {14.6, 14.0}],
  wavySeg[O0c, I2c, 4, 0.34], fermSeg[I2c, {14.6, 14.0}, False],
  fermSeg[{14.6, 14.0}, {19.6, 15.0}, False], fermSeg[I2c, {19.6, 5.0}, False],
  opVertex[O0c, 0.60, opcol],
  {Black, Disk[{10.6, 14.0}, 0.30], Disk[{14.6, 14.0}, 0.32], Disk[I2c, 0.32]},
  xiStub[{10.6, 14.0}, {-0.35, 0.94}, 2.10, 0.30],
  Text[up[Style["(b)", Bold, FontSize -> 13.6]], {2.6, 15.8}],
  Text[Row[{fhat, lbar}], O0c - {2.3, -0.1}],
  Text[Style[Subscript[up["\[CapitalDelta]", 11.8], rmS["0"]], FontColor -> cutc], {13.2, 15.6}],
  Text[lbarC, {21.2, 15.1}], Text[lbarE, {21.2, 4.9}],
  Text[Row[{up["\[Minus]", 11.2], Subscript[up["\[CapitalDelta]", 11.2], rmS["0"]], up[" ", 11.0], calO, up["/", 11.2], hbarU, up["  QME cut", 11.0]}], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

eqP3 = Graphics[{
  wavyArc[{10.4, 10.2}, 3.6, 3.0, 0, Pi, 6, 0.32], fermArc[{10.4, 10.2}, 3.6, 3.0, Pi, 2 Pi],
  fermSeg[{14.0, 10.2}, {19.2, 10.2}, False],
  opVertex[{6.8, 10.2}, 0.60, opcol], {Black, Disk[{14.0, 10.2}, 0.32]},
  Text[up[Style["(c)", Bold, FontSize -> 13.6]], {2.6, 15.8}],
  Text[Row[{fhat, lbar}], {4.4, 10.2}], Text[lbarC, {20.8, 10.2}],
  Text[Row[{calO, up["(", 10.8], Superscript[lab["\[Xi]", 10.8], rmS["0"]], up[")  1/\[CurlyEpsilon] EOM bubble", 10.8]}], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

eqP4 = Graphics[{
  cutEdge[B0c, B1c], wavySeg[B1c, B2c, 4, 0.32], fermSeg[B2c, B3c, False], fermSeg[B0c, B3c, False],
  fermSeg[B1c, {19.6, 15.3}, False], wavySeg[B2c, {20.0, 10.2}, 4, 0.32], fermSeg[B3c, {19.6, 5.1}, False],
  opVertex[B0c, 0.60, opcol], xiStub[B0c, {-0.58, 0.82}, 2.25, 0.60],
  {Black, Disk[B1c, 0.32], Disk[B2c, 0.32], Disk[B3c, 0.32]},
  Text[up[Style["(d)", Bold, FontSize -> 13.6]], {2.6, 15.8}],
  Text[Row[{fhat, lbar}], B0c - {2.3, -0.1}],
  Text[lbarC, {21.2, 15.4}], Text[VpE, {21.4, 10.2}], Text[lbarE, {21.2, 5.0}],
  Text[Row[{Superscript[lab["g", 11.0], rmS["3"]], up[" ", 10.8], Subscript[nablaU, up["+", 8.8]], cgh, up[" dressing", 10.8]}], {12.2, 3.2}]
}, PlotRange -> compRange, ImageSize -> compSz];

rowGauginoEquiv = GraphicsGrid[{{eqP1, eqP2, eqP3, eqP4}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_bmhv_gaugino_equiv.pdf"}], rowGauginoEquiv];
Export[FileNameJoin[{here, "preview_bmhv_gaugino_equiv.png"}], rowGauginoEquiv, ImageResolution -> 170, Background -> White];

(* ==========================================================================
   7. fig_wick_cut.pdf: 6-panel Wick expansion & (Q_BV - hbar Delta_L) intertwining (a)-(f)
   ========================================================================== *)
wickRange = {{-0.8, 21.0}, {2.8, 16.6}};
wSize = 355;
cohCol = RGBColor[0.08, 0.48, 0.34];
effFill = RGBColor[0.91, 0.94, 0.99];
uvFill  = RGBColor[0.99, 0.90, 0.90];

effDisk[pos_, r_, lbl_] := {
  {EdgeForm[{ctcol, AbsoluteThickness[1.38]}], effFill, Disk[pos, r]},
  Text[lbl, pos]
};
uvDisk[pos_, r_, lbl_] := {
  {EdgeForm[{cutc, AbsoluteThickness[1.42]}], uvFill, Disk[pos, r]},
  Text[lbl, pos]
};
rgBarEdge[p1_, p2_, col_] := Module[{u = Normalize[p2 - p1], n, mid = (p1 + p2)/2},
  n = {-u[[2]], u[[1]]};
  {
    wavySeg[p1, p2, 5, 0.36],
    {col, CapForm["Round"], AbsoluteThickness[2.1],
     Line[{mid - 0.20 u - 0.62 n, mid - 0.20 u + 0.62 n}],
     Line[{mid + 0.20 u - 0.62 n, mid + 0.20 u + 0.62 n}]}
  }
];

pW1 = Graphics[{
  fermSeg[{2.2, 13.6}, {6.4, 10.0}, True], fermSeg[{6.4, 10.0}, {2.2, 6.4}, True],
  wavySeg[{6.4, 10.0}, {13.6, 10.0}, 5, 0.40],
  fermSeg[{17.8, 6.4}, {13.6, 10.0}, True], fermSeg[{13.6, 10.0}, {17.8, 13.6}, True],
  {Black, Disk[{6.4, 10.0}, 0.33], Disk[{13.6, 10.0}, 0.33]},
  Text[up[Style["(a)", Bold, FontSize -> 14.2]], {0.9, 15.2}],
  Text[lab["P(\[CurlyEpsilon], L)", 11.8], {10.0, 12.2}],
  Text[up[Row[{Superscript[lab["\[HBar]", 12.0], rmS["0"]], " tree"}], 11.8], {10.0, 4.1}]
}, PlotRange -> wickRange, ImageSize -> wSize];

pW2 = Graphics[{paintFA[Take[insBubF2, 1]],
  Text[up[Style["(b)", Bold, FontSize -> 14.2]], {0.9, 15.2}],
  Text[up[Row[{Superscript[lab["\[HBar]", 12.0], rmS["1"]], " bubble"}], 11.8], {10.0, 4.1}]
}, PlotRange -> wickRange, ImageSize -> wSize];

pW3 = Graphics[{
  fermSeg[{6.6, 10.0}, {13.4, 13.8}, True], wavySeg[{13.4, 13.8}, {13.4, 6.2}, 5, 0.35],
  fermSeg[{13.4, 6.2}, {6.6, 10.0}, True], ghostSeg[{2.4, 12.2}, {6.6, 10.0}, True],
  {ctcol, AbsoluteDashing[{4.5, 3.0}], AbsoluteThickness[1.32], Line[{{2.4, 7.8}, {6.6, 10.0}}]},
  wavySeg[{13.4, 13.8}, {18.2, 15.2}, 3, 0.35], wavySeg[{13.4, 6.2}, {18.2, 4.8}, 3, 0.35],
  {Black, Disk[{6.6, 10.0}, 0.33], Disk[{13.4, 13.8}, 0.33], Disk[{13.4, 6.2}, 0.33]},
  Text[up[Style["(c)", Bold, FontSize -> 14.2]], {0.9, 15.2}], Text[phidd, {1.1, 7.4}],
  Text[up[Row[{phidd, " triangle"}], 11.8], {10.2, 4.1}]
}, PlotRange -> wickRange, ImageSize -> wSize];

pW4 = Graphics[{
  ghostSeg[{2.0, 10.0}, {6.5, 10.0}, True], wavySeg[{13.5, 10.0}, {18.2, 10.0}, 4, 0.38],
  {Black, AbsoluteThickness[1.32], Circle[{10.0, 9.7}, {3.5, 2.8}, {Pi, 2 Pi}]},
  cutEdge[{6.5, 10.0}, {13.5, 10.0}], {Black, Disk[{6.5, 10.0}, 0.33], Disk[{13.5, 10.0}, 0.33]},
  Text[up[Style["(d)", Bold, FontSize -> 14.2]], {0.9, 15.2}],
  Text[Style[Row[{Subscript[lab["K", 12.0], lab["\[CurlyEpsilon]", 10.0]], up[" \[Minus] ", 11.8], Subscript[lab["K", 12.0], lab["L", 10.0]]}], FontColor -> cutc], {10.0, 12.3}],
  Text[up[Row[{Subscript[lab["Q", 12.0], rmS["BV"]], " internal cut"}], 11.8], {10.0, 4.1}]
}, PlotRange -> wickRange, ImageSize -> wSize];

pW5 = Graphics[{
  (* Left mini-motif: bridge {S_L, S_L}_L; Right mini-motif: loop -hbar Delta_L S_L *)
  fermSeg[{1.2, 12.4}, {4.0, 10.0}, False], wavySeg[{1.2, 7.6}, {4.0, 10.0}, 2, 0.30],
  {ctcol, AbsoluteThickness[1.8], AbsoluteDashing[{3.5, 2.2}], Line[{{4.0, 10.0}, {8.8, 10.0}}]},
  fermSeg[{8.8, 10.0}, {11.2, 12.4}, False], wavySeg[{8.8, 10.0}, {11.2, 7.6}, 2, 0.30],
  effDisk[{4.0, 10.0}, 1.05, Subscript[lab["S", 11.4], lab["L", 9.2]]],
  effDisk[{8.8, 10.0}, 1.05, Subscript[lab["S", 11.4], lab["L", 9.2]]],
  Text[Style[Subscript[lab["K", 11.4], lab["L", 9.2]], FontColor -> ctcol], {6.4, 11.5}],
  (* Loop Delta_L motif on right *)
  {ctcol, AbsoluteThickness[1.8], AbsoluteDashing[{3.5, 2.2}], Circle[{16.4, 11.7}, {2.0, 1.9}, {-0.25 Pi, 1.25 Pi}]},
  fermSeg[{14.0, 7.2}, {16.4, 9.6}, False], wavySeg[{16.4, 9.6}, {18.8, 7.2}, 2, 0.30],
  effDisk[{16.4, 9.6}, 1.08, Subscript[lab["S", 11.4], lab["L", 9.2]]],
  Text[Style[Row[{up["\[Minus]", 11.2], lab["\[HBar]", 11.2], Subscript[up["\[CapitalDelta]", 11.4], lab["L", 9.2]]}], FontColor -> ctcol], {16.4, 14.6}],
  Text[up[Style["(e)", Bold, FontSize -> 14.2]], {0.9, 15.2}],
  Text[Style[Row[{up["\[Minus]", 11.4], Subscript[lab["K", 11.6], lab["L", 9.4]], up[" cuts cancel ", 11.4], up["{", 11.4], Subscript[lab["S", 11.4], lab["L", 9.2]], up[",", 11.4], Subscript[lab["S", 11.4], lab["L", 9.2]], Subscript[up["}", 11.4], lab["L", 9.2]], up[" \[Minus] ", 11.4], lab["\[HBar]", 11.4], Subscript[up["\[CapitalDelta]", 11.4], lab["L", 9.2]], Subscript[lab["S", 11.4], lab["L", 9.2]]}], FontColor -> ctcol], {10.1, 4.1}]
}, PlotRange -> wickRange, ImageSize -> wSize];

pW6 = Graphics[{
  fermSeg[{2.0, 13.4}, {6.8, 10.0}, True],
  {ctcol, AbsoluteDashing[{4.5, 3.0}], AbsoluteThickness[1.32], Line[{{2.0, 6.6}, {6.8, 10.0}}]},
  wavyArc[{10.7, 10.0}, 3.9, 2.9, 0, Pi, 6, 0.32],
  fermArc[{10.7, 10.0}, 3.9, 2.9, Pi, 2 Pi],
  wavySeg[{14.6, 10.0}, {19.0, 10.0}, 4, 0.36],
  {Black, Disk[{14.6, 10.0}, 0.33]},
  uvDisk[{6.8, 10.0}, 1.22, Style[Subscript[up["\[CapitalDelta]", 12.0], lab["\[CurlyEpsilon]", 9.6]], FontColor -> cutc]],
  Text[up[Style["(f)", Bold, FontSize -> 14.2]], {0.9, 15.2}],
  Text[lab["P(\[CurlyEpsilon], L)", 11.4], {10.8, 14.2}],
  Text[Style[Row[{Superscript[up["e", 11.4], Row[{lab["\[HBar]", 9.8], Subscript[up["\[PartialD]", 9.8], lab["P", 8.6]]}]], up["(", 11.4], Subscript[lab["Q", 11.4], rmS["BV"]], Superscript[lab["S", 11.4], lab["B", 9.2]], up[" + 1/2 {", 11.4], Superscript[lab["S", 11.4], lab["B", 9.2]], up[",", 11.4], Superscript[lab["S", 11.4], lab["B", 9.2]], Subscript[up["}", 11.4], lab["\[CurlyEpsilon]", 9.2]], up[" \[Minus] ", 11.4], lab["\[HBar]", 11.4], Subscript[up["\[CapitalDelta]", 11.4], lab["\[CurlyEpsilon]", 9.2]], Superscript[lab["S", 11.4], lab["B", 9.2]], up[")", 11.4]}], FontColor -> cutc], {10.1, 4.1}]
}, PlotRange -> wickRange, ImageSize -> wSize];

gridWick = GraphicsGrid[{{pW1, pW2, pW3}, {pW4, pW5, pW6}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_wick_cut.pdf"}], gridWick];
Export[FileNameJoin[{here, "preview_wick_cut.png"}], gridWick, ImageResolution -> 165, Background -> White];

(* ==========================================================================
   7b. fig_bv_contraction.pdf: Explicit 3-panel Hodge-BV decomposition,
       Gaussian fiber integration at Phi = Phi_0, and s_hat O = 0 slice invariance
   ========================================================================== *)
bvcRange = {{0.0, 24.0}, {1.3, 17.6}};
bvcSz = 405;
shatSym = Overscript[lab["s", 11.8], up["^", 8.6]];
Phi0Sym = Subscript[up["\[CapitalPhi]", 11.6], up["0", 8.8]];
PhiflSym = Subscript[up["\[CapitalPhi]", 11.6], rmS["fl"]];
calLz   = Subscript[up[FromCharacterCode[16^^2112], 12.2], up[">0", 8.8]];
calLzp  = Subsuperscript[up[FromCharacterCode[16^^2112], 12.2], up[">0", 8.8], up["\[Prime]", 9.6]];

pBVC1 = Graphics[{
  (* Ambient graded space E *)
  {EdgeForm[{GrayLevel[0.62], AbsoluteThickness[1.05], AbsoluteDashing[{4, 3}]}], GrayLevel[0.988],
   Rectangle[{0.6, 3.55}, {23.4, 16.5}, RoundingRadius -> 1.8]},
  Text[calE, {22.2, 15.35}],
  (* Dashed ker Q_BV envelope enclosing im Q_BV (+) ker H *)
  {EdgeForm[{cohCol, AbsoluteThickness[1.05], AbsoluteDashing[{3.2, 2.4}]}], Opacity[0.0],
   Rectangle[{1.25, 6.75}, {15.10, 13.85}, RoundingRadius -> 1.35]},
  Text[Style[Row[{up["ker ", 10.6], Subscript[lab["Q", 10.8], rmS["BV"]]}], FontColor -> cohCol], {4.2, 14.55}],
  (* Block 1: im Q_BV *)
  {EdgeForm[{cutc, AbsoluteThickness[1.3]}], RGBColor[0.99, 0.92, 0.92],
   Rectangle[{1.65, 7.15}, {7.75, 13.2}, RoundingRadius -> 1.15]},
  Text[Style[Row[{up["im ", 11.4], Subscript[lab["Q", 11.6], rmS["BV"]]}], FontColor -> cutc], {4.7, 11.45}],
  Text[Style[up["pure gauge", 9.5], FontColor -> cutc], {4.7, 9.8}],
  Text[Style[up["& free EOM", 9.5], FontColor -> cutc], {4.7, 8.4}],
  Text[up[FromCharacterCode[16^^2295], 11.8], {8.55, 10.18}],
  (* Block 2: ker H ~= H^*(Q_BV) *)
  {EdgeForm[{cohCol, AbsoluteThickness[1.55]}], RGBColor[0.90, 0.98, 0.94],
   Rectangle[{9.35, 7.15}, {14.70, 13.2}, RoundingRadius -> 1.15]},
  Text[Style[Row[{up["ker ", 11.0], lab["H", 11.2]}], FontColor -> cohCol], {12.02, 11.75}],
  Text[Style[Row[{up["on-shell ", 9.3], Phi0Sym}], FontColor -> cohCol], {12.02, 10.05}],
  Text[Style[Row[{Subscript[lab["Q", 9.4], rmS["BV"]], up[" = ", 9.2], lab["h", 9.4], up[" = 0", 9.2]}], FontColor -> cohCol], {12.02, 8.4}],
  Text[up[FromCharacterCode[16^^2295], 11.8], {15.72, 10.18}],
  (* Block 3: L_{>0} = im Q^GF *)
  {EdgeForm[{ctcol, AbsoluteThickness[1.3]}], effFill,
   Rectangle[{16.35, 7.15}, {22.65, 13.2}, RoundingRadius -> 1.15]},
  Text[Style[Row[{calLz, up[" = im ", 10.6], Superscript[lab["Q", 10.8], rmS["GF"]]}], FontColor -> ctcol], {19.5, 11.45}],
  Text[Style[up["gauge slice", 9.5], FontColor -> ctcol], {19.5, 9.8}],
  Text[Style[Row[{up["fluct. ", 9.3], PhiflSym}], FontColor -> ctcol], {19.5, 8.4}],
  (* Mutual-inverse arrows Q_BV (top: im Q^GF -> im Q_BV) and h (bottom: im Q_BV -> im Q^GF) *)
  {cutc, AbsoluteThickness[1.45], Arrowheads[0.032],
   Arrow[BezierCurve[{{19.2, 13.35}, {12.1, 15.65}, {5.1, 13.35}}]]},
  Text[Style[Row[{Subscript[lab["Q", 11.2], rmS["BV"]], up["  (" <> FromCharacterCode[16^^2245] <> ")", 10.0]}], FontColor -> cutc], {12.2, 15.68}],
  {ctcol, AbsoluteThickness[1.45], Arrowheads[0.032],
   Arrow[BezierCurve[{{5.1, 7.0}, {12.1, 4.95}, {19.2, 7.0}}]]},
  Text[Style[Row[{lab["h", 11.0], up[" = ", 10.4], Superscript[lab["Q", 10.8], rmS["GF"]], Superscript[lab["H", 10.8], up["\[Minus]1", 8.4]], Subscript[up["\[CapitalPi]", 10.6], up["H>0", 8.2]], up["  (" <> FromCharacterCode[16^^2245] <> ")", 9.8]}], FontColor -> ctcol], {12.1, 4.35}],
  Text[up[Style["(a)", Bold, FontSize -> 13.8]], {0.55, 17.0}],
  Text[Row[{Subscript[lab["Q", 11.0], rmS["BV"]], lab["h", 11.0], up[" + ", 10.8], lab["h", 11.0], Subscript[lab["Q", 11.0], rmS["BV"]], up[" = id \[Minus] ", 10.8], Subscript[up["\[CapitalPi]", 11.0], up["H=0", 8.6]]}], {12.0, 2.25}]
}, PlotRange -> bvcRange, ImageSize -> bvcSz];

pBVC2 = Graphics[{
  (* Fluctuating fiber box L_{>0}: all Phi_fl legs contracted internally by P *)
  {EdgeForm[{ctcol, AbsoluteThickness[1.3]}], effFill,
   Rectangle[{0.9, 5.1}, {12.7, 15.6}, RoundingRadius -> 1.6]},
  Text[Style[Row[{PhiflSym, up[" " <> FromCharacterCode[16^^2208] <> " ", 10.4], calLz}], FontColor -> ctcol], {4.4, 14.55}],
  (* External background Phi_0 legs (emerald) passing out of L_{>0} unintegrated *)
  {cohCol, AbsoluteThickness[1.6],
   Line[{{0.25, 12.15}, {4.0, 10.4}}], Line[{{0.25, 8.65}, {4.0, 10.4}}],
   Line[{{9.4, 10.4}, {13.35, 10.4}}]},
  Text[Style[Phi0Sym, FontColor -> cohCol], {1.65, 12.65}],
  Text[Style[Phi0Sym, FontColor -> cohCol], {1.65, 8.05}],
  (* Clean 2-propagator P loop between O and -S_int/hbar *)
  wavyArc[{6.7, 10.4}, 2.7, 2.05, 0, Pi, 5, 0.28],
  fermArc[{6.7, 10.4}, 2.7, 2.05, Pi, 2 Pi],
  opVertex[{4.0, 10.4}, 0.54, opcol],
  {Black, Disk[{9.4, 10.4}, 0.30]},
  Text[Row[{calOs, up[" (", 9.4], shatSym, calOs, up["=0)", 9.4]}], {4.1, 7.15}],
  Text[Row[{up["\[Minus]", 9.8], Subscript[lab["S", 10.0], rmS["int"]], up["/", 9.6], lab["\[HBar]", 9.8]}], {10.25, 7.95}],
  Text[Style[lab["P", 11.4], FontColor -> ctcol], {6.7, 13.35}],
  Text[Style[lab["P", 11.4], FontColor -> ctcol], {6.7, 7.45}],
  (* Wick + Phi_fl = 0 arrow *)
  {cohCol, AbsoluteThickness[1.9], Arrowheads[0.036], Arrow[{{13.65, 10.4}, {16.75, 10.4}}]},
  Text[Style[Superscript[up["e", 11.4], Row[{lab["\[HBar]", 9.4], Subscript[up["\[PartialD]", 9.4], lab["P", 8.6]]}]], FontColor -> cohCol], {15.2, 11.95}],
  Text[Style[Row[{PhiflSym, up[" = 0", 9.4]}], FontColor -> cohCol], {15.2, 8.95}],
  (* Right box: induced functional on ker H *)
  {EdgeForm[{cohCol, AbsoluteThickness[1.55]}], RGBColor[0.90, 0.98, 0.94],
   Rectangle[{17.15, 5.8}, {23.45, 15.0}, RoundingRadius -> 1.5]},
  Text[Style[Row[{Phi0Sym, up[" " <> FromCharacterCode[16^^2208] <> " ker ", 10.2], lab["H", 10.6]}], FontColor -> cohCol], {20.3, 13.85}],
  {cohCol, AbsoluteThickness[1.6],
   Line[{{17.9, 11.9}, {20.3, 10.1}}], Line[{{17.9, 8.3}, {20.3, 10.1}}], Line[{{20.3, 10.1}, {22.75, 10.1}}]},
  {EdgeForm[{cohCol, AbsoluteThickness[1.45]}], White, Disk[{20.3, 10.1}, 0.72]},
  Text[Style[Subscript[calOs, rmS["eff"]], FontColor -> cohCol], {20.3, 10.1}],
  Text[Style[Phi0Sym, FontColor -> cohCol], {22.15, 11.15}],
  Text[up[Style["(b)", Bold, FontSize -> 13.8]], {0.55, 17.0}],
  Text[Row[{up["[", 11.0], Superscript[up["e", 10.8], Row[{lab["\[HBar]", 8.8], Subscript[up["\[PartialD]", 8.8], lab["P", 8.0]]}]], up["(", 10.6], Superscript[up["e", 10.6], Row[{up["\[Minus]", 8.4], Subscript[lab["S", 8.6], Style["int", FontFamily -> font, FontSlant -> Plain, FontSize -> 7.0]], up["/\[HBar]", 8.4]}]], calOs, up[")]", 10.6], Subscript["", Row[{up["\[CapitalPhi]=", 8.6], Phi0Sym}]]}], {12.0, 2.25}]
}, PlotRange -> bvcRange, ImageSize -> bvcSz];

pBVC3 = Graphics[{
  (* Ambient fluctuating space E_{>0} *)
  {EdgeForm[{GrayLevel[0.62], AbsoluteThickness[1.05], AbsoluteDashing[{4, 3}]}], GrayLevel[0.988],
   Rectangle[{0.8, 4.8}, {23.2, 16.0}, RoundingRadius -> 1.7]},
  Text[Subscript[calE, up[">0", 9.0]], {21.7, 14.9}],
  (* Shaded homologous cobordism region between L_{>0} and L'_{>0} *)
  {RGBColor[0.91, 0.93, 0.99],
   Polygon[Join[
     Table[{1 - t, t} . {{2.2, 10.4}, {21.8, 10.4}} + {0, -3.55 Sin[Pi t]}, {t, 0, 1, 0.04}],
     Reverse[Table[{1 - t, t} . {{2.2, 10.4}, {21.8, 10.4}} + {0, 3.55 Sin[Pi t]}, {t, 0, 1, 0.04}]]
   ]]},
  (* Lower slice L_{>0} *)
  {ctcol, AbsoluteThickness[1.65],
   Line[Table[{1 - t, t} . {{2.2, 10.4}, {21.8, 10.4}} + {0, -3.55 Sin[Pi t]}, {t, 0, 1, 0.02}]]},
  (* Upper deformed slice L'_{>0} *)
  {RGBColor[0.44, 0.16, 0.62], AbsoluteThickness[1.65], AbsoluteDashing[{5.0, 2.6}],
   Line[Table[{1 - t, t} . {{2.2, 10.4}, {21.8, 10.4}} + {0, 3.55 Sin[Pi t]}, {t, 0, 1, 0.02}]]},
  {Black, Disk[{2.2, 10.4}, 0.24], Disk[{21.8, 10.4}, 0.24]},
  (* Deformation arrows delta Psi *)
  {RGBColor[0.44, 0.16, 0.62], AbsoluteThickness[1.15], Arrowheads[0.026],
   Arrow[{{6.6, 8.2}, {6.6, 12.5}}], Arrow[{{17.4, 8.2}, {17.4, 12.5}}]},
  Text[Style[Row[{lab["\[Delta]", 10.4], up["\[CapitalPsi]", 10.4]}], FontColor -> RGBColor[0.44, 0.16, 0.62]], {5.25, 10.4}],
  (* Labels on the two slices and Stokes identity in middle *)
  Text[Style[Row[{calLzp, up["  (\[CapitalPsi] + \[Delta]\[CapitalPsi])", 9.8]}], FontColor -> RGBColor[0.44, 0.16, 0.62]], {12.0, 14.85}],
  Text[Style[Row[{calLz, up["  (\[CapitalPsi])", 9.8]}], FontColor -> ctcol], {12.0, 5.85}],
  {EdgeForm[{GrayLevel[0.72], AbsoluteThickness[0.8]}], White,
   Rectangle[{7.55, 9.15}, {16.45, 11.65}, RoundingRadius -> 0.7]},
  Text[Style[Row[{up["\[Minus]", 10.0], lab["\[HBar]", 10.0], Subscript[up["\[CapitalDelta]", 10.2], rmS["BV"]], up["(", 9.8], Superscript[up["e", 10.0], up["\[Minus]S/\[HBar]", 8.2]], calOs, up[") = ", 9.8], Superscript[up["e", 10.0], up["\[Minus]S/\[HBar]", 8.2]], shatSym, calOs}], FontColor -> cutc], {12.0, 10.4}],
  Text[up[Style["(c)", Bold, FontSize -> 13.8]], {0.55, 17.0}],
  Text[Row[{shatSym, calOs, up[" = 0 " <> FromCharacterCode[16^^21D2] <> " ", 10.6], Subscript[lab["\[Delta]", 10.6], up["\[CapitalPsi]", 8.6]], up["\[Integral] = 0;   ", 10.6], shatSym, lab["X", 10.6], up[" " <> FromCharacterCode[16^^21A6] <> " 0", 10.6]}], {12.0, 2.25}]
}, PlotRange -> bvcRange, ImageSize -> bvcSz];

rowBVC = GraphicsGrid[{{pBVC1, pBVC2, pBVC3}}, Spacings -> {0, 0}, ImageSize -> 1240];
Export[FileNameJoin[{artDir, "fig_bv_contraction.pdf"}], rowBVC];
Export[FileNameJoin[{here, "preview_bv_contraction.png"}], rowBVC, ImageResolution -> 165, Background -> White];

(* ==========================================================================
   7c. fig_rg_flow_L.pdf: Proper-time scale L & Polchinski differential RG (a)-(c)
   ========================================================================== *)
rgRange = {{-0.6, 21.2}, {2.8, 16.6}};
rgFlowSz = 355;

pRG1 = Graphics[{
  (* Shaded integrated band [eps, L] *)
  {EdgeForm[{ctcol, AbsoluteThickness[1.15]}], effFill, Rectangle[{3.4, 8.6}, {11.4, 11.4}]},
  (* Highlighted differential shell [L, L + dL] *)
  {EdgeForm[{cutc, AbsoluteThickness[1.3]}], RGBColor[0.99, 0.84, 0.84], Rectangle[{11.4, 8.3}, {13.0, 11.7}]},
  (* Unintegrated IR band [L, infty) *)
  {EdgeForm[{GrayLevel[0.62], AbsoluteDashing[{3.5, 2.5}]}], GrayLevel[0.97], Rectangle[{13.0, 8.8}, {18.6, 11.2}]},
  (* Proper-time axis *)
  {Black, AbsoluteThickness[1.4], Arrowheads[0.038], Arrow[{{1.4, 10.0}, {19.8, 10.0}}]},
  {Black, AbsoluteThickness[1.3], Line[{{3.4, 8.1}, {3.4, 11.9}}], Line[{{11.4, 8.0}, {11.4, 12.0}}]},
  Text[lab["t", 12.6], {20.3, 10.0}],
  Text[up["0", 11.4], {1.5, 8.3}],
  Text[lab["\[CurlyEpsilon]", 12.4], {3.4, 7.1}],
  Text[lab["L", 12.4], {11.4, 7.1}],
  Text[Row[{lab["L", 11.4], up["+d", 11.0], lab["L", 11.4]}], {13.6, 7.1}],
  Text[Style[lab["P(\[CurlyEpsilon], L)", 11.8], FontColor -> ctcol], {7.0, 12.9}],
  Text[Style[Row[{Overscript[lab["P", 12.0], "."], Subscript["", lab["L", 9.6]], up[" = ", 11.4], Superscript[lab["Q", 11.6], rmS["GF"]], Subscript[lab["K", 11.6], lab["L", 9.4]]}], FontColor -> cutc], {12.5, 14.3}],
  Text[Style[Row[{up["IR (", 10.8], lab["t", 10.8], up[" > ", 10.8], lab["L", 10.8], up[")", 10.8]}], FontColor -> GrayLevel[0.36]], {16.4, 12.3}],
  Text[up[Style["(a)", Bold, FontSize -> 14.2]], {0.9, 15.2}],
  Text[Row[{Subscript[up["\[PartialD]", 11.8], lab["L", 9.6]], lab["P(\[CurlyEpsilon], L)", 11.8], up[" = ", 11.8], Superscript[lab["Q", 11.8], rmS["GF"]], Subscript[lab["K", 11.8], lab["L", 9.6]]}], {10.3, 4.1}]
}, PlotRange -> rgRange, ImageSize -> rgFlowSz];

pRG2 = Graphics[{
  fermSeg[{1.6, 13.4}, {5.6, 10.0}, True],
  wavySeg[{1.6, 10.0}, {5.6, 10.0}, 3, 0.32],
  {ctcol, AbsoluteDashing[{4.2, 2.8}], AbsoluteThickness[1.3], Line[{{1.8, 6.6}, {5.6, 10.0}}]},
  rgBarEdge[{5.6, 10.0}, {14.8, 10.0}, cutc],
  fermSeg[{14.8, 10.0}, {18.8, 13.4}, True],
  wavySeg[{14.8, 10.0}, {18.8, 6.6}, 3, 0.32],
  effDisk[{5.6, 10.0}, 1.32, Subscript[lab["S", 12.2], lab["L", 9.8]]],
  effDisk[{14.8, 10.0}, 1.32, Subscript[lab["S", 12.2], lab["L", 9.8]]],
  Text[Style[Row[{Overscript[lab["P", 12.2], "."], Subscript["", lab["L", 9.8]]}], FontColor -> cutc], {10.2, 12.4}],
  Text[up[Style["(b)", Bold, FontSize -> 14.2]], {0.9, 15.2}],
  Text[Row[{up["\[Minus]1/2 ", 11.8], Subsuperscript[up["\[PartialD]", 11.8], Row[{Overscript[lab["P", 10.0], "."], Subscript["", lab["L", 8.2]]}], rmS["tree"]], up["(", 11.8], Subscript[lab["S", 11.8], lab["L", 9.6]], up[", ", 11.8], Subscript[lab["S", 11.8], lab["L", 9.6]], up[")", 11.8]}], {10.2, 4.1}]
}, PlotRange -> rgRange, ImageSize -> rgFlowSz];

pRG3 = Graphics[{
  (* One-loop arch on S_L with double-bar single-scale mark at top, both feet strictly inside S_L disk *)
  wavyArc[{10.2, 10.35}, 1.35, 3.55, -0.18 Pi, 1.18 Pi, 8, 0.25],
  {cutc, CapForm["Round"], AbsoluteThickness[2.1],
   Line[{{9.98, 13.28}, {9.98, 14.52}}], Line[{{10.42, 13.28}, {10.42, 14.52}}]},
  fermSeg[{4.8, 6.8}, {10.2, 9.2}, True],
  wavySeg[{10.2, 9.2}, {15.6, 6.8}, 4, 0.32],
  {ctcol, AbsoluteDashing[{4.2, 2.8}], AbsoluteThickness[1.3], Line[{{4.8, 10.0}, {10.2, 9.2}}], Line[{{10.2, 9.2}, {15.6, 10.0}}]},
  effDisk[{10.2, 9.2}, 1.42, Subscript[lab["S", 12.4], lab["L", 10.0]]],
  Text[Style[Row[{Overscript[lab["P", 12.0], up[".", 12.0]], Subscript["", lab["L", 9.6]]}], FontColor -> cutc], {10.2, 15.4}],
  Text[up[Style["(c)", Bold, FontSize -> 14.2]], {0.9, 15.2}],
  Text[Row[{up["+", 11.8], lab["\[HBar] ", 11.8], Subscript[up["\[PartialD]", 11.8], Row[{Overscript[lab["P", 10.0], up[".", 10.0]], Subscript["", lab["L", 8.2]]}]], Subscript[lab["S", 11.8], lab["L", 9.6]], up["  (1-loop)", 11.4]}], {10.2, 4.1}]
}, PlotRange -> rgRange, ImageSize -> rgFlowSz];

rowRG = GraphicsGrid[{{pRG1, pRG2, pRG3}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_rg_flow_L.pdf"}], rowRG];
Export[FileNameJoin[{here, "preview_rg_flow_L.png"}], rowRG, ImageResolution -> 165, Background -> White];

(* ==========================================================================
   8. fig_qft_regimes.pdf: Characteristic diagrams of the 6 QFT symmetry/regulator regimes
   ========================================================================== *)
regRange = {{-1.8, 22.2}, {2.8, 16.6}};
regSz = 340;
PhiUp = up["\[CapitalPhi]", 13.0];
Phidd = Superscript[PhiUp, up[dag, 10.2]];

rgA1 = Graphics[{
  {ctcol, AbsoluteDashing[{4.5, 3.0}], AbsoluteThickness[1.35], Line[{{2.8, 10.0}, {10.0, 10.0}}]},
  fermSeg[{10.0, 10.0}, {17.2, 10.0}, True],
  opVertex[{10.0, 10.0}, 0.60, opcol],
  tag["(a1)"], Text[Phidd, {1.4, 10.0}], Text[PhiUp, {18.6, 10.0}],
  Text[Row[{Phidd, Subscript[lab["T", 12.2], lab["a", 9.8]], PhiUp}], {10.0, 12.5}],
  bot[up["linear internal (exact)", 11.4]]
}, PlotRange -> regRange, ImageSize -> regSz];

rgA2 = Graphics[{
  {ctcol, AbsoluteDashing[{4.5, 3.0}], AbsoluteThickness[1.35], Line[{{1.8, 10.0}, {5.6, 10.0}}]},
  {Black, AbsoluteThickness[1.32], Circle[{9.8, 10.0}, {4.2, 2.7}]},
  fermSeg[{14.0, 10.0}, {18.6, 13.4}, False], fermSeg[{14.0, 10.0}, {18.6, 6.6}, False],
  opVertex[{5.6, 10.0}, 0.60, opcol], {Black, Disk[{14.0, 10.0}, 0.32]},
  tag["(a2)"], Text[Phidd, {0.4, 10.0}], Text[PhiUp, {19.9, 13.5}], Text[PhiUp, {19.9, 6.5}],
  Text[Row[{lab["R", 12.2], up["[", 11.8], PhiUp, up["]", 11.8], Phidd}], {9.8, 14.3}],
  bot[up[Row[{"nonlinear global (", Subscript[lab["\[Delta]", 11.8], lab["\[HBar]", 9.8]], ")"}], 11.4]]
}, PlotRange -> regRange, ImageSize -> regSz];

rgA3 = Graphics[{
  paintFA[Take[insVVlam, 1]],
  tag["(a3)"], Text[Vmu, {-0.65, 10.0}], Text[Vnu, {20.75, 10.0}],
  Text[Row[{lab["d", 12.0], up[" = 4 \[Minus] 2", 11.6], lab["\[CurlyEpsilon]", 12.0]}], {10.0, 15.1}],
  bot[up["vectorlike gauge (CDR)", 11.4]]
}, PlotRange -> regRange, ImageSize -> regSz];

rgB1 = Graphics[{
  fermSeg[{6.2, 10.0}, {13.4, 13.8}, True], fermSeg[{13.4, 13.8}, {13.4, 6.2}, True], fermSeg[{13.4, 6.2}, {6.2, 10.0}, True],
  wavySeg[{13.4, 13.8}, {19.2, 15.0}, 4, 0.34], wavySeg[{13.4, 6.2}, {19.2, 5.0}, 4, 0.34],
  insDisk[{6.2, 10.0}, 0.54, cutc], {Black, Disk[{13.4, 13.8}, 0.31], Disk[{13.4, 6.2}, 0.31]},
  tag["(b1)"], Text[Style[Subscript[lab["j", 12.8], rmS["5"]], FontColor -> cutc], {4.3, 10.0}],
  Text[Vmu, {20.5, 15.0}], Text[Vnu, {20.5, 5.0}],
  Text[Style[Row[{lab["F", 12.2], Overscript[lab["F", 12.2], "~"]}], FontColor -> cutc], {10.4, 14.9}],
  bot[Style[up["chiral / 't Hooft triangle", 11.4], FontColor -> cutc]]
}, PlotRange -> regRange, ImageSize -> regSz];

rgB2 = Graphics[{
  fermSeg[{2.4, 10.0}, {6.0, 10.0}, False], fermSeg[{14.0, 10.0}, {17.6, 10.0}, False],
  {Black, AbsoluteThickness[1.32], Circle[{10.0, 10.0}, {4.0, 2.7}]},
  {Black, Disk[{6.0, 10.0}, 0.32], Disk[{14.0, 10.0}, 0.32]},
  tag["(b2)"], Text[PhiUp, {1.0, 10.0}], Text[bar[PhiUp], {19.0, 10.0}],
  Text[Row[{Subscript[lab["D", 12.0], lab["a", 9.6]], up[", ", 11.6], Subscript[bar[lab["D", 12.0]], adotS]}], {10.0, 14.4}],
  bot[up["ungauged SUSY (superspace)", 11.4]]
}, PlotRange -> regRange, ImageSize -> regSz];

rgB3 = Graphics[{
  fermSeg[{1.2, 10.0}, {3.6, 10.0}, False], cutEdge[{3.6, 10.0}, {6.4, 10.0}],
  {Black, AbsoluteThickness[1.32], Circle[{9.3, 10.0}, {2.9, 2.5}]},
  wavySeg[{12.2, 10.0}, {15.6, 10.0}, 3, 0.36],
  wavySeg[{15.6, 10.0}, {19.0, 10.0}, 3, 0.36],
  {Black, Disk[{3.6, 10.0}, 0.28], Disk[{6.4, 10.0}, 0.28], Disk[{12.2, 10.0}, 0.31]},
  xiStub[{3.6, 10.0}, {-0.38, 0.92}, 2.25, 0.28],
  opVertex[{15.6, 10.0}, 0.52, ctcol],
  tag["(b3)"],
  Text[Style[Subscript[up["\[CapitalDelta]", 11.8], rmS["0"]], FontColor -> cutc], {5.3, 12.1}],
  Text[Style[Row[{lab["\[Delta]S", 11.8], Subscript["", rmS["susy"]]}], FontColor -> ctcol], {15.6, 12.2}],
  bot[up["gauge + SUSY (cohomological)", 11.4]]
}, PlotRange -> regRange, ImageSize -> regSz];

gridRegimes = GraphicsGrid[{{rgA1, rgA2, rgA3}, {rgB1, rgB2, rgB3}}, Spacings -> {0, 0}, ImageSize -> 1080];
Export[FileNameJoin[{artDir, "fig_qft_regimes.pdf"}], gridRegimes];
Export[FileNameJoin[{here, "preview_qft_regimes.png"}], gridRegimes, ImageResolution -> 170, Background -> White];

Print["Exported ALL EIGHT polished FeynArts 3.12 vector PDFs successfully!"];
