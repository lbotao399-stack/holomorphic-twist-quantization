(* Generate publication-grade vector PDF diagrams for Section 3 (sec3_action_gauges.tex):
   1) fig_sec3_gauge_path.pdf        : 4-stage gauge homotopy (sigma, t, t') & propagator lifespans
   2) fig_sec3_hol_rules.pdf         : Holomorphic BF-betagamma Feynman rules on C^2 in gauge dbar^* (a)-(e)
   3) fig_sec3_qstd_rules.pdf        : Half-supersymmetric standard gauge Q^GF_std propagators & vertices (a)-(h)
   4) fig_sec3_split_contraction.pdf : Evolution Q^GF_mid -> Q^GF_split -> t' in (0,1) -> t'=1 point-contact collapse (a)-(d)
*)

here   = DirectoryName[$InputFileName];
artDir = ParentDirectory[here];
SetDirectory[here];

font   = "STIXGeneral";
ghostc = RGBColor[0.10, 0.16, 0.42];
cutc   = RGBColor[0.74, 0.13, 0.16];
opcol  = RGBColor[0.10, 0.14, 0.24];
ctcol  = RGBColor[0.14, 0.30, 0.68];
holcol = RGBColor[0.08, 0.46, 0.24];
momcol = RGBColor[0.25, 0.28, 0.34];
mutec  = RGBColor[0.52, 0.55, 0.60];
gridc  = RGBColor[0.82, 0.85, 0.89];

lab[x_, sz_:13.0] := Style[x, FontFamily -> font, FontSlant -> Italic, FontSize -> sz];
up[x_, sz_:12.6]  := Style[x, FontFamily -> font, FontSlant -> Plain,  FontSize -> sz];
rmS[x_, sz_:9.6]  := Style[x, FontFamily -> font, FontSlant -> Plain,  FontSize -> sz];
bar[x_]           := OverBar[x];
dag               = "\[DoubleDagger]";

cgh   = up["\[GothicC]", 13.2];
bgh   = up["\[GothicB]", 13.2];
cghp  = Superscript[cgh, up["\[Prime]", 11.0]];

(* Line primitives matching main.tex & generate_sec2_figs.wl *)
wavySeg[p1_, p2_, ncyc_:6, amp_:0.34, col_:Black] := Module[
  {u = Normalize[p2 - p1], n, len = Norm[p2 - p1], pts},
  n = {-u[[2]], u[[1]]};
  pts = Table[p1 + s len u + amp Sin[2 Pi ncyc s] n, {s, 0, 1, 1/(24 ncyc)}];
  {col, AbsoluteThickness[1.28], Line[pts]}
];

fermSeg[p1_, p2_, arrow_:True, col_:Black] := Module[
  {mid = (p1 + p2)/2, u = Normalize[p2 - p1], n},
  n = {-u[[2]], u[[1]]};
  {
    col, AbsoluteThickness[1.30], Line[{p1, p2}],
    If[arrow, {col, Polygon[{mid + 0.36 u, mid - 0.26 u + 0.23 n, mid - 0.26 u - 0.23 n}]}, {}]
  }
];

bosSeg[p1_, p2_, arrow_:False, col_:Black] := Module[
  {mid = (p1 + p2)/2, u = Normalize[p2 - p1], n},
  n = {-u[[2]], u[[1]]};
  {
    col, AbsoluteDashing[{4.2, 2.6}], AbsoluteThickness[1.25], Line[{p1, p2}],
    If[arrow, {AbsoluteDashing[{}], col, Polygon[{mid + 0.36 u, mid - 0.26 u + 0.23 n, mid - 0.26 u - 0.23 n}]}, {}]
  }
];

ghostSeg[p1_, p2_, arrow_:True, col_:ghostc] := Module[
  {mid = (p1 + p2)/2, u = Normalize[p2 - p1], n, ndots},
  n = {-u[[2]], u[[1]]};
  ndots = Max[4, Round[Norm[p2 - p1]/0.52]];
  {
    col,
    Disk[#, 0.11] & /@ Table[p1 + s (p2 - p1), {s, 0, 1, 1/ndots}],
    If[arrow, {Polygon[{mid + 0.36 u, mid - 0.26 u + 0.23 n, mid - 0.26 u - 0.23 n}]}, {}]
  }
];

holSeg[p1_, p2_, arrow_:True] := fermSeg[p1, p2, arrow, holcol];

conSeg[p1_, p2_] := {ctcol, AbsoluteDashing[{3.8, 2.4}], AbsoluteThickness[1.35], Line[{p1, p2}]};

cutEdge[p1_, p2_] := Module[
  {u = Normalize[p2 - p1], n, mid = (p1 + p2)/2, sep = 0.18, gap = 0.38, sl = 0.62},
  n = {-u[[2]], u[[1]]};
  {
    cutc, CapForm["Butt"], AbsoluteThickness[1.20],
    Line[{p1 + sep n, mid - gap u + sep n}],
    Line[{p1 - sep n, mid - gap u - sep n}],
    Line[{mid + gap u + sep n, p2 + sep n}],
    Line[{mid + gap u - sep n, p2 - sep n}],
    CapForm["Round"], AbsoluteThickness[1.50],
    Line[{mid - 0.32 u - sl n, mid - 0.04 u + sl n}],
    Line[{mid + 0.04 u - sl n, mid + 0.32 u + sl n}]
  }
];

opVertex[pos_, r_:0.52, col_:opcol] := Module[{d = r / Sqrt[2]},
  {
    {EdgeForm[{col, AbsoluteThickness[1.30]}], White, Disk[pos, r]},
    {col, CapForm["Butt"], AbsoluteThickness[1.12],
     Line[{pos + {-d, -d}, pos + {d, d}}],
     Line[{pos + {-d, d}, pos + {d, -d}}]}
  }
];

killMark[pos_, r_:0.42] := {
  cutc, CapForm["Round"], AbsoluteThickness[1.65],
  Line[{pos + {-r, -r}, pos + {r, r}}],
  Line[{pos + {-r, r}, pos + {r, -r}}]
};

momArrow[p1_, p2_, txt_, off_:1.05, ah_:0.020] := Module[
  {u = Normalize[p2 - p1], n},
  n = {-u[[2]], u[[1]]};
  {
    momcol, AbsoluteThickness[0.92], Arrowheads[ah],
    Arrow[{p1 + 0.28 (p2 - p1) + off n, p1 + 0.72 (p2 - p1) + off n}],
    Text[lab[txt, 11.4], (p1 + p2)/2 + (off + 0.85) n]
  }
];

vtxDot[pos_, col_:Black, r_:0.27] := {col, Disk[pos, r]};

exportBoth[stem_, gr_, widthPt_:540] := Module[{pdfPath, pngPath},
  pdfPath = FileNameJoin[{artDir, stem <> ".pdf"}];
  pngPath = FileNameJoin[{here,   stem <> ".png"}];
  Export[pdfPath, gr, ImageSize -> widthPt];
  Export[pngPath, gr, ImageResolution -> 180, ImageSize -> widthPt];
  Print["Exported ", pdfPath];
];

(* ==========================================================================
   1. fig_sec3_gauge_path.pdf
      Visual 4-stage gauge-homotopy & propagator-lifespan diagram across
      sigma in [0,1], t in [0,1/2], t in [1/2,1], and t' in [0,1]
      with explicit bottom line-convention legend!
   ========================================================================== *)
x0 = 13.5; x1 = 27.5; x2 = 41.5; x3 = 55.5; x4 = 69.5;
yTop = 16.6;
yTr1 = 13.0; yTr2 = 9.7; yTr3 = 7.0; yTr4 = 4.6; yTr5 = 2.4;
yLeg = 0.25;

figGaugePath = Graphics[{
  (* Vertical milestone guide lines *)
  {gridc, AbsoluteDashing[{2.5, 2.5}], AbsoluteThickness[0.9],
   Line[{{x0, 1.4}, {x0, yTop - 0.55}}],
   Line[{{x1, 1.4}, {x1, yTop - 0.55}}],
   Line[{{x2, 1.4}, {x2, yTop - 0.55}}],
   Line[{{x3, 1.4}, {x3, yTop - 0.55}}],
   Line[{{x4, 1.4}, {x4, yTop - 0.55}}]},

  (* Top transport arrows and parameter labels *)
  {opcol, AbsoluteThickness[1.35], Arrowheads[0.016],
   Arrow[{{x0 + 0.8, yTop}, {x1 - 0.8, yTop}}],
   Arrow[{{x1 + 0.8, yTop}, {x2 - 0.8, yTop}}],
   Arrow[{{x2 + 0.8, yTop}, {x3 - 0.8, yTop}}],
   Arrow[{{x3 + 0.8, yTop}, {x4 - 0.8, yTop}}]},

  (* Milestone nodes *)
  {EdgeForm[{opcol, AbsoluteThickness[1.4]}], White,
   Disk[{x0, yTop}, 0.42], Disk[{x1, yTop}, 0.42], Disk[{x2, yTop}, 0.42], Disk[{x3, yTop}, 0.42]},
  {EdgeForm[{holcol, AbsoluteThickness[1.6]}], RGBColor[0.90, 0.97, 0.92], Disk[{x4, yTop}, 0.46]},

  (* Top milestone math titles *)
  Text[Subsuperscript[lab["Q", 12.8], rmS["LF", 9.2], rmS["GF", 9.0]],   {x0, yTop + 1.45}],
  Text[Subsuperscript[lab["Q", 12.8], rmS["std", 9.2], rmS["GF", 9.0]],  {x1, yTop + 1.45}],
  Text[Subsuperscript[lab["Q", 12.8], rmS["mid", 9.2], rmS["GF", 9.0]],  {x2, yTop + 1.45}],
  Text[Subsuperscript[lab["Q", 12.8], rmS["split", 9.2], rmS["GF", 9.0]],{x3, yTop + 1.45}],
  Text[Style[Row[{up["("], Subscript[lab["\[ScriptCapitalE]", 12.8], rmS["hol", 9.2]], up[", "], Superscript[bar[up["\[PartialD]", 12.6]], up["*", 9.8]], up[")"]}], FontColor -> holcol], {x4, yTop + 1.45}],

  (* Transport interval labels above arrows *)
  Text[Row[{lab["\[Sigma]", 11.4], up[" \[Element] [0,1]", 10.6]}],       {(x0 + x1)/2, yTop + 0.92}],
  Text[Row[{lab["t", 11.4], up[" \[Element] [0,1/2]", 10.6]}],            {(x1 + x2)/2, yTop + 0.92}],
  Text[Row[{lab["t", 11.4], up[" \[Element] [1/2,1]", 10.6]}],            {(x2 + x3)/2, yTop + 0.92}],
  Text[Row[{Superscript[lab["t", 11.4], up["\[Prime]", 9.8]], up[" \[Element] [0,1]", 10.6]}], {(x3 + x4)/2, yTop + 0.92}],

  (* Left row labels *)
  Text[Row[{up["\[LeftAngleBracket]", 11.4], Subscript[lab["V", 11.6], lab["\[Mu]", 9.0]], Subscript[lab["V", 11.6], lab["\[Nu]", 9.0]], up["\[RightAngleBracket], \[LeftAngleBracket]", 11.4], cgh, cghp, up["\[RightAngleBracket]", 11.4]}], {6.0, yTr1}],
  Text[Row[{up["\[LeftAngleBracket]", 11.4], Subscript[lab["V", 11.6], lab["\[Mu]", 9.0]], lab["D", 11.6], up["\[RightAngleBracket]", 11.4]}], {6.0, yTr2}],
  Text[Row[{up["\[LeftAngleBracket]", 11.4], Subscript[lab["\[Lambda]", 11.6], up["+", 9.0]], bar[lab["\[Lambda]", 11.6]], up["\[RightAngleBracket], \[LeftAngleBracket]", 11.4], lab["\[Phi]", 11.6], bar[lab["\[Phi]", 11.6]], up["\[RightAngleBracket]", 11.4]}], {6.0, yTr3}],
  Text[Style[Row[{Subscript[lab["P", 11.6], rmS["ac", 9.0]], up["(\[CurlyEpsilon],", 10.8], lab["L", 11.0], up[")", 10.8]}], FontColor -> ctcol], {6.0, yTr4}],
  Text[Style[Row[{Superscript[lab["P", 11.6], rmS["hol", 9.0]], up["(\[CurlyEpsilon],", 10.8], lab["L", 11.0], up[")", 10.8]}], FontColor -> holcol], {6.0, yTr5}],

  (* Track 1: wavy gluon <VV> + parallel dotted ghost <c c'> active on [x0, x2], vanishes at t = 1/2 *)
  wavySeg[{x0, yTr1 + 0.36}, {x2 - 0.60, yTr1 + 0.36}, 14, 0.24, Black],
  ghostSeg[{x2 - 0.60, yTr1 - 0.36}, {x0, yTr1 - 0.36}, True, ghostc],
  killMark[{x2, yTr1}, 0.42],
  Text[Style[up["= 0", 10.6], FontColor -> cutc], {x2 + 2.3, yTr1}],

  (* Track 2: mixed gluon-auxiliary <V_mu D> (half-wavy / half-dashed per stage), =0 at sigma=0 and t=1 *)
  killMark[{x0, yTr2}, 0.36],
  wavySeg[{x0 + 0.65, yTr2}, {(x0 + x1)/2, yTr2}, 4, 0.23, opcol],
  bosSeg[{(x0 + x1)/2, yTr2}, {x1, yTr2}, False, opcol],
  wavySeg[{x1, yTr2}, {(x1 + x2)/2, yTr2}, 4, 0.23, opcol],
  bosSeg[{(x1 + x2)/2, yTr2}, {x2, yTr2}, False, opcol],
  wavySeg[{x2, yTr2}, {(x2 + x3)/2, yTr2}, 4, 0.23, opcol],
  bosSeg[{(x2 + x3)/2, yTr2}, {x3 - 0.55, yTr2}, False, opcol],
  killMark[{x3, yTr2}, 0.40],
  Text[up[Row[{"[", Subscript[lab["Q", 10.2], up["-", 8.4]], ", ", Subsuperscript[lab["Q", 10.2], rmS["std", 7.8], rmS["GF", 7.6]], "] = 0"}], 9.6], {(x0 + x1)/2, yTr2 + 1.15}],

  (* Track 3: solid spinor <lambda_+ bar_lambda> + parallel dashed scalar <phi bar_phi> active on [x0, x3], =0 at t=1 *)
  fermSeg[{x3 - 0.60, yTr3 + 0.35}, {x0, yTr3 + 0.35}, True, Black],
  bosSeg[{x3 - 0.60, yTr3 - 0.35},  {x0, yTr3 - 0.35}, True, Black],
  killMark[{x3, yTr3}, 0.42],
  Text[Style[Row[{Subsuperscript[lab["P", 10.4], Row[{Subscript[lab["V", 9.0], up["+", 7.8]], up["\[Bullet]", 8.2]}], rmS["split", 8.0]], up[" = ", 10.2], Subsuperscript[lab["P", 10.4], Row[{lab["\[Phi]", 9.0], up["\[Bullet]", 8.2]}], rmS["split", 8.0]], up[" = 0", 10.2]}], FontColor -> cutc], {x3 + 6.4, yTr3}],

  (* Track 4: RoyalBlue dashed contact P_ac builds on [x1, x3], contracts along t' in [0,1] to point contact at x4 *)
  conSeg[{x1, yTr4}, {x3, yTr4}],
  {ctcol, AbsoluteDashing[{2.8, 2.0}], AbsoluteThickness[1.35], Arrowheads[0.015],
   Arrow[{{x3, yTr4}, {x4 - 0.55, yTr4}}]},
  vtxDot[{x4, yTr4}, ctcol, 0.33],
  Text[Style[Row[{Superscript[up["\[Delta]", 10.6], up["(4)", 8.2]], Subscript[lab["P", 10.6], rmS["ac,0", 8.2]]}], FontColor -> ctcol], {x4 + 3.05, yTr4}],

  (* Track 5: PineGreen solid Dolbeault P^hol turns on at x1 and survives to x4 *)
  {EdgeForm[{holcol, AbsoluteThickness[1.2]}], White, Disk[{x1, yTr5}, 0.25]},
  holSeg[{x3, yTr5}, {x1 + 0.30, yTr5}, True],
  holSeg[{x4, yTr5}, {x3, yTr5}, True],
  vtxDot[{x4, yTr5}, holcol, 0.31],

  (* Separator & visual line-style legend bar at bottom *)
  {gridc, AbsoluteThickness[0.8], Line[{{1.0, 1.15}, {74.5, 1.15}}]},
  wavySeg[{2.0, yLeg}, {5.4, yLeg}, 3, 0.20, Black],
  Text[rmS["gluon", 9.6], {7.8, yLeg}],
  ghostSeg[{14.8, yLeg}, {11.4, yLeg}, True, ghostc],
  Text[Style[rmS["ghost", 9.6], FontColor -> ghostc], {17.1, yLeg}],
  fermSeg[{24.2, yLeg}, {20.6, yLeg}, True, Black],
  Text[rmS["spinor", 9.6], {26.8, yLeg}],
  bosSeg[{34.2, yLeg}, {30.6, yLeg}, True, Black],
  Text[rmS["scalar", 9.6], {36.8, yLeg}],
  conSeg[{41.0, yLeg}, {44.8, yLeg}],
  Text[Style[rmS["contact", 9.6], FontColor -> ctcol], {47.8, yLeg}],
  holSeg[{56.2, yLeg}, {52.4, yLeg}, True],
  Text[Style[rmS["Dolbeault", 9.6], FontColor -> holcol], {60.0, yLeg}],
  killMark[{65.6, yLeg}, 0.28],
  Text[Style[rmS["vanishes", 9.6], FontColor -> cutc], {68.9, yLeg}]
}, PlotRange -> {{-0.6, 76.2}, {-0.65, 19.0}}, ImagePadding -> 4];

exportBoth["fig_sec3_gauge_path", figGaugePath, 540];

(* ==========================================================================
   2. fig_sec3_hol_rules.pdf
      Target graphical Feynman rules of holomorphic BF-betagamma theory on C^2
      Panels (a)-(e): pure propagators & coupling vertex tensors (zero Omega^)
   ========================================================================== *)
adot = lab["a\:0307", 9.2];
bdot = lab["b\:0307", 9.2];
holPanelRange = {{-1.2, 15.2}, {1.6, 13.8}};
holTag[s_] := Text[up[Style[s, Bold, FontSize -> 12.8]], {0.4, 12.6}];

pHolA = Graphics[{
  holTag["(a)"],
  holSeg[{12.4, 7.8}, {2.0, 7.8}, True],
  vtxDot[{2.0, 7.8}, holcol, 0.25], vtxDot[{12.4, 7.8}, holcol, 0.25],
  {momcol, AbsoluteThickness[0.92], Arrowheads[0.045], Arrow[{{9.6, 9.1}, {4.8, 9.1}}]},
  Text[lab["k", 11.2], {7.2, 10.3}],
  Text[Superscript[cgh, lab["A", 9.6]], {2.0, 9.5}],
  Text[Subscript[bgh, lab["B", 9.6]],   {12.4, 9.5}],
  Text[Row[{up["1/4 ", 10.8], Subsuperscript[up["\[Delta]", 11.2], lab["B", 8.8], lab["A", 8.8]], Subsuperscript[lab["k", 11.2], up["+", 8.8], adot], Subscript[lab["\[ScriptCapitalD]", 11.2], rmS["\[CurlyEpsilon],L", 8.6]]}], {7.2, 3.1}]
}, PlotRange -> holPanelRange, ImageSize -> 195];

pHolB = Graphics[{
  holTag["(b)"],
  holSeg[{12.4, 7.8}, {2.0, 7.8}, True],
  vtxDot[{2.0, 7.8}, holcol, 0.25], vtxDot[{12.4, 7.8}, holcol, 0.25],
  {momcol, AbsoluteThickness[0.92], Arrowheads[0.045], Arrow[{{9.6, 9.1}, {4.8, 9.1}}]},
  Text[lab["k", 11.2], {7.2, 10.3}],
  Text[Subscript[lab["\[Gamma]", 12.6], lab["I", 9.6]],   {2.0, 9.5}],
  Text[Superscript[lab["\[Beta]", 12.6], lab["J", 9.6]],  {12.4, 9.5}],
  Text[Row[{up["-1/4 ", 10.8], Subsuperscript[up["\[Delta]", 11.2], lab["I", 8.8], lab["J", 8.8]], Subsuperscript[lab["k", 11.2], up["+", 8.8], adot], Subscript[lab["\[ScriptCapitalD]", 11.2], rmS["\[CurlyEpsilon],L", 8.6]]}], {7.2, 3.1}]
}, PlotRange -> holPanelRange, ImageSize -> 195];

pHolC = Graphics[{
  holTag["(c)"],
  holSeg[{2.2, 8.2}, {7.2, 8.2}, True],
  holSeg[{7.2, 8.2}, {11.8, 10.9}, True],
  holSeg[{7.2, 8.2}, {11.8, 5.5}, True],
  vtxDot[{7.2, 8.2}, holcol, 0.28],
  Text[Subscript[bgh, lab["A", 9.4]],   {1.8, 9.6}],
  Text[Superscript[cgh, lab["B", 9.4]], {12.9, 11.2}],
  Text[Superscript[cgh, lab["C", 9.4]], {12.9, 5.2}],
  Text[Row[{up["-", 11.2], lab["g", 11.6], up[" ", 10.8], Subsuperscript[lab["C", 11.6], Row[{lab["BC", 9.0]}], lab["A", 9.0]]}], {7.2, 3.1}]
}, PlotRange -> holPanelRange, ImageSize -> 195];

pHolD = Graphics[{
  holTag["(d)"],
  holSeg[{2.2, 8.2}, {7.2, 8.2}, True],
  holSeg[{11.8, 10.9}, {7.2, 8.2}, True],
  holSeg[{7.2, 8.2}, {11.8, 5.5}, True],
  vtxDot[{7.2, 8.2}, holcol, 0.28],
  Text[Superscript[cgh, lab["A", 9.4]],                 {2.0, 9.7}],
  Text[Superscript[lab["\[Beta]", 12.2], lab["I", 9.4]],{12.9, 11.2}],
  Text[Subscript[lab["\[Gamma]", 12.2], lab["J", 9.4]], {12.9, 5.2}],
  Text[Row[{up["-i", 11.2], lab["g", 11.6], up["(", 11.0], Subscript[lab["t", 11.6], lab["A", 9.0]], Superscript[up[")", 11.0], lab["J", 9.0]], Subscript["", lab["I", 9.0]]}], {7.2, 3.1}]
}, PlotRange -> holPanelRange, ImageSize -> 195];

pHolE = Graphics[{
  holTag["(e)"],
  holSeg[{7.2, 8.2}, {2.5, 8.2}, True],
  holSeg[{7.2, 8.2}, {11.6, 10.9}, True],
  holSeg[{7.2, 8.2}, {11.6, 5.5}, True],
  vtxDot[{7.2, 8.2}, holcol, 0.28],
  Text[Subscript[lab["\[Gamma]", 12.2], lab["I", 9.4]], {1.7, 9.6}],
  Text[Subscript[lab["\[Gamma]", 12.2], lab["J", 9.4]], {12.8, 11.2}],
  Text[Subscript[lab["\[Gamma]", 12.2], lab["K", 9.4]], {12.8, 5.2}],
  Text[Row[{up["+", 11.0], Superscript[up["\[PartialD]", 11.4], lab["I", 8.8]], Superscript[up["\[PartialD]", 11.4], lab["J", 8.8]], Superscript[up["\[PartialD]", 11.4], lab["K", 8.8]], bar[lab["W", 11.6]]}], {7.2, 3.1}]
}, PlotRange -> holPanelRange, ImageSize -> 195];

figHolRules = GraphicsGrid[{{pHolA, pHolB, pHolC, pHolD, pHolE}}, Spacings -> {0, 0}];
exportBoth["fig_sec3_hol_rules", figHolRules, 560];

(* ==========================================================================
   3. fig_sec3_qstd_rules.pdf
      2x4 Graphical Feynman-rule atlas of the half-supersymmetric standard gauge Q^GF_std
      Row 1 (a)-(d): Q^GF_std propagators (t=0)
      Row 2 (e)-(h): 4D off-shell BV interaction vertices & cut rule
   ========================================================================== *)
stdRange = {{-1.0, 17.0}, {1.6, 14.2}};
stdTag[s_] := Text[up[Style[s, Bold, FontSize -> 12.8]], {0.5, 12.9}];

pStdA = Graphics[{
  stdTag["(a)"],
  wavySeg[{2.2, 9.7}, {13.8, 9.7}, 6, 0.32, Black],
  vtxDot[{2.2, 9.7}, Black, 0.24], vtxDot[{13.8, 9.7}, Black, 0.24],
  Text[Subsuperscript[lab["V", 11.6], lab["\[Mu]", 9.0], lab["A", 8.8]], {2.2, 11.3}],
  Text[Subsuperscript[lab["V", 11.6], lab["\[Nu]", 9.0], lab["B", 8.8]], {13.8, 11.3}],
  ghostSeg[{13.8, 6.4}, {2.2, 6.4}, True, ghostc],
  vtxDot[{2.2, 6.4}, ghostc, 0.23], vtxDot[{13.8, 6.4}, ghostc, 0.23],
  Text[Superscript[cgh, lab["A", 8.8]],  {1.3, 6.4}],
  Text[Subscript[cghp, lab["B", 8.8]],   {14.9, 6.4}],
  Text[Row[{Superscript[lab["\[Kappa]", 11.2], lab["AB", 8.6]], Subscript[up["\[Delta]", 11.0], lab["\[Mu]\[Nu]", 8.6]], Subscript[lab["\[ScriptCapitalD]", 11.2], rmS["\[CurlyEpsilon],L", 8.4]], up[",  ", 10.6], Subsuperscript[up["\[Delta]", 11.0], lab["B", 8.6], lab["A", 8.6]], Subscript[lab["\[ScriptCapitalD]", 11.2], rmS["\[CurlyEpsilon],L", 8.4]]}], {8.0, 3.0}]
}, PlotRange -> stdRange, ImageSize -> 220];

pStdB = Graphics[{
  stdTag["(b)"],
  wavySeg[{2.4, 9.6}, {8.0, 9.6}, 3, 0.32, opcol],
  bosSeg[{8.0, 9.6}, {13.8, 9.6}, False, opcol],
  vtxDot[{2.4, 9.6}, opcol, 0.24], vtxDot[{13.8, 9.6}, opcol, 0.24],
  Text[Subsuperscript[lab["V", 11.6], lab["\[Mu]", 9.0], lab["A", 8.8]], {2.4, 11.2}],
  Text[Superscript[lab["D", 11.6], lab["B", 8.8]],                       {13.8, 11.2}],
  wavySeg[{2.4, 6.3}, {8.0, 6.3}, 3, 0.30, Black],
  bosSeg[{8.0, 6.3}, {13.8, 6.3}, False, Black],
  vtxDot[{2.4, 6.3}, Black, 0.23], vtxDot[{13.8, 6.3}, Black, 0.23],
  Text[Subsuperscript[lab["V", 11.0], lab["\[Mu]", 8.6], lab["A", 8.4]], {1.0, 6.3}],
  Text[Subscript[Superscript[lab["B", 11.4], up["\[Prime]", 9.2]], lab["B", 8.6]], {15.1, 6.3}],
  Text[Row[{up["i", 10.8], Superscript[lab["\[Kappa]", 11.2], lab["AB", 8.6]], Subscript[lab["k", 11.2], lab["\[Mu]", 8.8]], Subscript[lab["\[ScriptCapitalD]", 11.2], rmS["\[CurlyEpsilon],L", 8.4]], up[",  +", 10.6], Subscript[lab["k", 11.2], lab["\[Mu]", 8.8]], Subscript[lab["\[ScriptCapitalD]", 11.2], rmS["\[CurlyEpsilon],L", 8.4]]}], {8.0, 3.0}]
}, PlotRange -> stdRange, ImageSize -> 220];

pStdC = Graphics[{
  stdTag["(c)"],
  fermSeg[{13.8, 9.7}, {2.2, 9.7}, True, Black],
  vtxDot[{2.2, 9.7}, Black, 0.24], vtxDot[{13.8, 9.7}, Black, 0.24],
  Text[Subscript[lab["\[Lambda]", 11.6], lab["a", 9.0]],     {2.2, 11.3}],
  Text[Subscript[bar[lab["\[Lambda]", 11.6]], bdot],         {13.8, 11.3}],
  bosSeg[{13.8, 6.4}, {2.2, 6.4}, True, Black],
  vtxDot[{2.2, 6.4}, Black, 0.24], vtxDot[{13.8, 6.4}, Black, 0.24],
  Text[Superscript[lab["\[Phi]", 11.6], lab["I", 8.8]],      {1.2, 6.4}],
  Text[Subscript[bar[lab["\[Phi]", 11.6]], lab["J", 8.8]],   {15.0, 6.4}],
  Text[Row[{up["-i", 10.8], Subscript[lab["k", 11.2], Row[{lab["a", 8.8], bdot}]], Subscript[lab["\[ScriptCapitalD]", 11.2], rmS["\[CurlyEpsilon],L", 8.4]], up[",  ", 10.6], Subsuperscript[up["\[Delta]", 11.0], lab["J", 8.6], lab["I", 8.6]], Subscript[lab["\[ScriptCapitalD]", 11.2], rmS["\[CurlyEpsilon],L", 8.4]]}], {8.0, 3.0}]
}, PlotRange -> stdRange, ImageSize -> 220];

pStdD = Graphics[{
  stdTag["(d)"],
  conSeg[{2.2, 9.7}, {13.8, 9.7}],
  vtxDot[{2.2, 9.7}, ctcol, 0.24], vtxDot[{13.8, 9.7}, ctcol, 0.24],
  Text[Superscript[lab["D", 11.6], lab["A", 8.8]], {2.2, 11.3}],
  Text[Superscript[lab["D", 11.6], lab["B", 8.8]], {13.8, 11.3}],
  conSeg[{2.2, 6.4}, {13.8, 6.4}],
  vtxDot[{2.2, 6.4}, ctcol, 0.24], vtxDot[{13.8, 6.4}, ctcol, 0.24],
  Text[Superscript[lab["F", 11.6], lab["I", 8.8]],      {1.2, 6.4}],
  Text[Subscript[bar[lab["F", 11.6]], lab["J", 8.8]],   {15.0, 6.4}],
  Text[Style[Row[{up["-", 10.8], Superscript[lab["\[Kappa]", 11.2], lab["AB", 8.6]], Subscript[up["\[CapitalDelta]", 11.2], rmS["\[CurlyEpsilon],L", 8.4]], up[",  -", 10.6], Subsuperscript[up["\[Delta]", 11.0], lab["J", 8.6], lab["I", 8.6]], Subscript[up["\[CapitalDelta]", 11.2], rmS["\[CurlyEpsilon],L", 8.4]]}], FontColor -> ctcol], {8.0, 3.0}]
}, PlotRange -> stdRange, ImageSize -> 220];

pStdE = Graphics[{
  stdTag["(e)"],
  wavySeg[{2.0, 8.6}, {6.2, 8.6}, 3, 0.30, Black],
  wavySeg[{6.2, 8.6}, {9.4, 11.2}, 3, 0.28, Black],
  wavySeg[{6.2, 8.6}, {9.4, 6.0}, 3, 0.28, Black],
  vtxDot[{6.2, 8.6}, Black, 0.27],
  wavySeg[{10.8, 8.6}, {13.4, 8.6}, 2, 0.28, Black],
  fermSeg[{15.8, 6.2}, {13.4, 8.6}, True, Black],
  fermSeg[{13.4, 8.6}, {15.8, 11.0}, True, Black],
  vtxDot[{13.4, 8.6}, Black, 0.27],
  Text[Row[{Superscript[lab["V", 11.2], up["3", 8.6]], up[",  ", 10.6], bar[lab["\[Lambda]", 11.2]], lab["V\[Lambda]", 11.2], up[",  \[PartialD]", 10.6], cghp, lab["V", 11.2], cgh}], {8.0, 3.0}]
}, PlotRange -> stdRange, ImageSize -> 220];

pStdF = Graphics[{
  stdTag["(f)"],
  wavySeg[{2.0, 8.6}, {6.0, 8.6}, 3, 0.30, Black],
  fermSeg[{9.4, 6.0}, {6.0, 8.6}, True, Black],
  fermSeg[{6.0, 8.6}, {9.4, 11.2}, True, Black],
  vtxDot[{6.0, 8.6}, Black, 0.27],
  bosSeg[{10.8, 8.6}, {13.4, 8.6}, False, Black],
  fermSeg[{13.4, 8.6}, {15.8, 11.0}, True, Black],
  fermSeg[{13.4, 8.6}, {15.8, 6.2}, True, Black],
  vtxDot[{13.4, 8.6}, Black, 0.27],
  Text[Row[{bar[lab["\[Psi]", 11.2]], lab["V\[Psi]", 11.2], up[",  ", 10.6], bar[lab["\[Phi]", 11.2]], lab["\[Lambda]\[Psi]", 11.2], up[",  ", 10.6], lab["D", 11.2], bar[lab["\[Phi]", 11.2]], lab["\[Phi]", 11.2]}], {8.0, 3.0}]
}, PlotRange -> stdRange, ImageSize -> 220];

pStdG = Graphics[{
  stdTag["(g)"],
  ghostSeg[{1.8, 9.2}, {5.6, 9.2}, True, ghostc],
  fermSeg[{8.8, 11.4}, {5.6, 9.2}, True, Black],
  conSeg[{5.6, 9.2}, {8.8, 7.0}],
  vtxDot[{5.6, 9.2}, Black, 0.27],
  Text[Superscript[lab["\[CurlyPhi]", 11.0], up[dag, 8.8]], {9.8, 6.8}],
  opVertex[{11.4, 10.4}, 0.48, opcol],
  fermSeg[{11.4, 10.4}, {14.8, 11.6}, False, Black],
  bosSeg[{11.4, 10.4}, {14.8, 9.2}, False, Black],
  cutEdge[{10.6, 6.8}, {15.6, 6.8}],
  Text[Row[{cgh, lab["\[CurlyPhi]", 11.2], Superscript[lab["\[CurlyPhi]", 11.2], up[dag, 8.6]], up[",  \[CircleTimes],  ", 10.6], Subscript[lab["K\:030c", 11.2], lab["\[CurlyEpsilon]", 8.6]]}], {8.0, 3.0}]
}, PlotRange -> stdRange, ImageSize -> 220];

pStdH = Graphics[{
  stdTag["(h)"],
  wavySeg[{2.0, 11.0}, {5.4, 8.6}, 3, 0.28, Black],
  wavySeg[{2.0, 6.2},  {5.4, 8.6}, 3, 0.28, Black],
  bosSeg[{8.8, 6.2},   {5.4, 8.6}, True, Black],
  bosSeg[{5.4, 8.6},   {8.8, 11.0}, True, Black],
  vtxDot[{5.4, 8.6}, Black, 0.27],
  bosSeg[{10.6, 8.6},  {13.4, 8.6}, False, Black],
  fermSeg[{13.4, 8.6}, {15.8, 11.0}, True, Black],
  fermSeg[{13.4, 8.6}, {15.8, 6.2}, True, Black],
  vtxDot[{13.4, 8.6}, Black, 0.27],
  Text[Row[{Superscript[lab["V", 11.2], up["4", 8.6]], up[",  ", 10.6], Superscript[lab["V", 11.2], up["2", 8.6]], bar[lab["\[Phi]", 11.2]], lab["\[Phi]", 11.2], up[",  ", 10.6], lab["W", 11.2], up[", ", 10.6], bar[lab["W", 11.2]]}], {8.0, 3.0}]
}, PlotRange -> stdRange, ImageSize -> 220];

figQstdRules = GraphicsGrid[{{pStdA, pStdB, pStdC, pStdD}, {pStdE, pStdF, pStdG, pStdH}}, Spacings -> {0, 0}];
exportBoth["fig_sec3_qstd_rules", figQstdRules, 560];

(* ==========================================================================
   4. fig_sec3_split_contraction.pdf
      4-panel visual evolution:
      (a) Q^GF_mid (t=1/2): <VV>=0, BF line active, transient <bar_lambda c'>
      (b) Q^GF_split (t=1, t'=0): pure P^hol + Gaussian contact P^ac
      (c) t' in (0,1): shrinking acyclic edge P^{ac,(t')} between 4D vertices
      (d) t' = 1: point-contact collapse delta^(4) P_{ac,0}^{(1)} fusing into C^2 vertex
   ========================================================================== *)
spRange = {{-1.0, 17.4}, {1.6, 14.4}};
spTag[s_] := Text[up[Style[s, Bold, FontSize -> 12.8]], {0.5, 13.0}];

pSpA = Graphics[{
  spTag["(a)"],
  Text[Subsuperscript[lab["Q", 11.8], rmS["mid", 8.8], rmS["GF", 8.6]], {13.6, 13.0}],
  wavySeg[{2.2, 10.4}, {14.2, 10.4}, 6, 0.28, mutec],
  killMark[{8.2, 10.4}, 0.42],
  holSeg[{14.2, 7.7}, {2.2, 7.7}, True],
  Text[cgh, {1.2, 7.7}], Text[Superscript[lab["V", 10.8], Row[{up[dag, 8.4], up["-", 8.4]}]], {15.6, 7.7}],
  fermSeg[{2.2, 5.2}, {8.2, 5.2}, False, ghostc],
  ghostSeg[{8.2, 5.2}, {14.2, 5.2}, True, ghostc],
  Text[bar[lab["\[Lambda]", 11.0]], {1.2, 5.2}], Text[cghp, {15.2, 5.2}],
  Text[Row[{up["\[LeftAngleBracket]", 10.6], lab["VV", 10.8], up["\[RightAngleBracket]=0,  \[LeftAngleBracket]", 10.6], bar[lab["\[Lambda]", 10.8]], cghp, Subscript[up["\[RightAngleBracket]", 10.6], up["1/2", 8.4]]}], {8.2, 2.8}]
}, PlotRange -> spRange, ImageSize -> 220];

pSpB = Graphics[{
  spTag["(b)"],
  Text[Subsuperscript[lab["Q", 11.8], rmS["split", 8.8], rmS["GF", 8.6]], {13.6, 13.0}],
  holSeg[{14.2, 9.8}, {2.2, 9.8}, True],
  vtxDot[{2.2, 9.8}, holcol, 0.24], vtxDot[{14.2, 9.8}, holcol, 0.24],
  Text[Style[Superscript[lab["P", 11.4], rmS["hol", 8.8]], FontColor -> holcol], {8.2, 11.2}],
  conSeg[{2.2, 6.5}, {14.2, 6.5}],
  vtxDot[{2.2, 6.5}, ctcol, 0.24], vtxDot[{14.2, 6.5}, ctcol, 0.24],
  Text[Style[Row[{Superscript[lab["P", 11.4], rmS["ac", 8.8]], up[" = ", 10.6], Subscript[up["\[CapitalDelta]", 11.0], rmS["\[CurlyEpsilon],L", 8.4]], Subscript[lab["P", 11.0], rmS["ac,0", 8.4]]}], FontColor -> ctcol], {8.2, 4.95}],
  Text[Row[{Subsuperscript[lab["P", 10.8], Row[{Subscript[lab["V", 9.2], up["+", 8.0]], up["\[Bullet]", 8.4]}], rmS["split", 8.2]], up[" = ", 10.6], Subsuperscript[lab["P", 10.8], Row[{lab["\[Phi]", 9.4], up["\[Bullet]", 8.4]}], rmS["split", 8.2]], up[" = 0", 10.6]}], {8.2, 2.7}]
}, PlotRange -> spRange, ImageSize -> 220];

pSpC = Graphics[{
  spTag["(c)"],
  Text[Row[{Superscript[lab["t", 11.6], up["\[Prime]", 9.6]], up[" \[Element] (0,1)", 10.6]}], {13.0, 13.0}],
  holSeg[{1.8, 10.8}, {5.2, 8.2}, True],
  holSeg[{1.8, 5.6},  {5.2, 8.2}, True],
  conSeg[{5.2, 8.2},  {11.2, 8.2}],
  holSeg[{11.2, 8.2}, {14.6, 10.8}, True],
  holSeg[{11.2, 8.2}, {14.6, 5.6}, True],
  vtxDot[{5.2, 8.2}, Black, 0.27], vtxDot[{11.2, 8.2}, Black, 0.27],
  {cutc, AbsoluteThickness[1.15], Arrowheads[0.038],
   Arrow[{{6.5, 9.5}, {7.9, 9.5}}],
   Arrow[{{9.9, 9.5}, {8.5, 9.5}}]},
  Text[lab["x", 11.0], {5.2, 6.7}], Text[lab["y", 11.0], {11.2, 6.7}],
  Text[Style[Row[{Superscript[lab["P", 11.2], Row[{rmS["ac,(", 8.4], Superscript[lab["t", 9.0], up["\[Prime]", 7.8]], rmS[")", 8.4]}]], up["(", 10.6], lab["x", 10.8], up["-", 10.6], lab["y", 10.8], up[")", 10.6]}], FontColor -> ctcol], {8.2, 2.8}]
}, PlotRange -> spRange, ImageSize -> 220];

pSpD = Graphics[{
  spTag["(d)"],
  Text[Style[Row[{Superscript[lab["t", 11.6], up["\[Prime]", 9.6]], up[" = 1", 10.8]}], FontColor -> holcol], {13.8, 13.0}],
  holSeg[{2.4, 11.0}, {8.2, 8.2}, True],
  holSeg[{2.4, 5.4},  {8.2, 8.2}, True],
  holSeg[{8.2, 8.2},  {14.0, 11.0}, True],
  holSeg[{8.2, 8.2},  {14.0, 5.4}, True],
  {EdgeForm[{ctcol, AbsoluteThickness[1.4]}], RGBColor[0.88, 0.93, 1.0], Disk[{8.2, 8.2}, 0.52]},
  vtxDot[{8.2, 8.2}, holcol, 0.28],
  Text[lab["x = y", 10.8], {8.2, 6.4}],
  Text[Style[Row[{Superscript[up["\[Delta]", 11.0], up["(4)", 8.4]], up["(", 10.4], lab["x", 10.6], up["-", 10.4], lab["y", 10.6], up[")", 10.4], Subsuperscript[lab["P", 11.0], rmS["ac,0", 8.4], up["(1)", 8.4]]}], FontColor -> holcol], {8.2, 2.8}]
}, PlotRange -> spRange, ImageSize -> 220];

figSplitContr = GraphicsGrid[{{pSpA, pSpB, pSpC, pSpD}}, Spacings -> {0, 0}];
exportBoth["fig_sec3_split_contraction", figSplitContr, 560];
