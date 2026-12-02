(* Generate publication-grade vector PDF Feynman-diagram atlases for Section 3.4
   (Single-Majorana + gamma_5 chiral gauge coupling BMHV regularization, zero sterile partners):
   1) fig_bmhv_matter_pure.pdf  : 6 panels (2x3) — pure-matter pairs phibar*psihat_+ & psihat_+*psihat_+
   2) fig_bmhv_matter_mixed.pdf : 12 panels (3x4) — mixed gauge-matter pairs phibar*fhat, psihat_+*fhat (g^2 & g*Wbar), fhat*fhat -> psihat_+*phibar, & W dropout
   3) fig_bmhv_matter_fullg.pdf : 8 panels (2x4) — full-g covariantization (all g^3 box/seagull/f^(2) classes summing to +5/4 = 1 + 1/4, g>=4 dropout, & U_pt Wilson-line dressing)
*)

here = DirectoryName[$InputFileName];
artDir = ParentDirectory[here];
SetDirectory[here];

font   = "STIXGeneral";
ghostc = RGBColor[0.10, 0.16, 0.42];
cutc   = RGBColor[0.74, 0.13, 0.16];
opcol  = RGBColor[0.10, 0.14, 0.24];
ctcol  = RGBColor[0.14, 0.30, 0.68];
scacol = RGBColor[0.06, 0.44, 0.34];
xicol  = RGBColor[0.48, 0.14, 0.56];

lab[x_, sz_:13.0] := Style[x, FontFamily -> font, FontSlant -> Italic, FontSize -> sz];
up[x_, sz_:12.4]  := Style[x, FontFamily -> font, FontSlant -> Plain,  FontSize -> sz];
rmS[x_]           := Style[x, FontFamily -> font, FontSlant -> Plain,  FontSize -> 9.2];
bar[x_]           := OverBar[x];

(* Non-PUA Unicode mathematical symbols *)
cgh    = up[FromCharacterCode[16^^1D520], 13.0];
calO   = up[FromCharacterCode[16^^1D4AA], 12.0];
calU   = lab["U", 12.0];
nablaU = up[FromCharacterCode[16^^2207], 11.4];
rarw   = up[" " <> FromCharacterCode[16^^2192] <> " ", 10.6];

cC     = Superscript[cgh, lab["C", 9.2]];
cE     = Superscript[cgh, lab["E", 9.2]];
lbar   = bar[lab["\[Lambda]", 12.6]];
lbarC  = Superscript[lbar, lab["C", 9.2]];
lbarD  = Superscript[lbar, lab["D", 9.2]];
lbarE  = Superscript[lbar, lab["E", 9.2]];
fhat   = Subscript[Overscript[lab["f", 12.6], up["^", 8.6]], up["++", 9.0]];
fpp2   = Superscript[Subscript[lab["f", 12.0], up["++", 8.8]], up["(2)", 8.4]];
phib   = bar[lab["\[CurlyPhi]", 12.6]];
phibI  = Subscript[phib, lab["I", 9.0]];
phibK  = Subscript[phib, lab["K", 9.0]];
phibL  = Subscript[phib, lab["L", 9.0]];
psih   = Subscript[Overscript[lab["\[Psi]", 12.6], up["^", 8.6]], up["+", 9.0]];
psihJ  = Superscript[psih, lab["J", 9.0]];
psihK  = Superscript[psih, lab["K", 9.0]];
VpE    = Subsuperscript[lab["V", 12.2], up["+", 8.8], lab["E", 9.0]];
WbarS  = bar[lab["W", 11.6]];
Slc    = Subscript[lab["S", 11.4], Row[{lab["\[Lambda]", 8.8], Superscript[up[FromCharacterCode[16^^1D520], 9.2], up["\[Prime]", 8.2]]}]];

r1S    = Subscript[lab["r", 10.8], rmS["1"]];
r2S    = Subscript[lab["r", 10.8], rmS["2"]];
R1S    = Subscript[lab["R", 10.8], rmS["1"]];
Rb1S   = Subscript[bar[lab["R", 10.8]], rmS["1"]];
Y1S    = Subscript[lab["Y", 10.8], rmS["1"]];
Y2S    = Subscript[lab["Y", 10.8], rmS["2"]];
tA     = Subscript[lab["t", 10.8], lab["A", 8.6]];
tB     = Subscript[lab["t", 10.8], lab["B", 8.6]];
tE     = Subscript[lab["t", 10.8], lab["E", 8.6]];
tF     = Subscript[lab["t", 10.8], lab["F", 8.6]];

SdObrc = Style[Row[{up["{", 10.4], Subscript[lab["S", 10.6], lab["d", 8.4]], up[",", 10.2], calO, Subscript[up["}", 10.4], lab["d", 8.4]]}], FontColor -> cutc];
DSlbl  = Style[Subscript[up["\[CapitalDelta]", 11.2], rmS["SUSY"]], FontColor -> cutc];
DS2lbl = Style[Subsuperscript[up["\[CapitalDelta]", 11.0], rmS["SUSY"], up["(2)", 8.0]], FontColor -> cutc];
DS3lbl = Style[Subsuperscript[up["\[CapitalDelta]", 11.0], rmS["SUSY"], up["(3)", 8.0]], FontColor -> cutc];
DBlbl  = Style[Subscript[up["\[CapitalDelta]", 11.2], rmS["BRST"]], FontColor -> ctcol];

(* Geometric drawing primitives *)
cutEdge[p1_, p2_, col_:cutc] := Module[{u = Normalize[p2 - p1], n, mid = (p1 + p2)/2, sep = 0.18, gap = 0.40, sl = 0.64},
  n = {-u[[2]], u[[1]]};
  {
    col, CapForm["Butt"], AbsoluteThickness[1.22],
    Line[{p1 + sep n, mid - gap u + sep n}],
    Line[{p1 - sep n, mid - gap u - sep n}],
    Line[{mid + gap u + sep n, p2 + sep n}],
    Line[{mid + gap u - sep n, p2 - sep n}],
    CapForm["Round"], AbsoluteThickness[1.50],
    Line[{mid - 0.34 u - sl n, mid - 0.04 u + sl n}],
    Line[{mid + 0.04 u - sl n, mid + 0.34 u + sl n}]
  }
];

opVertex[pos_, r_:0.58, col_:opcol] := Module[{d = r / Sqrt[2]},
  {
    {EdgeForm[{col, AbsoluteThickness[1.35]}], White, Disk[pos, r]},
    {col, CapForm["Butt"], AbsoluteThickness[1.15],
     Line[{pos + {-d, -d}, pos + {d, d}}],
     Line[{pos + {-d, d}, pos + {d, -d}}]}
  }
];

insDisk[pos_, r_:0.42, col_:cutc] := {
  {EdgeForm[{col, AbsoluteThickness[1.30]}], RGBColor[0.98, 0.91, 0.91], Disk[pos, r]}
};

wavySeg[p1_, p2_, ncyc_:4, amp_:0.33] := Module[{u = Normalize[p2 - p1], n, len = Norm[p2 - p1], pts},
  n = {-u[[2]], u[[1]]};
  pts = Table[p1 + s len u + amp Sin[2 Pi ncyc s] n, {s, 0, 1, 1/(24 ncyc)}];
  {Black, AbsoluteThickness[1.25], Line[pts]}
];

fermSeg[p1_, p2_, arrow_:False] := Module[{mid = (p1 + p2)/2, u = Normalize[p2 - p1], n},
  n = {-u[[2]], u[[1]]};
  {
    Black, AbsoluteThickness[1.28], Line[{p1, p2}],
    If[arrow, {Black, Polygon[{mid + 0.34 u, mid - 0.26 u + 0.22 n, mid - 0.26 u - 0.22 n}]}, {}]
  }
];

scaSeg[p1_, p2_] := {
  scacol, AbsoluteDashing[{4.2, 2.6}], AbsoluteThickness[1.28], Line[{p1, p2}]
};

ghostSeg[p1_, p2_, arrow_:True] := Module[{mid = (p1 + p2)/2, u = Normalize[p2 - p1], n, ndots},
  n = {-u[[2]], u[[1]]};
  ndots = Max[4, Round[Norm[p2 - p1]/0.52]];
  {
    ghostc,
    Disk[#, 0.11] & /@ Table[p1 + s (p2 - p1), {s, 0, 1, 1/ndots}],
    If[arrow, {Polygon[{mid + 0.34 u, mid - 0.26 u + 0.22 n, mid - 0.26 u - 0.22 n}]}, {}]
  }
];

xiStub[vpos_, dir_, len_:2.10, r0_:0.32] := Module[{u = Normalize[dir], p0, p1},
  p0 = vpos + r0 u;
  p1 = vpos + (r0 + len) u;
  {
    {xicol, AbsoluteDashing[{3.6, 2.4}], AbsoluteThickness[1.30], Line[{p1, p0}]},
    {xicol, Disk[p1, 0.21]},
    Text[Style[lab["\[Xi]", 12.0], FontColor -> xicol], p1 + 0.80 u]
  }
];

pRange = {{0.4, 23.6}, {2.0, 17.6}};
O0 = {6.5, 10.2}; T1 = {13.2, 14.2}; T2 = {13.2, 6.2};
D1 = {10.4, 14.2}; D2 = {14.6, 14.2};
B0 = {6.1, 10.2}; B1 = {11.2, 14.5}; B2 = {15.4, 10.2}; B3 = {11.2, 5.9};

pTag[s_] := Text[up[Style[s, Bold, FontSize -> 12.8]], {2.1, 16.0}];
pBot[e_] := Text[e, {12.2, 3.0}];

(* ==========================================================================
   1. fig_bmhv_matter_pure.pdf: 6-panel pure-matter BMHV diagram atlas (2x3)
   ========================================================================== *)
pureSz = 365;

mpA1 = Graphics[{
  fermSeg[O0, D1, False], cutEdge[D1, D2, cutc], scaSeg[O0, T2], fermSeg[D2, T2, False],
  fermSeg[D2, {19.4, 15.1}, False], fermSeg[T2, {19.4, 5.1}, False],
  opVertex[O0, 0.58, opcol], {Black, Disk[D1, 0.30], Disk[D2, 0.30], Disk[T2, 0.30]},
  xiStub[D1, {-0.38, 0.92}, 1.90, 0.30],
  pTag["(a1)"], Text[Row[{phibI, psihJ}], O0 - {2.7, 0}],
  Text[DS3lbl, {12.7, 15.9}], Text[Y2S, T2 + {0, -1.35}],
  Text[lbarC, {21.0, 15.2}], Text[lbarE, {21.0, 5.0}],
  pBot[Style[up["non-cov : \[Minus]1", 11.0], FontColor -> cutc]]
}, PlotRange -> pRange, ImageSize -> pureSz];

mpA2 = Graphics[{
  scaSeg[O0, T1], fermSeg[O0, {10.4, 6.2}, False], cutEdge[{10.4, 6.2}, {14.6, 6.2}, ctcol],
  fermSeg[T1, {14.6, 6.2}, False],
  fermSeg[T1, {19.4, 15.1}, False], ghostSeg[{14.6, 6.2}, {19.4, 5.1}, True],
  opVertex[O0, 0.58, opcol], {Black, Disk[T1, 0.30], Disk[{10.4, 6.2}, 0.30], Disk[{14.6, 6.2}, 0.30]},
  pTag["(a2)"], Text[Row[{phibI, psihJ}], O0 - {2.7, 0}],
  Text[Y2S, T1 + {0, 1.35}], Text[DBlbl, {12.5, 4.55}],
  Text[lbarC, {21.0, 15.2}], Text[cE, {20.9, 5.0}],
  pBot[Style[Row[{R1S, up[": non-cov +1, cov +1", 10.8]}], FontColor -> ctcol]]
}, PlotRange -> pRange, ImageSize -> pureSz];

mpA3 = Graphics[{
  fermSeg[O0, D1, False], cutEdge[D1, D2, ctcol], scaSeg[O0, T2], fermSeg[D2, T2, False],
  ghostSeg[D2, {19.4, 15.1}, True], fermSeg[T2, {19.4, 5.1}, False],
  opVertex[O0, 0.58, opcol], {Black, Disk[D1, 0.30], Disk[D2, 0.30], Disk[T2, 0.30]},
  pTag["(a3)"], Text[Row[{phibI, psihJ}], O0 - {2.7, 0}],
  Text[DBlbl, {12.5, 15.85}], Text[Y2S, T2 + {0, -1.35}],
  Text[cC, {20.9, 15.2}], Text[lbarE, {21.0, 5.0}],
  pBot[Style[Row[{Rb1S, up[": \[Minus]1 + 1 = 0, cov +1", 10.8]}], FontColor -> ctcol]]
}, PlotRange -> pRange, ImageSize -> pureSz];

mpB1 = Graphics[{
  fermSeg[B0, {9.2, 13.0}, False], cutEdge[{9.2, 13.0}, {12.6, 14.5}, cutc],
  scaSeg[{12.6, 14.5}, B2], fermSeg[B2, B3, False], fermSeg[B0, B3, False],
  fermSeg[B2, {19.6, 11.8}, False], scaSeg[B3, {19.4, 5.2}],
  opVertex[B0, 0.58, opcol], {Black, Disk[{9.2, 13.0}, 0.28], Disk[{12.6, 14.5}, 0.28], Disk[B2, 0.30], Disk[B3, 0.30]},
  xiStub[{9.2, 13.0}, {-0.45, 0.89}, 1.85, 0.28],
  pTag["(b1)"], Text[Row[{psih, psih}], B0 - {2.4, 0}],
  Text[DS2lbl, {11.6, 16.0}], Text[Y2S, B2 + {0.5, 1.35}], Text[WbarS, B3 + {-0.2, -1.35}],
  Text[lbarE, {21.2, 11.9}], Text[phibK, {21.0, 5.1}],
  pBot[Row[{up["cov box : ", 10.6], r1S, up[",  1\[Minus]", 10.6], r1S, up["\[Minus]", 10.6], r2S}]]
}, PlotRange -> pRange, ImageSize -> pureSz];

mpB2 = Graphics[{
  fermSeg[O0, D1, False], cutEdge[D1, D2, cutc], fermSeg[O0, T2, False], scaSeg[D2, T2],
  fermSeg[D2, {19.4, 15.1}, False], scaSeg[T2, {19.4, 5.1}],
  opVertex[O0, 0.58, opcol], {Black, Disk[D1, 0.30], Disk[D2, 0.30], Disk[T2, 0.30]},
  xiStub[D1, {-0.38, 0.92}, 1.90, 0.30],
  pTag["(b2)"], Text[Row[{psih, psih}], O0 - {2.4, 0}],
  Text[DS3lbl, {12.7, 15.9}], Text[WbarS, T2 + {0, -1.35}],
  Text[lbarE, {21.0, 15.2}], Text[phibK, {21.0, 5.0}],
  pBot[Style[Row[{up["non-cov : \[Minus](1\[Minus]", 10.5], r1S, up["), \[Minus](", 10.5], r1S, up["+", 10.5], r2S, up[")", 10.5]}], FontColor -> cutc]]
}, PlotRange -> pRange, ImageSize -> pureSz];

mpB3 = Graphics[{
  fermSeg[O0, D1, False], cutEdge[D1, D2, ctcol], fermSeg[O0, T2, False], fermSeg[D2, T2, False],
  ghostSeg[D2, {19.4, 15.1}, True], scaSeg[T2, {19.4, 5.1}],
  opVertex[O0, 0.58, opcol], {Black, Disk[D1, 0.30], Disk[D2, 0.30], Disk[T2, 0.30]},
  pTag["(b3)"], Text[Row[{psih, psih}], O0 - {2.4, 0}],
  Text[DBlbl, {12.5, 15.85}], Text[WbarS, T2 + {0, -1.35}],
  Text[cE, {20.9, 15.2}], Text[phibK, {21.0, 5.0}],
  pBot[Style[Row[{up["cov +(1\[Minus]", 10.5], r1S, up[")", 10.5], rarw, r1S, up["+(1\[Minus]", 10.5], r1S, up[")=1", 10.5]}], FontColor -> ctcol]]
}, PlotRange -> pRange, ImageSize -> pureSz];

gridMatterPure = GraphicsGrid[{{mpA1, mpA2, mpA3}, {mpB1, mpB2, mpB3}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_bmhv_matter_pure.pdf"}], gridMatterPure];
Export[FileNameJoin[{here, "preview_bmhv_matter_pure.png"}], gridMatterPure, ImageResolution -> 170, Background -> White];

(* ==========================================================================
   2. fig_bmhv_matter_mixed.pdf: 12-panel mixed gauge-matter & curvature atlas (3x4)
   ========================================================================== *)
mixSz = 278;

mmA1 = Graphics[{
  scaSeg[O0, T1], cutEdge[O0, T2, cutc], wavySeg[T1, T2, 4, 0.32],
  scaSeg[T1, {19.4, 15.1}], fermSeg[T2, {19.4, 5.1}, False],
  opVertex[O0, 0.58, opcol], xiStub[O0, {-0.55, 0.84}, 2.05, 0.58],
  {Black, Disk[T1, 0.30], Disk[T2, 0.30]},
  pTag["(a1)"], Text[Row[{phib, fhat}], O0 - {2.3, 0}], Text[SdObrc, {9.2, 5.8}],
  Text[phibK, {21.0, 15.2}], Text[lbarE, {21.0, 5.0}],
  pBot[Row[{up["gg\[Minus]sg (", 10.4], up["i", 10.4], tF, lab["C", 10.6], up[" : 1)", 10.4]}]]
}, PlotRange -> pRange, ImageSize -> mixSz];

mmA2 = Graphics[{
  scaSeg[O0, T1], cutEdge[O0, T2, cutc], fermSeg[T1, T2, False],
  fermSeg[T1, {19.4, 15.1}, False], scaSeg[T2, {19.4, 5.1}],
  opVertex[O0, 0.58, opcol], xiStub[O0, {-0.55, 0.84}, 2.05, 0.58],
  {Black, Disk[T1, 0.30], Disk[T2, 0.30]},
  pTag["(a2)"], Text[Row[{phib, fhat}], O0 - {2.3, 0}], Text[SdObrc, {9.2, 5.8}],
  Text[lbarE, {21.0, 15.2}], Text[phibK, {21.0, 5.0}],
  pBot[Row[{Y1S, Y2S, up[" (", 10.4], tE, tB, up[" : ", 10.4], r1S, up[")", 10.4]}]]
}, PlotRange -> pRange, ImageSize -> mixSz];

mmA3 = Graphics[{
  scaSeg[O0, T1], wavySeg[O0, {10.4, 6.2}, 3, 0.30], cutEdge[{10.4, 6.2}, {14.6, 6.2}, cutc],
  fermSeg[T1, {14.6, 6.2}, False],
  fermSeg[T1, {19.4, 15.1}, False], scaSeg[{14.6, 6.2}, {19.4, 5.1}],
  opVertex[O0, 0.58, opcol], {Black, Disk[T1, 0.30], Disk[{10.4, 6.2}, 0.28], Disk[{14.6, 6.2}, 0.28]},
  xiStub[{10.4, 6.2}, {-0.92, -0.38}, 1.85, 0.28],
  pTag["(a3)"], Text[Row[{phib, fhat}], O0 - {2.3, 0}], Text[DS3lbl, {12.3, 7.8}],
  Text[lbarE, {21.0, 15.2}], Text[phibK, {21.0, 5.0}],
  pBot[Row[{DSlbl, up[" ", 10.2], Y2S, up[" : 1\[Minus]", 10.4], r1S, rarw, up["1", 10.4]}]]
}, PlotRange -> pRange, ImageSize -> mixSz];

mmA4 = Graphics[{
  cutEdge[O0, T1, cutc], wavySeg[O0, T2, 4, 0.32], fermSeg[T1, T2, False],
  scaSeg[T1, {19.4, 15.1}], fermSeg[T2, {19.4, 5.1}, False],
  opVertex[O0, 0.58, opcol], xiStub[O0, {-0.55, 0.84}, 2.05, 0.58],
  {Black, Disk[T1, 0.30], Disk[T2, 0.30]},
  pTag["(a4)"], Text[Row[{fhat, fhat}], O0 - {2.4, 0}], Text[SdObrc, {9.2, 13.9}],
  Text[phibL, {21.0, 15.2}], Text[psihK, {21.0, 5.0}],
  pBot[Row[{up["Pg\[Minus]", 10.4], Y1S, up[" (", 10.4], tA, tB, up[" : ", 10.4], r1S, up[")", 10.4]}]]
}, PlotRange -> pRange, ImageSize -> mixSz];

mmB1 = Graphics[{
  cutEdge[O0, T1, cutc], wavySeg[O0, T2, 4, 0.32], scaSeg[T1, T2],
  fermSeg[T1, {19.4, 15.1}, False], scaSeg[T2, {19.4, 5.1}],
  opVertex[O0, 0.58, opcol], xiStub[O0, {-0.55, 0.84}, 2.05, 0.58],
  {Black, Disk[T1, 0.30], Disk[T2, 0.30]},
  pTag["(b1)"], Text[Row[{fhat, fhat}], O0 - {2.4, 0}],
  Text[psihK, {21.0, 15.2}], Text[phibL, {21.0, 5.0}],
  pBot[Row[{up["sg\[Minus]", 10.2], Y1S, up[" + ", 10.2], DSlbl, up[" : (1\[Minus]", 10.2], r1S, up["\[Minus]", 10.2], r2S, up[")+", 10.2], r2S}]]
}, PlotRange -> pRange, ImageSize -> mixSz];

mmB2 = Graphics[{
  fermSeg[O0, D1, False], cutEdge[D1, D2, ctcol], wavySeg[O0, T2, 4, 0.32], fermSeg[D2, T2, False],
  ghostSeg[D2, {19.4, 15.1}, True], fermSeg[T2, {19.4, 5.1}, False],
  opVertex[O0, 0.58, opcol], {Black, Disk[D1, 0.28], Disk[D2, 0.28], Disk[T2, 0.30]},
  pTag["(b2)"], Text[Row[{psih, fhat}], O0 - {2.3, 0}], Text[DBlbl, {12.5, 15.85}],
  Text[cE, {20.9, 15.2}], Text[psihK, {21.0, 5.0}],
  pBot[Row[{Y1S, Y2S, up[" + ", 10.2], DBlbl, up[" : ", 10.2], r1S, up["+(1\[Minus]", 10.2], r1S, up[")=1", 10.2]}]]
}, PlotRange -> pRange, ImageSize -> mixSz];

mmB3 = Graphics[{
  fermSeg[O0, T1, False], cutEdge[O0, T2, cutc], wavySeg[T1, T2, 4, 0.32],
  fermSeg[T1, {19.4, 15.1}, False], fermSeg[T2, {19.4, 5.1}, False],
  opVertex[O0, 0.58, opcol], xiStub[O0, {-0.55, -0.84}, 2.05, 0.58],
  {Black, Disk[T1, 0.30], Disk[T2, 0.30]},
  pTag["(b3)"], Text[Row[{psih, fhat}], O0 - {2.3, 0}], Text[SdObrc, {9.4, 5.8}],
  Text[psihK, {21.0, 15.2}], Text[lbarE, {21.0, 5.0}],
  pBot[Row[{up["Pg\[Minus]gg + ", 10.0], DBlbl, up[" : (", 10.0], r1S, up["+", 10.0], r2S, up[")+(1\[Minus]", 10.0], r1S, up["\[Minus]", 10.0], r2S, up[")/2", 10.0]}]]
}, PlotRange -> pRange, ImageSize -> mixSz];

mmB4 = Graphics[{
  fermSeg[B0, {9.2, 13.0}, False], cutEdge[{9.2, 13.0}, {12.6, 14.5}, ctcol],
  ghostSeg[{12.6, 14.5}, B2, True], fermSeg[B2, B3, False], wavySeg[B0, B3, 4, 0.30],
  fermSeg[{12.6, 14.5}, {19.4, 15.3}, False], fermSeg[B3, {19.4, 5.1}, False],
  opVertex[B0, 0.58, opcol], {Black, Disk[{9.2, 13.0}, 0.28], Disk[{12.6, 14.5}, 0.28], Disk[B3, 0.30]},
  insDisk[B2, 0.42, cutc], xiStub[B2, {0.95, 0.30}, 1.80, 0.42],
  pTag["(b4)"], Text[Row[{psih, fhat}], B0 - {2.3, 0}],
  Text[DBlbl, {10.6, 15.85}], Text[Style[Slc, FontColor -> cutc], B2 + {0.3, -1.45}],
  Text[psihK, {21.0, 15.4}], Text[lbarE, {21.0, 5.0}],
  pBot[Row[{up["2", 10.2], r2S, up["(1\[Minus]", 10.2], r1S, up["\[Minus]", 10.2], r2S, up[")", 10.2], rarw, up["+(1\[Minus]", 10.2], r1S, up["\[Minus]", 10.2], r2S, up[")/2", 10.2]}]]
}, PlotRange -> pRange, ImageSize -> mixSz];

mmC1 = Graphics[{
  fermSeg[O0, T1, False], cutEdge[O0, T2, cutc], fermSeg[T1, T2, False],
  scaSeg[T1, {19.4, 15.1}], scaSeg[T2, {19.4, 5.1}],
  opVertex[O0, 0.58, opcol], xiStub[O0, {-0.55, -0.84}, 2.05, 0.58],
  {Black, Disk[T1, 0.30], Disk[T2, 0.30]},
  pTag["(c1)"], Text[Row[{psih, fhat}], O0 - {2.3, 0}], Text[WbarS, T1 + {0, 1.35}],
  Text[phibK, {21.0, 15.2}], Text[phibL, {21.0, 5.0}],
  pBot[Row[{SdObrc, up[" ", 10.2], WbarS, up["\[Minus]", 10.2], Y1S, up[" : ", 10.4], r1S}]]
}, PlotRange -> pRange, ImageSize -> mixSz];

mmC2 = Graphics[{
  fermSeg[O0, T1, False], wavySeg[O0, {10.4, 6.2}, 3, 0.30], cutEdge[{10.4, 6.2}, {14.6, 6.2}, cutc],
  fermSeg[T1, {14.6, 6.2}, False],
  scaSeg[T1, {19.4, 15.1}], scaSeg[{14.6, 6.2}, {19.4, 5.1}],
  opVertex[O0, 0.58, opcol], {Black, Disk[T1, 0.30], Disk[{10.4, 6.2}, 0.28], Disk[{14.6, 6.2}, 0.28]},
  xiStub[{10.4, 6.2}, {-0.92, -0.38}, 1.85, 0.28],
  pTag["(c2)"], Text[Row[{psih, fhat}], O0 - {2.3, 0}], Text[DS3lbl, {12.3, 7.8}], Text[WbarS, T1 + {0, 1.35}],
  Text[phibK, {21.0, 15.2}], Text[phibL, {21.0, 5.0}],
  pBot[Row[{DS3lbl, up[" ", 10.2], WbarS, up[" : ", 10.4], r2S}]]
}, PlotRange -> pRange, ImageSize -> mixSz];

mmC3 = Graphics[{
  fermSeg[B0, {9.2, 13.0}, False], cutEdge[{9.2, 13.0}, {12.6, 14.5}, cutc],
  scaSeg[{12.6, 14.5}, B2], scaSeg[B2, B3], wavySeg[B0, B3, 4, 0.30],
  scaSeg[B2, {19.6, 11.8}], scaSeg[B3, {19.4, 5.2}],
  opVertex[B0, 0.58, opcol], {Black, Disk[{9.2, 13.0}, 0.28], Disk[{12.6, 14.5}, 0.28], Disk[B2, 0.30], Disk[B3, 0.30]},
  xiStub[{9.2, 13.0}, {-0.45, 0.89}, 1.85, 0.28],
  pTag["(c3)"], Text[Row[{psih, fhat}], B0 - {2.3, 0}], Text[DS2lbl, {11.6, 16.0}], Text[WbarS, B2 + {0.5, 1.35}],
  Text[phibK, {21.2, 11.9}], Text[phibL, {21.0, 5.1}],
  pBot[Row[{DS2lbl, up[" box : 1\[Minus]", 10.2], r1S, up["\[Minus]", 10.2], r2S, rarw, up["1", 10.2]}]]
}, PlotRange -> pRange, ImageSize -> mixSz];

mmC4 = Graphics[{
  fermSeg[O0, T1, False], wavySeg[O0, T2, 4, 0.32], scaSeg[T1, T2],
  fermSeg[T1, {19.4, 15.1}, False], fermSeg[T2, {19.4, 5.1}, False],
  opVertex[O0, 0.58, opcol], {Black, Disk[T1, 0.30], Disk[T2, 0.30]},
  {cutc, AbsoluteThickness[1.75], Line[{{12.0, 13.0}, {14.4, 15.4}}], Line[{{12.0, 15.4}, {14.4, 13.0}}]},
  pTag["(c4)"], Text[Row[{psih, fhat}], O0 - {2.3, 0}], Text[lab["W(\[CurlyPhi])", 11.4], T1 + {0, 1.55}],
  pBot[Style[up["chiral W(\[CurlyPhi]) : 0 (zero hat pole)", 10.4], FontColor -> cutc]]
}, PlotRange -> pRange, ImageSize -> mixSz];

gridMatterMixed = GraphicsGrid[{{mmA1, mmA2, mmA3, mmA4}, {mmB1, mmB2, mmB3, mmB4}, {mmC1, mmC2, mmC3, mmC4}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_bmhv_matter_mixed.pdf"}], gridMatterMixed];
Export[FileNameJoin[{here, "preview_bmhv_matter_mixed.png"}], gridMatterMixed, ImageResolution -> 170, Background -> White];

(* ==========================================================================
   3. fig_bmhv_matter_fullg.pdf: 8-panel all-orders-in-g covariantization atlas (2x4)
   ========================================================================== *)
fgSz = 278;

fgA1 = Graphics[{
  scaSeg[B0, B1], fermSeg[B1, B2, False], fermSeg[B2, B3, False], cutEdge[B0, B3, cutc],
  wavySeg[B1, {19.6, 15.3}, 4, 0.30], fermSeg[B2, {20.0, 10.2}, False], scaSeg[B3, {19.6, 5.1}],
  opVertex[B0, 0.58, opcol], xiStub[B0, {-0.58, -0.82}, 2.05, 0.58],
  {Black, Disk[B1, 0.30], Disk[B2, 0.30], Disk[B3, 0.30]},
  pTag["(a1)"], Text[Row[{phib, fhat}], B0 - {2.2, 0}],
  Text[VpE, {21.2, 15.4}], Text[lbarD, {21.4, 10.2}], Text[phibK, {21.2, 5.0}],
  pBot[Row[{up["Pg/sg + ", 10.2], Y1S, Y2S, up[" : +1/6 + 1/12 = +1/4", 10.2]}]]
}, PlotRange -> pRange, ImageSize -> fgSz];

fgA2 = Graphics[{
  scaSeg[B0, B1], fermSeg[B1, B2, False], fermSeg[B2, B3, False], cutEdge[B0, B3, cutc],
  scaSeg[B1, {19.6, 15.3}], wavySeg[B2, {20.0, 10.2}, 4, 0.30], fermSeg[B3, {19.6, 5.1}, False],
  opVertex[B0, 0.58, opcol], xiStub[B0, {-0.58, -0.82}, 2.05, 0.58],
  {Black, Disk[B1, 0.30], Disk[B2, 0.30], Disk[B3, 0.30]},
  pTag["(a2)"], Text[Row[{phib, fhat}], B0 - {2.2, 0}],
  Text[phibK, {21.2, 15.4}], Text[VpE, {21.4, 10.2}], Text[lbarD, {21.2, 5.0}],
  pBot[Row[{up["gg + ", 10.4], Y1S, Y2S, up[" box : +1/12", 10.4]}]]
}, PlotRange -> pRange, ImageSize -> fgSz];

fgA3 = Graphics[{
  scaSeg[O0, T1], cutEdge[O0, T2, cutc], wavySeg[T1, T2, 4, 0.32],
  scaSeg[T1, {19.4, 15.6}], wavySeg[T1, {19.8, 11.4}, 3, 0.28], fermSeg[T2, {19.4, 5.1}, False],
  opVertex[O0, 0.58, opcol], xiStub[O0, {-0.55, -0.84}, 2.05, 0.58],
  {Black, Disk[T1, 0.32], Disk[T2, 0.30]},
  pTag["(a3)"], Text[Row[{phib, fhat}], O0 - {2.3, 0}],
  Text[phibK, {21.0, 15.6}], Text[VpE, {21.3, 11.4}], Text[lbarD, {21.0, 5.0}],
  pBot[up["gg + seagull : +3/8", 10.6]]
}, PlotRange -> pRange, ImageSize -> fgSz];

fgA4 = Graphics[{
  scaSeg[B0, B1], wavySeg[B1, B2, 4, 0.30], wavySeg[B2, B3, 4, 0.30], cutEdge[B0, B3, cutc],
  scaSeg[B1, {19.6, 15.3}], wavySeg[B2, {20.0, 10.2}, 4, 0.30], fermSeg[B3, {19.6, 5.1}, False],
  opVertex[B0, 0.58, opcol], xiStub[B0, {-0.58, -0.82}, 2.05, 0.58],
  {Black, Disk[B1, 0.30], Disk[B2, 0.30], Disk[B3, 0.30]},
  pTag["(a4)"], Text[Row[{phib, fhat}], B0 - {2.2, 0}],
  Text[phibK, {21.2, 15.4}], Text[VpE, {21.4, 10.2}], Text[lbarD, {21.2, 5.0}],
  pBot[up["gg/3g\[Minus]gg\[Minus]sg : \[Minus]1/8 \[Minus] 1/8 = \[Minus]1/4", 10.0]]
}, PlotRange -> pRange, ImageSize -> fgSz];

fgB1 = Graphics[{
  scaSeg[O0, T1], cutEdge[O0, T2, cutc], wavySeg[T1, T2, 4, 0.32],
  wavySeg[O0, {11.6, 16.0}, 3, 0.28],
  scaSeg[T1, {19.4, 15.1}], fermSeg[T2, {19.4, 5.1}, False],
  opVertex[O0, 0.58, opcol], xiStub[O0, {-0.55, -0.84}, 2.05, 0.58],
  {Black, Disk[T1, 0.30], Disk[T2, 0.30]},
  pTag["(b1)"], Text[Row[{phib, fpp2}], O0 - {2.4, 0}], Text[VpE, {13.1, 16.2}],
  Text[phibK, {21.0, 15.2}], Text[lbarD, {21.0, 5.0}],
  pBot[Row[{Overscript[lab["V", 10.4], up["^", 7.8]], up[" / ", 10.2], fpp2, up[" (gg+3g) : +1/4+3/8 = +5/8", 10.0]}]]
}, PlotRange -> pRange, ImageSize -> fgSz];

fgB2 = Graphics[{
  scaSeg[B0, B1], fermSeg[B1, B2, False], cutEdge[B2, B3, cutc], wavySeg[B0, B3, 4, 0.30],
  fermSeg[B1, {19.6, 15.3}, False], scaSeg[B2, {20.0, 10.2}], wavySeg[B3, {19.6, 5.1}, 4, 0.30],
  opVertex[B0, 0.58, opcol], {Black, Disk[B1, 0.30], Disk[B2, 0.28], Disk[B3, 0.28]},
  xiStub[B3, {-0.90, -0.44}, 1.85, 0.28],
  pTag["(b2)"], Text[Row[{phib, fhat}], B0 - {2.2, 0}], Text[DS3lbl, {15.1, 7.6}],
  Text[lbarD, {21.2, 15.4}], Text[phibK, {21.4, 10.2}], Text[VpE, {21.2, 5.0}],
  pBot[Row[{DS3lbl, up[" boxes (Pg+sg+3g) : \[Minus]1/12", 10.1]}]]
}, PlotRange -> pRange, ImageSize -> fgSz];

fgB3 = Graphics[{
  scaSeg[O0, T1], wavySeg[O0, {10.4, 6.2}, 3, 0.30], cutEdge[{10.4, 6.2}, {14.6, 6.2}, cutc],
  fermSeg[T1, {14.6, 6.2}, False], wavySeg[O0, {11.6, 16.0}, 3, 0.28],
  fermSeg[T1, {19.4, 15.1}, False], scaSeg[{14.6, 6.2}, {19.4, 5.1}],
  opVertex[O0, 0.58, opcol], {Black, Disk[T1, 0.30], Disk[{10.4, 6.2}, 0.28], Disk[{14.6, 6.2}, 0.28]},
  xiStub[{10.4, 6.2}, {-0.92, -0.38}, 1.85, 0.28],
  pTag["(b3)"], Text[Row[{phib, fpp2}], O0 - {2.4, 0}], Text[VpE, {13.1, 16.2}], Text[DS3lbl, {12.3, 7.8}],
  Text[lbarD, {21.0, 15.2}], Text[phibK, {21.0, 5.0}],
  pBot[Row[{DS3lbl, up[" ", 10.2], fpp2, up[" : +1/4  (sum = +5/4)", 10.2]}]]
}, PlotRange -> pRange, ImageSize -> fgSz];

fgB4 = Graphics[{
  {ctcol, AbsoluteThickness[2.1], Line[{{4.2, 10.2}, {18.6, 10.2}}]},
  wavySeg[{7.8, 10.2}, {9.4, 15.2}, 3, 0.26],
  wavySeg[{11.4, 10.2}, {13.0, 15.2}, 3, 0.26],
  wavySeg[{15.0, 10.2}, {16.6, 15.2}, 3, 0.26],
  opVertex[{4.2, 10.2}, 0.54, opcol], {ctcol, Disk[{18.6, 10.2}, 0.34]},
  {Black, Disk[{7.8, 10.2}, 0.26], Disk[{11.4, 10.2}, 0.26], Disk[{15.0, 10.2}, 0.26]},
  pTag["(b4)"],
  Text[lab["x", 12.0], {4.2, 8.2}], Text[Subscript[lab["x", 12.0], lab["i", 9.0]], {18.6, 8.2}],
  Text[VpE, {9.6, 16.2}], Text[up["...", 12.4], {13.2, 16.0}], Text[VpE, {16.8, 16.2}],
  Text[Style[Row[{Subscript[calU, rmS["pt"]], up["(", 10.8], lab["x", 10.8], up[", ", 10.8], Subscript[lab["x", 10.8], lab["i", 8.6]], up[")", 10.8]}], FontColor -> ctcol], {11.4, 7.6}],
  pBot[Style[Row[{up["all-orders ", 10.3], Subscript[nablaU, up["+", 8.4]], up["  (", 10.3], Superscript[lab["g", 10.4], up["\[GreaterEqual]4", 8.4]], up[" : \[Omega]<0)", 10.3]}], FontColor -> ctcol]]
}, PlotRange -> pRange, ImageSize -> fgSz];

gridMatterFullG = GraphicsGrid[{{fgA1, fgA2, fgA3, fgA4}, {fgB1, fgB2, fgB3, fgB4}}, Spacings -> {0, 0}, ImageSize -> 1120];
Export[FileNameJoin[{artDir, "fig_bmhv_matter_fullg.pdf"}], gridMatterFullG];
Export[FileNameJoin[{here, "preview_bmhv_matter_fullg.png"}], gridMatterFullG, ImageResolution -> 170, Background -> White];

Print["Exported all 3 Section 3.4 matter BMHV atlases (26 panels total) successfully!"];
