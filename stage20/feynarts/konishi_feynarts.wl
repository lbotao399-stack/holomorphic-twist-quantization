(* Stage 20: FeynArts generates and draws the one-loop graphs of Q_1 tr(psi_+ D D phib) in the split gauge.
   Run:  wolframscript -file konishi_feynarts.wl   (from this folder)                                        *)
here = DirectoryName[$InputFileName];
SetDirectory[here];
$FeynArtsDir = FileNameJoin[{$UserBaseDirectory, "Applications", "FeynArts"}];
Quiet[Get["FeynArts`"]];

tops = CreateTopologies[1, 1 -> 2, ExcludeTopologies -> {Tadpoles, SelfEnergies, WFCorrections}, Adjacencies -> {3}];
Print["topologies: ", Length[tops]];

ins = InsertFields[tops, {S[1]} -> {S[2], S[2]}, Model -> FileNameJoin[{here, "KonishiBV"}],
        GenericModel -> "Lorentz", InsertionLevel -> {Classes}];
Print["insertions (any number of heat lines): ", ins // Length];

heatCount[d_] := Count[d, S[11 | 12 | 13 | 14], Infinity];
Print["class insertions: ", Length[Cases[ins, FeynmanGraph[_, Classes == _][__], Infinity]]];
Print["heat lines per insertion: ", heatCount /@ Cases[ins, FeynmanGraph[_, Classes == _][__], Infinity]];


one = DiagramSelect[ins, heatCount[#] == 1 &];
Print["insertions with exactly one heat-kernel line: ", Length[Cases[one, FeynmanGraph[_, Classes == _][__], Infinity]]];

Export["konishi_topology.pdf", Paint[tops, ColumnsXRows -> 1, SheetHeader -> None, Numbering -> None, DisplayFunction -> Identity]];
g = Paint[one, ColumnsXRows -> {4, 2}, SheetHeader -> None, Numbering -> Simple, DisplayFunction -> Identity];
Export["konishi_feynarts.pdf", g];
Export["konishi_feynarts.svg", g];
Export["konishi_feynarts.png", g, ImageResolution -> 200];
Print["done"];
