(* Incidence data used for Section 12. FeynArts 3.12 and FeynCalc 10.2.1. *)
ClearAll["Global`*"];
$HistoryLength = 0; $FeynCalcStartupMessages=False;
$LoadAddOns={"FeynArts"}; Needs["FeynCalc`"];
FeynArts`$FAVerbose=0;
FeynArts`$ModelPath={FileNameJoin[{FeynArts`$FeynArtsDir,"Models"}]};
FCSetDiracGammaScheme["BMHV"];
Print[{$Version, FeynArts`$FeynArtsVersion,FCGetDiracGammaScheme[]}];
out=DirectoryName[ExpandFileName[$InputFileName]];
Do[
  tops=FeynArts`CreateTopologies[0,(n+1)->2,FeynArts`Adjacencies->{3}];
  Print[{n,Length[tops],InputForm[First[tops]]}];
  pairs=Map[Function[top,Cases[top,(_[kind_])[FeynArts`Vertex[_][i_],FeynArts`Vertex[_][j_],___] :> {i,j}]],List@@tops];
  If[Length[tops]=!=Factorial2[2n+1] || !AllTrue[pairs,Length[#]==2n+3&],Print[First[pairs]];Quit[3]];
  Export[FileNameJoin[{out,"trees"<>ToString[n]<>".json"}],pairs,"RawJSON","Compact"->True],
 {n,1,3}];
Quit[0];
