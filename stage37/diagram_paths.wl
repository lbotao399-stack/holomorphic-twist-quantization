(* FeynArts supplies the topology paint and the actual propagator curves. *)
$HistoryLength=0;
$FeynCalcStartupMessages=False;
$LoadAddOns={"FeynArts"};
Needs["FeynCalc`"];
FeynArts`$FAVerbose=0;
here=DirectoryName[$InputFileName];
If[!StringContainsQ[FeynArts`$FeynArtsVersion,"3.12"],Quit[2]];
input=Import[FileNameJoin[{here,"figure_geometry.json"}],"RawJSON"];

paintTopology[item_]:=Module[{deg,ve,co,props,top,out},
 deg=item["degrees"]; co=item["coordinates"];ve=MapIndexed[FeynArts`Vertex[#1][First[#2]]&,deg];
 props=Map[Function[e,FeynArts`Propagator[If[Min[deg[[e+1]]]==1,FeynArts`External,FeynArts`Internal]]@@ve[[e+1]]],item["edges"]];
 top=FeynArts`Topology[1]@@props;
 out=Block[{FeynArts`Graphics`FindShape},
   FeynArts`Graphics`FindShape[___]:={Thread[ve->co],Table[0,Length[props]],Table[0,Length[props]],"incidence"};
   FeynArts`Paint[top,FeynArts`ColumnsXRows->1,FeynArts`SheetHeader->None,FeynArts`Numbering->None,
        FeynArts`AutoEdit->False,DisplayFunction->Identity]];
 If[Length[Cases[out,FeynArts`PropagatorGraphics[___][___],Infinity]]=!=Length[props],
    Print["bad topology ",InputForm[top],InputForm[out]];Quit[3]];True];
Scan[paintTopology,input["topologies"]];
types=<|"F"->FeynArts`Straight,"P"->FeynArts`Straight,"S"->FeynArts`ScalarDash,
        "V"->FeynArts`Sine,"c"->FeynArts`GhostDash|>;
arc[ctr_,rad_,a_,b_]:=Table[ctr+rad{Cos[f],Sin[f]},{f,N[a],N[b],N[(b-a)/96]}];
paths[item_]:=Module[{render,curves,polys,kind,len,height,arrow,from,to},
 {kind,len,height,arrow}=item;
 from={0.,0.};to=If[ListQ[height],from,{N[len],0.}];
 render=FeynArts`Graphics`MmaRender[FeynArts`PropagatorGraphics[types[kind],0,arrow][from,to,N[height],0]];
 curves=Cases[render,Line[pts_List]:>pts,Infinity];
 curves=Join[curves,Cases[render,Circle[ctr_,rad_,{a_,b_}]:>arc[ctr,rad,a,b],Infinity]];
 polys=Cases[render,Polygon[pts_]:>pts,Infinity];
 If[curves==={},Print["empty propagator ",item," ",InputForm[render]];Quit[4]];
 <|"lines"->curves,"polygons"->polys|>];
Export[FileNameJoin[{here,"figure_curves.json"}],Map[paths,input["styles"]],"RawJSON","Compact"->True];
Print["Painted ",Length[input["topologies"]]," incidence topologies and ",Length[input["styles"]]," propagator styles."];
