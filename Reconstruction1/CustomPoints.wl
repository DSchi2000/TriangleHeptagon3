(* ::Package:: *)

If[$FrontEnd===Null,$DIR=Directory[],$DIR=NotebookDirectory[]];
parts = FileNameSplit[$DIR];
pos = First@FirstPosition[parts, "TriangleHeptagon3"];
HomeDir = FileNameJoin[parts[[;;pos ]]];
SectorDir = FileNameJoin[parts[[;;pos+1]]];
CurrentDir=$DIR;
kirapath=SectorDir;
$P=2^31-1;
Get[HomeDir<>"/4DBasis/Parametrization.m"]
diffInvariants={mt2,s12,s123,s16,s23,s234,s34,s345,s45,s56};
roots=ReadList[SectorDir<>"/Roots.txt"];
rootsPara=Factor[roots/.KinematicRulesBackWards]
Export[CurrentDir<>"rootsPara.txt",rootsPara]
PointGeneratorPath=HomeDir<>"/SQRT-Generator";


(* ::Section:: *)
(*mt2-Slice-UVAR-Rest*)


invariants = {d, mt2, s12, s123, s16, s23, s234, s34, s345, s45, s56};
SetDirectory[CurrentDir];
AuxVar=s16;
NParrallel=20;

Command=PointGeneratorPath<>"/gen_6pt --roots "<>SectorDir<>"/Roots.txt --gram "<>PointGeneratorPath<>"/SixPointGram.txt --npoints 2 --auxvar "<>ToString[AuxVar]<>" --out points.txt --threads "<>ToString[NParrallel];
Run[Command]
PTS=Import[CurrentDir<>"points.txt","Table"];
PTS = Select[PTS, !StringStartsQ[ToString[#[[1]]], "#"] &][[All,;;-1]];

PTSRPL=Map[Thread[Rule[invariants,#]]&,PTS];
aVec=PTSRPL[[1]];
bVec=PTSRPL[[2]];
Export["AVECS.txt",{aVec}];
aVec=Get["AVECS.txt"]

tpoint = {d, mt2, s12, s123, s16, s23, s234, s34, s345, s45, s56}/.aVec;
freeVals = Delete[tpoint, First[Flatten[Position[invariants,AuxVar]]]]; (* drop s16 *)
Print[freeVals];

tpoint2 = {d, mt2, s12, s123, s16, s23, s234, s34, s345, s45, s56}/.bVec;
freeVals2 = Delete[tpoint2, First[Flatten[Position[invariants,AuxVar]]]]; (* drop s16 *)
Print[freeVals2];

Export["slice_a.txt", {StringRiffle[ToString /@ freeVals, " "]}, "Lines"];
(*SlicePos=Flatten[Position[DeleteElements[invariants,{AuxVar}],SliceVar]];*)
(*bvec=ConstantArray[0,10];
bvec[[SlicePos]]=1;*)
Export["slice_b.txt", {StringRiffle[ToString /@ freeVals2, " "]}, "Lines"];

NSamples=14

Command=PointGeneratorPath<>"/gen_6pt --roots "<>SectorDir<>"/Roots.txt --gram "<>PointGeneratorPath<>"/SixPointGram.txt --npoints "<>ToString[NSamples]<>" --auxvar "<>ToString[AuxVar]<>" --slice slice_a.txt slice_b.txt"<>" --out points.txt --threads "<>ToString[NParrallel];
Print[Command];
Run[Command]

PTS=Import[CurrentDir<>"/points.txt","Table"];
PTS = Select[PTS, !StringStartsQ[ToString[#[[1]]], "#"] &][[All,;;-1]];

PTSRPL=Map[Thread[Rule[invariants,#]]&,PTS[[All,;;-2]]];
tvars=Map[Thread[Rule[{tvar},#]]&,PTS[[All,-1]]];
Export[CurrentDir<>"Samples/Slice-mt2-UVAR-3/tvars.txt",tvars]
Export[CurrentDir<>"Samples/Slice-mt2-UVAR-3/ABVecs.txt",{aVec,bVec}]


Monitor[Points=Table[
tpoint = {d, mt2, s12, s123, s16, s23, s234, s34, s345, s45, s56}/.PTSRPL[[i]];
freeVals = Delete[tpoint, First[Flatten[Position[invariants,AuxVar]]]]; (* drop s16 *)

SliceVar=mt2;
Export["slice_a.txt", {StringRiffle[ToString /@ freeVals, " "]}, "Lines"];
SlicePos=Flatten[Position[DeleteElements[invariants,{AuxVar}],SliceVar]];
bvec=ConstantArray[0,10];
bvec[[SlicePos]]=1;
Export["slice_b.txt", {StringRiffle[ToString /@ bvec, " "]}, "Lines"];

NSamples=24;

Command=PointGeneratorPath<>"/gen_6pt --roots "<>SectorDir<>"/Roots.txt --gram "<>PointGeneratorPath<>"/SixPointGram.txt --npoints "<>ToString[NSamples]<>" --auxvar "<>ToString[AuxVar]<>" --slice slice_a.txt slice_b.txt"<>" --out points.txt --threads "<>ToString[NParrallel];
(*Print[Command];*)
Run[Command];

PTS=Import[CurrentDir<>"/points.txt","Table"];
PTS = Select[PTS, !StringStartsQ[ToString[#[[1]]], "#"] &][[All,;;-1]];
Map[Thread[Rule[invariants,#]]&,PTS[[All,;;-2]]],{i,1,Length[PTSRPL]}],PTSRPL[[i]]];
mandpoints=Flatten[Points,1]


G6=Get[HomeDir<>"/SetUp/SixPointGram.txt"];
Expand[G6/.mandpoints,Modulus->$P]//DeleteDuplicates


OutPutPath="Samples";
Export[ToString[StringForm["``/``/CustomPoints.txt",CurrentDir,OutPutPath]],mandpoints];


mandpoints//Length


(* ::Section:: *)
(*Samples-mt2-Slice-Full*)


invariants = {d, mt2, s12, s123, s16, s23, s234, s34, s345, s45, s56};
SetDirectory[CurrentDir];
AuxVar=s16;
NParrallel=20;

NSamples=1716;
Command=PointGeneratorPath<>"/gen_6pt --roots "<>SectorDir<>"/Roots.txt --gram "<>PointGeneratorPath<>"/SixPointGram.txt --npoints "<>ToString[NSamples]<>" --auxvar "<>ToString[AuxVar]<>" --out points.txt --threads "<>ToString[NParrallel];
Run[Command]
PTS=Import[CurrentDir<>"points.txt","Table"];
PTS = Select[PTS, !StringStartsQ[ToString[#[[1]]], "#"] &][[All,;;-1]];

PTSRPL=Map[Thread[Rule[invariants,#]]&,PTS];


Monitor[Points=Table[
tpoint = {d, mt2, s12, s123, s16, s23, s234, s34, s345, s45, s56}/.PTSRPL[[i]];
freeVals = Delete[tpoint, First[Flatten[Position[invariants,AuxVar]]]]; (* drop s16 *)

SliceVar=mt2;
Export["slice_a.txt", {StringRiffle[ToString /@ freeVals, " "]}, "Lines"];
SlicePos=Flatten[Position[DeleteElements[invariants,{AuxVar}],SliceVar]];
bvec=ConstantArray[0,10];
bvec[[SlicePos]]=1;
Export["slice_b.txt", {StringRiffle[ToString /@ bvec, " "]}, "Lines"];

NSamples=24;

Command=PointGeneratorPath<>"/gen_6pt --roots "<>SectorDir<>"/Roots.txt --gram "<>PointGeneratorPath<>"/SixPointGram.txt --npoints "<>ToString[NSamples]<>" --auxvar "<>ToString[AuxVar]<>" --slice slice_a.txt slice_b.txt"<>" --out points.txt --threads "<>ToString[NParrallel];
(*Print[Command];*)
Run[Command];

PTS=Import[CurrentDir<>"/points.txt","Table"];
PTS = Select[PTS, !StringStartsQ[ToString[#[[1]]], "#"] &][[All,;;-1]];
Map[Thread[Rule[invariants,#]]&,PTS[[All,;;-2]]],{i,1,Length[PTSRPL]}],PTSRPL[[i]]];
mandpoints=Flatten[Points,1]


G6=Get[HomeDir<>"/SetUp/SixPointGram.txt"];
Expand[G6/.mandpoints,Modulus->$P]//DeleteDuplicates


OutPutPath="Samples";
Export[ToString[StringForm["``/``/CustomPoints.txt",CurrentDir,OutPutPath]],mandpoints];


mandpoints//Length
