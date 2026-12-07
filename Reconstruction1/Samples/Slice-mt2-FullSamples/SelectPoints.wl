(* ::Package:: *)

selectpos={{93,75}};
usedvars={mt2}

If[$FrontEnd===Null,$DIR=Directory[],$DIR=NotebookDirectory[]];
parts = FileNameSplit[$DIR];
pos = First@FirstPosition[parts, "TriangleHeptagon3"];
HomeDir = FileNameJoin[parts[[;;pos ]]];
SectorDir = FileNameJoin[parts[[;;pos+1]]];
CurrentDir=$DIR;
GetLinPos[x1_,x2_,NMI_]:=First[Flatten[Position[Flatten[Table[{i,j},{i,1,NMI},{j,1,NMI}],1],{x1,x2}]]];


OutPutPaths={CurrentDir};
SplitLengths={9};
PhaseSpacePoints={};

(*Do[
phasespacepointsIN=ReadList[FileNameJoin[{ToString[StringForm["``/phasespacepoints.txt",OutPutPaths[[q]]]]}]];
phasespacepointsIN=phasespacepointsIN[[All,2;;]];
PhaseSpacePointsIN=Map[Thread[Rule[diffInvariants,#]]&,phasespacepointsIN];
PhaseSpacePoints=Join[PhaseSpacePoints,PhaseSpacePointsIN]
,{q,1,Length[OutPutPaths]}]*)

loadfile=1;
(*Do[
OutPutPath=OutPutPaths[[filepos]];
Print["Reading From: "<>OutPutPath];
For[q=1,q<=SplitLengths[[filepos]],q++,
	For[i=1,i<=Length[usedvars],i++,
	Print["Read: "<>ToString[usedvars[[i]]]<>"/"<>ToString[q]];

	LinearTerm[usedvars[[i]],loadfile]=ReadList[FileNameJoin[{ToString[StringForm["``/LinTerm``_``.txt",OutPutPath,usedvars[[i]],IntegerString[q,10,4]]]}]][[;;-1]];
	If[q<SplitLengths[[filepos]],LinearTerm[usedvars[[i]],loadfile]=LinearTerm[usedvars[[i]],loadfile][[;;-2]]];
	];
loadfile+=1;
],{filepos,1,Length[OutPutPaths]}];

(*PhaseSpacePoints=PhaseSpacePoints[[;;3000]];*)
Map[LinearTerm[#]=(Join@@Table[LinearTerm[#,q],{q,1,Total[SplitLengths]}]);&,usedvars];
(*LinearTerm[s16]=SparseArray[ConstantArray[0,{Length[PhaseSpacePoints],1,Length[PureIntegrals]^2}]];*)
LinearTerm[usedvars[[1]]]//Length

linearpositions=Map[GetLinPos[#[[1]],#[[2]],95]&,selectpos];
Do[
Do[
Print["Export to "<>CurrentDir<>ToString[StringForm["/``-``-Samples-``.txt",selectpos[[i,1]],selectpos[[i,2]],var]]];
Export[CurrentDir<>ToString[StringForm["/``-``-Samples-``.txt",selectpos[[i,1]],selectpos[[i,2]],var]],LinearTerm[var][[All,1,linearpositions[[i]]]]];,
{i,1,Length[selectpos]}],
{var,usedvars}
]*)



(* ::Section:: *)
(*Move Files*)


loadfile=1;
CreateDirectory[CurrentDir<>"/BigSamples"]
Do[
OutPutPath=OutPutPaths[[filepos]];
Print["Move: "<>OutPutPath];
For[q=1,q<=SplitLengths[[filepos]],q++,
	For[i=1,i<=Length[usedvars],i++,
	Print["Move: "<>ToString[usedvars[[i]]]<>"/"<>ToString[q]];
	RenameFile[FileNameJoin[{ToString[StringForm["``/LinTerm``_``.txt",OutPutPath,usedvars[[i]],IntegerString[q,10,4]]]}],
	 FileNameJoin[{ToString[StringForm["``/BigSamples/LinTerm``_``.txt",OutPutPath,usedvars[[i]],IntegerString[q,10,4]]]}]];
	];
loadfile+=1;
],{filepos,1,Length[OutPutPaths]}];



