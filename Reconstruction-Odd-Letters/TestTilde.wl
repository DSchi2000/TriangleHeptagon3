(* ::Package:: *)

(* ::Section:: *)
(*Load Files*)


If[$FrontEnd===Null,$DIR=Directory[],$DIR=NotebookDirectory[]];
parts = FileNameSplit[$DIR];
pos = First@FirstPosition[parts, "TriangleHeptagon3"];
HomeDir = FileNameJoin[parts[[;;pos ]]];
SectorDir = FileNameJoin[parts[[;;pos+1]]];
CurrentDir=$DIR;
kirapath=SectorDir;
$P=2^31-1;
PureIntegrals=ReadList[FileNameJoin[{SectorDir,"SubBasis.txt"}]];
(*PureIntegrals[[;;52]]=ConstantArray[0,52];*)
SetDirectory[CurrentDir];
NotbookDir=NotebookDirectory[];
Get[FileNameJoin[{HomeDir,"files/ExtraFunctions.m"}]];
SQRTS=Cases[PureIntegrals,_root,Infinity]//DeleteDuplicates;
(*SQRTPOWS=Map[Exponent[#,SQRTS]&,PureIntegrals];
SQRTVEC=Map[Times@@Power[SQRTS,#]&,SQRTPOWS];*)
OutPutPath="Reconstruction1/Samples/UnivariateSlice-3";
(*OutPutPath="Reconstruction1/Samples/Univariate Slice";*)
phasespacepoints=ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/phasespacepoints.txt",OutPutPath]]}]];
tvarlist=Flatten[ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/tvars.txt",OutPutPath]]}]][[;;;; 1]]];
phasespacepoints=phasespacepoints[[All,2;;]][[1;; ;; 1]];
diffInvariants={mt2,s12,s123,s16,s23,s234,s34,s345,s45,s56};
PhaseSpacePoints=Map[Thread[Rule[diffInvariants,#]]&,phasespacepoints];
PhaseSpacePoints=Table[Join[PhaseSpacePoints[[i]],{tvarlist[[i]]}],{i,1,Length[PhaseSpacePoints]}];
(*PhaseSpacePoints=Map[Thread[Rule[diffInvariants,#]]&,phasespacepoints];*)
rootSet=(Cases[PureIntegrals[[;;]],_root,Infinity]//DeleteDuplicates)/.root[x_]:>x;
GetLinPos[x1_,x2_,NMI_]:=First[Flatten[Position[Flatten[Table[{i,j},{i,1,NMI},{j,1,NMI}],1],{x1,x2}]]];
Get[ToString[StringJoin[HomeDir,"/files/ExtraModules.m"]]];
Get[ToString[StringJoin[HomeDir,"/files/ExtraModules.m"]]];
usedvars={mt2,s12,s123,s23,s234,s34,s345,s45,s56};
For[i=1,i<=Length[usedvars],i++,
LinearTerm[usedvars[[i]]]=ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/LinTerm``_0001.txt",OutPutPath,usedvars[[i]]]]}]];
];



Get[FileNameJoin[{HomeDir,"files/HexaBoxModules.m"}]];
Momenta={p[1],p[3],p[4],p[5]}
MomentaC={p[1],p[2],p[3],p[4]}
GramA=Det[Table[Expand[2vec1 vec2],{vec1,Momenta},{vec2,Momenta}]/.mandelstamScalarProducts/.kinematics];
GramC=Det[Table[Expand[2vec1 vec2],{vec1,MomentaC},{vec2,MomentaC}]/.mandelstamScalarProducts/.kinematics];
Gram2L=Det[Table[Expand[2vec1 vec2],{vec1,Momenta},{vec2,MomentaC}]/.mandelstamScalarProducts/.kinematics];
GramA//Variables


diffInvariants


{s12,s123,s23,s234,s34,s345,s45}
newLabs={p[1]+p[2],p[1]+p[2]+p[3],p[2]+p[3],p[2]+p[3]+p[4],p[3]+p[4],p[3]+p[4]+p[5],p[4]+p[5]}


Expand[newLabs^2]/.mandelstamScalarProducts/.kinematics


NewRepls=Expand[(newLabs/.{p[2]->p[4],p[4]->p[2]})^2]/.mandelstamScalarProducts/.kinematics
NewRepls=Thread[Rule[{s12,s123,s23,s234,s34,s345,s45},NewRepls]]


Expand[(p[1]+p[4]/.{p[2]->p[4],p[4]->p[2]})^2]/.mandelstamScalarProducts/.kinematics


A=Factor[GramC/.NewRepls]





Factor[rootSet]
Factor[rootSet/.NewRepls]


Expand[GramA]
A=Factor[Expand[GramA]/.NewRepls]



{s56 -> s45, s45 -> s34, s345 -> s234, s34 -> s23, s234 -> s123, 
s23 -> s12, s16 -> s56, s123 -> s345, s12 -> s16}//@Reverse
