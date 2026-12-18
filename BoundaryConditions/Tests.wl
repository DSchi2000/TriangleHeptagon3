(* ::Package:: *)

If[$FrontEnd===Null,$DIR=Directory[],$DIR=NotebookDirectory[]];
parts = FileNameSplit[$DIR];
pos = First@FirstPosition[parts, "TriangleHeptagon3"];
HomeDir = FileNameJoin[parts[[;;pos ]]];
SectorDir = FileNameJoin[parts[[;;pos+1]]];
CurrentDir=$DIR;
kirapath=SectorDir;
$P=2^31-1;
diffInvariants={mt2,s12,s123,s16,s23,s234,s34,s345,s45,s56};
PureIntegrals=ReadList[FileNameJoin[{SectorDir,"SubBasis.txt"}]];
SetDirectory[CurrentDir];
NotbookDir=NotebookDirectory[];
(*Get[FileNameJoin[{HomeDir,"files/ExtraFunctions.m"}]];*)
SQRTS=Cases[PureIntegrals,_root,Infinity]//DeleteDuplicates;

rootSet=(Cases[PureIntegrals[[-5;;]],_root,Infinity]//DeleteDuplicates)/.root[x_]:>x;
GetLinPos[x1_,x2_,NMI_]:=First[Flatten[Position[Flatten[Table[{i,j},{i,1,NMI},{j,1,NMI}],1],{x1,x2}]]];
Get[ToString[StringJoin[HomeDir,"/files/ExtraModules.m"]]];

usedvars={mt2,s12,s123,s23,s234,s34,s345,s45,s56};


G6=Get[HomeDir<>"/SetUp/SixPointGram.txt"];


tPoint=Get[CurrentDir<>"PhysicalPhaseSpacePoint.m"]


Together[G6/.tPoint]


AMFlowSol=Get[CurrentDir<>"AMFlowRun1/sol_hpt3_combined_eps7"]/.j[HPT3,x___]:>HPT3[x];


AMFlowSol//Length


LinSys=ReadList[HomeDir<>"/SetUp/LinearSystem.txt"];


Together[N[Collect[LinSys,_HPT1,Factor]/.AMFlowSol/.tPoint,10]]


PureBasis=ReadList["/home/dschiebe/Documents/PhD-Files/TriangleHeptagon3/files/SortetBasisFull.txt"]


AMFlowSol[[10]]


Test=Expand[PureBasis/.root[x_]:>Sqrt[x]/.d->4-2ep/.tPoint/.AMFlowSol/.eps->ep]


Test=Series[Expand[PureBasis/.root[x_]:>Sqrt[x]/.d->4-2ep/.tPoint/.AMFlowSol/.eps->ep],{ep,0,4}]


CanBasisElavu=PadRight[CoefficientList[#, ep],5] & /@ Test;
Export[CurrentDir<>"CanoBasisEvalu.txt",CanBasisElavu]





DeleteDuplicates[Cases[PureBasis[[-1]],_HPT1,Infinity]]


DeleteDuplicates[Cases[PureBasis[[-1]],_HPT1,Infinity]]/.AMFlowSol/.eps->1


N[Expand[PureBasis[[-1]]/.root[x_]:>Sqrt[x]/.d->4-2ep/.tPoint/.eps->ep],9]


Position[PureBasis,1-4ep]


Factor[PureBasis[[33]]]


 HPT3[1,0,1,0,0,0,0,1,0,0,0,0,0]/.AMFlowSol


Position[AMFlowSol,eps^-4]


Series[(-1+2 ep) (-2+3 ep) (-1+3 ep)/(-1+4 ep),{ep,1/4,4}]

Series[Expand[PureBasis[[33]]/.root[x_]:>Sqrt[x]/.d->4-2ep/.tPoint/.{HPT3[1,0,1,0,0,0,0,1,0,0,0,0,0]->2.8801049724884096502609289`15.*^6 +14899.49999999999999999999999999999999982111`15./eps^2-286947.8547918131707793908`15./eps+ help eps}/.eps->ep],{ep,0,4}]


AMFlowSol[[3]]


Position[AMFlowSol,eps^-3]


(* ::Section:: *)
(*TEst*)


HXBBASIS=ReadList["/home/dschiebe/Documents/PhD-Files/FullHexaBoxDE/files/PureBasisHexabox.txt"];


N[HXBBASIS[[217]]/.root[x_]:>Sqrt[x]/.tPoint,10]/.hxb[x___]:>hxb[a]
