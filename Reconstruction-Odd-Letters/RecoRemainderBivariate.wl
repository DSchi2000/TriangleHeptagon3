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
(*OutPutPath="Reconstruction1/Samples/Univariate Slice";*)
OutPutPath="Reconstruction-NewPara/Samples/Bivariate-Slice-2";

phasespacepoints=ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/phasespacepoints.txt",OutPutPath]]}]];
tvarlist=ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/tvars.txt",OutPutPath]]}]][[;;;; 1]];
phasespacepoints=phasespacepoints[[All,2;;]][[1;; ;; 1]];
diffInvariants={mt2,s12,s123,s16,s23,s234,s34,s345,s45,s56};
PhaseSpacePoints=Map[Thread[Rule[diffInvariants,#]]&,phasespacepoints];
PhaseSpacePoints=Table[Join[PhaseSpacePoints[[i]],tvarlist[[i]]],{i,1,Length[PhaseSpacePoints]}];
(*PhaseSpacePoints=Map[Thread[Rule[diffInvariants,#]]&,phasespacepoints];*)
rootSet=(Cases[PureIntegrals[[-5;;]],_root,Infinity]//DeleteDuplicates)/.root[x_]:>x;
GetLinPos[x1_,x2_,NMI_]:=First[Flatten[Position[Flatten[Table[{i,j},{i,1,NMI},{j,1,NMI}],1],{x1,x2}]]];
Get[ToString[StringJoin[HomeDir,"/files/ExtraModules.m"]]];
Get[ToString[StringJoin[HomeDir,"/files/ExtraModules.m"]]];
usedvars={mt2,s12,s123,s23,s234,s34,s345,s45,s56};
For[i=1,i<=Length[usedvars],i++,
LinearTerm[usedvars[[i]]]=ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/LinTerm``_0001.txt",OutPutPath,usedvars[[i]]]]}]];
];
Get[HomeDir<>"/4DBasis/Parametrization.m"]
G6=Get[HomeDir<>"/SetUp/SixPointGram.txt"];

phasespacepointsPara=Map[ConvertMandsToPoint[#]&,PhaseSpacePoints];
phasespacepointsPara=Table[Join[phasespacepointsPara[[i]],tvarlist[[i]]],{i,1,Length[phasespacepointsPara]}];


rootVector=Map[Times@@DeleteDuplicates[Cases[#,_root,Infinity]]&,PureIntegrals]/.{}->1/.root[x_]:>x;
DeFoldMat=Normal[Total[Table[ArrayReshape[LinearTerm[var][[1,1]],{Length[PureIntegrals],Length[PureIntegrals]}],{var,usedvars}]]]/.n_Integer/;(n>0):>1;
rootVectorN=rootVector/.PhaseSpacePoints[[1]];
RootRatioMat=Expand[Table[Together[rootVectorN[[i1]]/rootVectorN[[i2]]],{i1,1,Length[PureIntegrals]},{i2,1,Length[PureIntegrals]}],Modulus->$P]*DeFoldMat;
EvenPos=Position[RootRatioMat,1];
(*LinearizedEvenPos=Map[GetLinPos[#[[1]],#[[2]],95]&,EvenPos]*)
OddPos=Complement[Position[DeFoldMat,1],EvenPos];
VarGrid=ReadList[HomeDir<>"/Reconstruction1/VarGrid.txt"];


(*avec=ReadList[CurrentDir<>"AVECS.txt"][[1]];
bvec=ReadList[CurrentDir<>"AVECS.txt"][[2]];
SliceTpoint=Thread[Rule[avec[[All,1]],avec[[All,2]]+t bvec[[All,2]]]]*)


Expand[LinearTerm[s12][[;;20,1,1]]*(phasespacepointsPara[[;;20,1,2]]),Modulus->$P]
Expand[LinearTerm[s12][[;;20,1,1]]*(PhaseSpacePoints[[;;20,2,2]]),Modulus->$P]


pos1=93;
pos2=75;
sqrt1=rootVector[[pos1]]
sqrt2=rootVector[[pos2]]

(*sqrt1=sqrt1/.KinematicRulesBackWards
sqrt2=Factor[sqrt2/.KinematicRulesBackWards]
sqrtfac=sqrt2/sqrt1;*)


var=s12
EqnConstFull=Sum[D[G6,var] ds[var],{var,diffInvariants}];
diffauxvar=First[Solve[EqnConstFull==0,ds[s16]]];
sixpointdiff=Coefficient[diffauxvar[[1,2]],ds[var]];
pos=GetLinPos[pos1,pos2,95];
(*pos=GetLinPos[1,1,95];*)

LinearTerm[s16]=SparseArray[ConstantArray[0,{Length[PhaseSpacePoints],1,Length[PureIntegrals]^2}]];
FitVals=Join[Table[LinearTerm[var][[All,1,pos]],{var,diffInvariants}]];
FitVals=Normal[Transpose[FitVals]];
phasespacepointsPara=Map[ConvertMandsToPoint[#]&,PhaseSpacePoints];
phasespacepointsPara=Table[Join[phasespacepointsPara[[i]],tvarlist[[i]]],{i,1,Length[phasespacepointsPara]}];

sqrt1N=PowerMod[sqrt1/.PhaseSpacePoints,1/2,$P];
sqrt2N=PowerMod[sqrt2/.PhaseSpacePoints,1/2,$P];



FitValsPara=Table[ConvertDF[FitVals[[i]],phasespacepointsPara[[i]]],{i,1,Length[FitVals]}];
logRational=1;

fitvec=FitValsPara[[All,First[Flatten[Position[paravars,var]]]]];
fitvec=Expand[fitvec*(sqrt2N*sqrt1N),Modulus->$P];

Get[ToString[StringJoin[HomeDir,"/files/ExtraRecoModules.m"]]];
Integrand=Expand[BivariateReconstruction[fitvec,phasespacepointsPara,{xvar,yvar},13,13],Modulus->$P]/.{xvar->x,yvar->y};
Expand[Integrand[[1]],Modulus->$P]
(*Factor[Integrand[[1]],Modulus->$P]*)

Exponent[Numerator[Expand[Integrand[[1]],Modulus->$P]],x]
Exponent[Numerator[Expand[Integrand[[1]],Modulus->$P]],y]

Exponent[Denominator[Expand[Integrand[[1]],Modulus->$P]],x]
Exponent[Denominator[Expand[Integrand[[1]],Modulus->$P]],y]


Factor[Denominator[Integrand[[1]]],Modulus->$P]


GetNumberOfTermsNeededMixed[6,3,8,4,1,1] (*c3 *)


GetNumberOfTermsNeededMixed[6,3,13,5,1,1] 


(* ::Section:: *)
(*Build NSamples*)


GetNumberOfTermsNeeded[n_,num_]:=Binomial[n + num-1, n-1]
GetNumberOfTermsNeededMixed[nvar1_,nvar2_,n1_,n2_,d1_,d2_]:=GetNumberOfTermsNeeded[nvar1,n1]*(1+n2)^nvar2+GetNumberOfTermsNeeded[nvar1,d1]*(1+d2)^nvar2;


GetNumberOfTermsNeededMixed[6,3,3,2,4,2]
GetNumberOfTermsNeededMixed[6,3,4,1,4,2]



Get[CurrentDir<>"AnsatzBuilder.wl"]


ansatz=BuildRationalAnsatz[paravars[[;;6]],paravars[[7;;]],NumDegree->3,DenDegree->4,CMaxPower->2,Normalize->True,NumCoeff->a,DenCoeff->b]


ansatz[["Ansatz"]]//Numerator//Length
ansatz[["Ansatz"]]//Denominator//Length


1512+3402


(* ::Section:: *)
(*Sebastians Res*)


Get[HomeDir<>"/FitLetters/ttbb_family_dlog_bare.mx"]


ttbbFamilyDlog//Keys


OddLetters


Position[ttbbFamilyDlog["OddMatrices"],{206,182}]


ttbbFamilyDlog["OddMatrices"][[211,3,2]]
ttbbFamilyDlog["OddMatrices"][[255,1,2]]
Letter1=ttbbFamilyDlog["OddLetters"][[211]]
Letter2=ttbbFamilyDlog["OddLetters"][[255]]


PrevReco={Letter1,Letter2}

aFac=PrevReco[[i,2]];
bFac=PrevReco[[i,3]];
rootPart=PrevReco[[i,4]];
Test=Factor[(aFac+bFac rootPart)/(aFac-bFac rootPart)];
TestletterN=Numerator[Test];
TestletterD=Denominator[Test];

TestletterN=Collect[TestletterN,_root,Factor];
TestletterD=Collect[TestletterD,_root,Factor];


DLog=1/4(-Log[Letter1]+Log[Letter2])


sqrt1
sqrt2



