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
OutPutPath="Reconstruction1/Samples/Slice-mt2";
(*OutPutPath="Reconstruction1/Samples/Univariate Slice";*)
phasespacepoints=ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/phasespacepoints.txt",OutPutPath]]}]];
(*tvarlist=Flatten[ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/tvars.txt",OutPutPath]]}]][[;;;; 1]]];*)
phasespacepoints=phasespacepoints[[All,2;;]][[1;; ;; 1]];
diffInvariants={mt2,s12,s123,s16,s23,s234,s34,s345,s45,s56};
PhaseSpacePoints=Map[Thread[Rule[diffInvariants,#]]&,phasespacepoints];
(*PhaseSpacePoints=Table[Join[PhaseSpacePoints[[i]],{tvarlist[[i]]}],{i,1,Length[PhaseSpacePoints]}];*)
(*PhaseSpacePoints=Map[Thread[Rule[diffInvariants,#]]&,phasespacepoints];*)
rootSet=(Cases[PureIntegrals[[-5;;]],_root,Infinity]//DeleteDuplicates)/.root[x_]:>x;
GetLinPos[x1_,x2_,NMI_]:=First[Flatten[Position[Flatten[Table[{i,j},{i,1,NMI},{j,1,NMI}],1],{x1,x2}]]];
Get[ToString[StringJoin[HomeDir,"/files/ExtraModules.m"]]];
Get[ToString[StringJoin[HomeDir,"/files/ExtraModules.m"]]];
usedvars={mt2,s12,s123,s23,s234,s34,s345,s45,s56};
For[i=1,i<=Length[usedvars],i++,
LinearTerm[usedvars[[i]]]=ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/LinTerm``_0001.txt",OutPutPath,usedvars[[i]]]]}]];
];
rttoN={root[x_]:>PowerMod[x,1/2,$P]};
GenerateNumerOfSamples[num_,den_,vars_,roots_,rootAnsatzN_,rootAnsatzD_]:=Module[{NROOTS,NSqrtDegrees,rtsetNNR,SqrtDegrees,rootAnsDim,rootAnsMono,AnsatzPowersNumi,AnsatzPowersDeno,AnsatzLengthN,AnsatzLengthD,AnsatzLength},
NROOTS=DeleteDuplicates[Cases[roots,_root,Infinity]]/.root[x_]:>x;
NSqrtDegrees=(ResourceFunction["PolynomialTotalDegree"][#,diffInvariants]&/@NROOTS)/2;
rtsetNNR=roots/.Table[Rule[root[NROOTS[[i]]],Power[diffInvariants[[1]],NSqrtDegrees[[i]]]],{i,1,Length[NSqrtDegrees]}];
SqrtDegrees=(ResourceFunction["PolynomialTotalDegree"][#,diffInvariants]&/@rtsetNNR)/2;
rootAnsDim=Replace[MonomialList[rootAnsatzN],n_Integer:>0,{1}]/.Times->Plus/.Thread[Rule[Table[rt[i],{i,1,Length[roots]}],SqrtDegrees]];
rootAnsMono=MonomialList[rootAnsatzN];
AnsatzPowersNumi=Flatten[Table[Join[#,CoefficientRules[rootAnsMono[[sqrtPos]],Table[rt[i],{i,1,Length[roots]}]][[1,1]]]&/@FrobeniusSolve[ConstantArray[1,vars],num-rootAnsDim[[sqrtPos]]],{sqrtPos,1,Length[rootAnsMono]}],1];
(*AnsatzPowersNumi//Echo;*)	
	
rootAnsDim=Replace[MonomialList[rootAnsatzD],n_Integer:>0,{1}]/.Times->Plus/.Thread[Rule[Table[rt[i],{i,1,Length[roots]}],SqrtDegrees]];
rootAnsMono=MonomialList[rootAnsatzD];
AnsatzPowersDeno=Flatten[Table[Join[#,CoefficientRules[rootAnsMono[[sqrtPos]],Table[rt[i],{i,1,Length[roots]}]][[1,1]]]&/@FrobeniusSolve[ConstantArray[1,vars],den-rootAnsDim[[sqrtPos]]],{sqrtPos,1,Length[rootAnsMono]}],1];
	
	
	AnsatzLengthN=Length[AnsatzPowersNumi];
	AnsatzLengthD=Length[AnsatzPowersDeno];
	AnsatzLength=AnsatzLengthN+AnsatzLengthD;
Return[AnsatzLength]];


(* ::Section:: *)
(*Find Even Letter Pos*)


rootVector=Map[Times@@DeleteDuplicates[Cases[#,_root,Infinity]]&,PureIntegrals]/.{}->1/.root[x_]:>x;
DeFoldMat=Normal[Total[Table[ArrayReshape[LinearTerm[var][[1,1]],{Length[PureIntegrals],Length[PureIntegrals]}],{var,usedvars}]]]/.n_Integer/;(n>0):>1;
rootVectorN=rootVector/.PhaseSpacePoints[[1]];
RootRatioMat=Expand[Table[Together[rootVectorN[[i1]]/rootVectorN[[i2]]],{i1,1,Length[PureIntegrals]},{i2,1,Length[PureIntegrals]}],Modulus->$P]*DeFoldMat;
EvenPos=Position[RootRatioMat,1];
(*LinearizedEvenPos=Map[GetLinPos[#[[1]],#[[2]],95]&,EvenPos]*)
OddPos=Complement[Position[DeFoldMat,1],EvenPos];

(*PrevReco=ReadList[CurrentDir<>"OddLetterReco1AB.txt"];
OddPos=PrevReco[[DeleteDuplicates[Position[PrevReco,$Failed][[All,1]]]]][[All,1]]*)


(* ::Section:: *)
(*Variable Shift Tech*)


G6=Get[HomeDir<>"/SetUp/SixPointGram.txt"];
ChangeAuxVarInDe[varOld_,varNew_,DIsij_,tpoint_]:=Module[{newaux,oldaux,newcoefs,ChangeVarpos,DIsijSUB,newcoefsSUB,posA,posB,EqnConst},
EqnConst=Sum[(Expand[D[G6,var]/.tpoint,Modulus->$P]) ds[var],{var,diffInvariants}];

newaux=First[Solve[EqnConst==0,ds[varNew],Modulus->$P]];
oldaux=First[Solve[EqnConst==0,ds[varOld],Modulus->$P]];
newcoefs=Coefficient[newaux[[1,2]],Table[ds[var],{var,diffInvariants}]];
ChangeVarpos=Sort[Map[Flatten[Position[diffInvariants,#]]&,{varOld,varNew}]];
DIsijSUB=Delete[DIsij,ChangeVarpos];
newcoefsSUB=Delete[newcoefs,ChangeVarpos];
posA=First[Flatten[Position[diffInvariants,varOld]]];
posB=First[Flatten[Position[diffInvariants,varNew]]];

Return[Expand[(DIsijSUB+newcoefsSUB DIsij[[posB]]),Modulus->$P] . Table[ds[var],{var,Delete[diffInvariants,ChangeVarpos]}]+ Expand[DIsij[[posB]]newcoefs[[posA]],Modulus->$P] ds[varOld]];

]
pos=GetLinPos[34,34,95];
DIsij=Map[LinearTerm[#][[1,1,pos]]&,usedvars]
DIsij=Insert[DIsij,0,4]
tpoint=PhaseSpacePoints[[1,;;-1]]
ChangeAuxVarInDe[s16,s12,DIsij,tpoint]


(* ::Section:: *)
(*Load Letters*)


EvenLetterCandidates=ReadList[HomeDir<>"/FitLetters/FinishedUsedEvenLetters.txt"];


(* ::Section:: *)
(*Reconstruction*)


(* ::Subsection:: *)
(*Reco*)


Get[ToString[StringJoin[HomeDir,"/files/ExtraRecoModules.m"]]];

pos1=93;
pos2=75;


Get[FileNameJoin[{HomeDir,"files/HexaBoxModules.m"}]];
Momenta={p[1],p[3],p[4],p[5]}
MomentaC={p[1],p[2],p[3],p[4]}
GramA=Det[Table[Expand[2vec1 vec2],{vec1,Momenta},{vec2,Momenta}]/.mandelstamScalarProducts/.kinematics];
GramC=Det[Table[Expand[2vec1 vec2],{vec1,MomentaC},{vec2,MomentaC}]/.mandelstamScalarProducts/.kinematics];
Gram2L=Det[Table[Expand[2vec1 vec2],{vec1,Momenta},{vec2,MomentaC}]/.mandelstamScalarProducts/.kinematics];
GramA//Variables
ExtraFacFromBasis=Gram2L;
ExtraFacFromBasisN=Expand[ExtraFacFromBasis/.PhaseSpacePoints,Modulus->$P];
ExtraFacFromReco=1/(GramA*EvenLetterCandidates[[67]]);
ExtraFacFromRecoN=Expand[ExtraFacFromReco/.PhaseSpacePoints,Modulus->$P];





sqrt1=rootVector[[pos1]]
sqrt2=rootVector[[pos2]]
pos=GetLinPos[pos1,pos2,95];
sqrt1N=PowerMod[sqrt1/.PhaseSpacePoints,1/2,$P];
sqrt2N=PowerMod[sqrt2/.PhaseSpacePoints,1/2,$P];
(*pos=LinearizedEvenPos[[290]]*)
FitVals=Join[Table[LinearTerm[var][[All,1,pos]],{var,diffInvariants}]];
Fitvec=FitVals[[1]];
(*Fitvec=Expand[Fitvec-diff,Modulus->$P];*)
Int=UniVarReconstructFUNCS[Expand[Fitvec/(ExtraFacFromRecoN*ExtraFacFromBasisN*sqrt2N/sqrt1N),Modulus->$P],PhaseSpacePoints,mt2,5,5,{s16},1+fn[1],1+fn[1]]/.fn[1]:>s16;
Int[[1]]

Int[[1]]//Numerator//Length
Int[[1]]//Denominator//Length


Integrand=Int[[1]]*ExtraFacFromReco*root[sqrt2]*root[GramA]/.PhaseSpacePoints[[1,{2,3,5,6,7,8,9,10}]]/.root[x_]:>root[Expand[x,Modulus->$P]]/.root[1]:>1


(* ::Section:: *)
(*Integrate*)


Get["/home/dschiebe/Documents/packages/trager/Trager.wl"]
(*Get["/home/daniel/Documents/packages/trager/Trager.wl"]*)
roots=DeleteDuplicates[Cases[Integrand,_root,Infinity]]
rootrepls=Thread[Rule[roots,Map[rt[#]&,Range[Length[roots]]]]]
qring=Expand[Table[rt[i]^2-(roots[[i]]/.root[x_]:>x),{i,Range[Length[roots]]}],Modulus->$P]
qring=Join[qring,{Expand[G6/.PhaseSpacePoints[[1,{2,3,5,6,7,8,9,10}]],Modulus->$P]}]
rtvars=Table[rt[i],{i,Range[Length[roots]]}]
rtvars=Join[rtvars,{s16}]
invrootrepls = Reverse /@ rootrepls;
Integrand/.rootrepls
Dlog=TragerLogSubtractionNumeric[Integrand/.rootrepls,mt2,rtvars,qring,Modulus->$P]
Dlog=Dlog/.invrootrepls;


AnsatzN=MonomialList[Numerator[Int[[1]]]]/.n_/;(n>10):>1
AnsatzD=MonomialList[Denominator[Int[[1]]]]/.n_/;(n>10):>1



powers = Exponent[#, {mt2, s16}] & /@ AnsatzN
