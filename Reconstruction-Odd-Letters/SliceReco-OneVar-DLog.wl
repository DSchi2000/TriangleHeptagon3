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
OutPutPath="Reconstruction1/Samples/Slice-mt2-FullSamples";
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

(*For[i=1,i<=Length[usedvars],i++,
If[FileExistsQ[FileNameJoin[{HomeDir,ToString[StringForm["``/LinTerm``_0001.txt",OutPutPath,usedvars[[i]]]]}]],
LinearTerm[usedvars[[i]]]=ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/LinTerm``_0001.txt",OutPutPath,usedvars[[i]]]]}]];
];
];*)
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


FitVec=ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/93-75-Samples-mt2.txt",OutPutPath]]}]];


Expand[LinearTerm[mt2][[;;25,1,GetLinPos[33,33,95]]]*(PhaseSpacePoints[[;;25,1,2]]),Modulus->$P]


FitVec//Length
PhaseSpacePoints//Length


(* ::Subsection::Closed:: *)
(*Later*)


(*(*OutPutPaths={"Reconstruction1/Samples/Full-Samples-10000"};*)
OutPutPaths={"Reconstruction1/Samples/Slice-mt2-UVAR"};
SplitLengths={2};
PhaseSpacePoints={};
Do[
phasespacepointsIN=ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/phasespacepoints.txt",OutPutPaths[[q]]]]}]];
phasespacepointsIN=phasespacepointsIN[[All,2;;]];
PhaseSpacePointsIN=Map[Thread[Rule[diffInvariants,#]]&,phasespacepointsIN];
PhaseSpacePoints=Join[PhaseSpacePoints,PhaseSpacePointsIN]
,{q,1,Length[OutPutPaths]}]

loadfile=1;
Do[
OutPutPath=OutPutPaths[[filepos]];
Print["Reading From: "<>OutPutPath];
Monitor[For[q=1,q<=SplitLengths[[filepos]],q++,
	For[i=1,i<=Length[usedvars],i++,
	LinearTerm[usedvars[[i]],loadfile]=ReadList[FileNameJoin[{HomeDir,ToString[StringForm["``/LinTerm``_``.txt",OutPutPath,usedvars[[i]],IntegerString[q,10,4]]]}]][[;;-1]];
	If[q<SplitLengths[[filepos]],LinearTerm[usedvars[[i]],loadfile]=LinearTerm[usedvars[[i]],loadfile][[;;-2]]];
	];
loadfile+=1;
],"Subfile: "<>ToString[q]<>" var: "<>ToString[usedvars[[i]]]];
,{filepos,1,Length[OutPutPaths]}]

(*PhaseSpacePoints=PhaseSpacePoints[[;;3000]];*)
Map[LinearTerm[#]=(Join@@Table[LinearTerm[#,q],{q,1,Total[SplitLengths]}]);&,usedvars];
LinearTerm[s16]=SparseArray[ConstantArray[0,{Length[PhaseSpacePoints],1,Length[PureIntegrals]^2}]];
LinearTerm[s12]//Length
PhaseSpacePoints//Length*)


(* ::Section:: *)
(*Find Even Letter Pos*)


rootVector=Map[Times@@DeleteDuplicates[Cases[#,_root,Infinity]]&,PureIntegrals]/.{}->1/.root[x_]:>x;
rootVectorN=rootVector/.PhaseSpacePoints[[1]];



(* ::Section:: *)
(*Load Letters*)


EvenLetterCandidates=ReadList[HomeDir<>"/FitLetters/FinishedUsedEvenLetters.txt"];
G6=Get[HomeDir<>"/SetUp/SixPointGram.txt"];


(* ::Section::Closed:: *)
(*Test One Reco*)


Get[ToString[StringJoin[HomeDir,"/files/ExtraRecoModules.m"]]];
Get[FileNameJoin[{HomeDir,"files/HexaBoxModules.m"}]];
Get["/home/dschiebe/Documents/packages/trager/Trager.wl"];
Unprotect[Nullspace];
ClearAll[Nullspace];
Protect[Nullspace];

pos1=93;
pos2=75;


Momenta={p[1],p[3],p[4],p[5]}
MomentaC={p[1],p[2],p[3],p[4]}
GramA=Det[Table[Expand[2vec1 vec2],{vec1,Momenta},{vec2,Momenta}]/.mandelstamScalarProducts/.kinematics];
GramC=Det[Table[Expand[2vec1 vec2],{vec1,MomentaC},{vec2,MomentaC}]/.mandelstamScalarProducts/.kinematics];
Gram2L=Det[Table[Expand[2vec1 vec2],{vec1,Momenta},{vec2,MomentaC}]/.mandelstamScalarProducts/.kinematics];
GramA//Variables
ExtraFacFromBasis=Gram2L;

ExtraFacFromReco=1/(GramA*EvenLetterCandidates[[67]]);


UVARPTPOS=100;
PhaseSpacePointsCUT=PhaseSpacePoints[[24(UVARPTPOS-1)+1;;24(UVARPTPOS-1)+24]];

Fitvec=FitVec[[24(UVARPTPOS-1)+1;;24(UVARPTPOS-1)+24]];
ExtraFacFromBasisN=Expand[ExtraFacFromBasis/.PhaseSpacePointsCUT,Modulus->$P];
ExtraFacFromRecoN=Expand[ExtraFacFromReco/.PhaseSpacePointsCUT,Modulus->$P];


sqrt1=rootVector[[pos1]]
sqrt2=rootVector[[pos2]]
pos=GetLinPos[pos1,pos2,95];

sqrt1N=PowerMod[sqrt1/.PhaseSpacePointsCUT,1/2,$P];
sqrt2N=PowerMod[sqrt2/.PhaseSpacePointsCUT,1/2,$P];
Int=UniVarReconstructFUNCS[Expand[Fitvec/(ExtraFacFromRecoN*ExtraFacFromBasisN*sqrt2N/sqrt1N),Modulus->$P],PhaseSpacePointsCUT,mt2,5,5,{s16},1+fn[1],1+fn[1]]/.fn[1]:>s16;
Integrand=Int[[1]]*ExtraFacFromReco*root[sqrt2]*root[GramA]/.PhaseSpacePointsCUT[[1,{2,3,5,6,7,8,9,10}]]/.root[x_]:>root[Expand[x,Modulus->$P]]/.root[1]:>1;

roots=DeleteDuplicates[Cases[Integrand,_root,Infinity]];
rootrepls=Thread[Rule[roots,Map[rt[#]&,Range[Length[roots]]]]];
qring=Expand[Table[rt[i]^2-(roots[[i]]/.root[x_]:>x),{i,Range[Length[roots]]}],Modulus->$P];
qring=Join[qring,{Expand[G6/.PhaseSpacePointsCUT[[1,{2,3,5,6,7,8,9,10}]],Modulus->$P]}];
rtvars=Table[rt[i],{i,Range[Length[roots]]}];
rtvars=Join[rtvars,{s16}];
invrootrepls = Reverse /@ rootrepls;
Integrand/.rootrepls;
Dlog=TragerLogSubtractionNumeric[Integrand/.rootrepls,mt2,rtvars,qring,Modulus->$P];
Dlog=Dlog/.invrootrepls


Length[PhaseSpacePoints]/24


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

ExtraFacFromReco=1/(GramA*EvenLetterCandidates[[67]]);



(*AnsatzN=MonomialList[Numerator[Int[[1]]]]/.n_/;(n>10):>1
AnsatzD=MonomialList[Denominator[Int[[1]]]]/.n_/;(n>10):>1

powers = Exponent[#, {mt2, s16}] & /@ AnsatzN*)


Unprotect[Nullspace];
ClearAll[Nullspace];
Protect[Nullspace];
CloseKernels[];
LaunchKernels[20];


(*UVARPTPOS=50;*)
Get["/home/dschiebe/Documents/packages/trager/Trager.wl"]
sqrt1=rootVector[[pos1]]
sqrt2=rootVector[[pos2]]
pos=GetLinPos[pos1,pos2,95];

DLogsSamples=ParallelTable[
Get["/home/dschiebe/Documents/packages/trager/Trager.wl"];
PhaseSpacePointsCUT=PhaseSpacePoints[[24(UVARPTPOS-1)+1;;24(UVARPTPOS-1)+24]];

Fitvec=FitVec[[24(UVARPTPOS-1)+1;;24(UVARPTPOS-1)+24]];
ExtraFacFromBasisN=Expand[ExtraFacFromBasis/.PhaseSpacePointsCUT,Modulus->$P];
ExtraFacFromRecoN=Expand[ExtraFacFromReco/.PhaseSpacePointsCUT,Modulus->$P];
sqrt1N=PowerMod[sqrt1/.PhaseSpacePointsCUT,1/2,$P];
sqrt2N=PowerMod[sqrt2/.PhaseSpacePointsCUT,1/2,$P];
Int=UniVarReconstructFUNCS[Expand[Fitvec/(ExtraFacFromRecoN*ExtraFacFromBasisN*sqrt2N/sqrt1N),Modulus->$P],PhaseSpacePointsCUT,mt2,5,5,{s16},1+fn[1],1+fn[1]]/.fn[1]:>s16;
Integrand=Int[[1]]*ExtraFacFromReco*root[sqrt2]*root[GramA]/.PhaseSpacePointsCUT[[1,{2,3,5,6,7,8,9,10}]]/.root[x_]:>root[Expand[x,Modulus->$P]]/.root[1]:>1;

roots=DeleteDuplicates[Cases[Integrand,_root,Infinity]];
rootrepls=Thread[Rule[roots,Map[rt[#]&,Range[Length[roots]]]]];
qring=Expand[Table[rt[i]^2-(roots[[i]]/.root[x_]:>x),{i,Range[Length[roots]]}],Modulus->$P];
qring=Join[qring,{Expand[G6/.PhaseSpacePointsCUT[[1,{2,3,5,6,7,8,9,10}]],Modulus->$P]}];
rtvars=Table[rt[i],{i,Range[Length[roots]]}];
rtvars=Join[rtvars,{s16}];
invrootrepls = Reverse /@ rootrepls;
Integrand/.rootrepls;
Dlog=TragerLogSubtractionNumeric[Integrand/.rootrepls,mt2,rtvars,qring,Modulus->$P];
Dlog=Dlog/.invrootrepls,{UVARPTPOS,1,1716}]//EchoTiming;


(* ::Section:: *)
(*Samples*)


Export[CurrentDir<>"IntSamples/DLogSamplesFull-93-75.txt",DLogsSamples]



DLogsSamples=ReadList[CurrentDir<>"IntSamples/DLogSamplesFull-93-75.txt"];





LettersNums=Numerator[DLogsSamples/. n_Rational Log[x_]:>x];
LettersDen=Denominator[DLogsSamples/. n_Rational Log[x_]:>x];
Tally[Map[Length[Cases[#,_root,Infinity]]&,LettersDen]]


vars=Variables[LettersNums[[1]]/.root[x_]root[y_]:>rt[1]rt[2]]
FitVals=Map[CoefficientRules[#,vars]&,LettersNums/.root[x_]root[y_]:>rt[1]rt[2]][[All,All,2]];
Powers=CoefficientRules[LettersNums[[1]]/.root[x_]root[y_]:>rt[1]rt[2],vars][[All,1]]


PhaseSpacePointsCut=PhaseSpacePoints[[;;;;24]];
PhaseSpacePointsCut//Length





PhaseSpacePointsCut[[1,{2,3,5,6,7,8,9,10},1]]


PhaseSpacePointsCut[[All,{2,3,5,6,7,8,9,10},2]]


Fitvec=FitVals[[All,1]];
Reco1=ReconstructAlg[Fitvec,PhaseSpacePointsCut[[All,{2,3,5,6,7,8,9,10},2]],PhaseSpacePointsCut[[1,{2,3,5,6,7,8,9,10},1]],4,2,{},1,1,Debug->True];
Func1=BuildFunction[Reco1[[1,1]],Reco1[[2]]]/.n_Integer:>RationalReconstruct[n]


Fitvec=FitVals[[All,2]];
Reco2=ReconstructAlg[Fitvec,PhaseSpacePointsCut[[All,{2,3,5,6,7,8,9,10},2]],PhaseSpacePointsCut[[1,{2,3,5,6,7,8,9,10},1]],4,2,{},1,1,Debug->True];
Func2=BuildFunction[Reco2[[1,1]],Reco2[[2]]]/.n_Integer:>RationalReconstruct[n]


Fitvec=FitVals[[All,3]];
Reco3=ReconstructAlg[Fitvec,PhaseSpacePointsCut[[All,{2,3,5,6,7,8,9,10},2]],PhaseSpacePointsCut[[1,{2,3,5,6,7,8,9,10},1]],5,2,{},1,1,Debug->True];
Func3=Factor[BuildFunction[Reco3[[1,1]],Reco3[[2]]]/.n_Integer:>RationalReconstruct[n]]


Fitvec=FitVals[[All,4]];
Reco4=ReconstructAlg[Fitvec,PhaseSpacePointsCut[[All,{2,3,5,6,7,8,9,10},2]],PhaseSpacePointsCut[[1,{2,3,5,6,7,8,9,10},1]],5,2,{},1,1,Debug->True];
Func4=Factor[BuildFunction[Reco4[[1,1]],Reco4[[2]]]/.n_Integer:>RationalReconstruct[n]]


PhaseSpacePointsCut2[[-11]]


Fitvec//Dimensions


Fitvec=FitVals[[All,6]];
Fitvec=Join[Fitvec,{261094237}];
PhaseSpacePointsCut2=Join[PhaseSpacePointsCut,{{mt2->612381468,s12->2093812084,s123->1152597901,s16->713576705,s23->511786331,s234->1749595330,s34->693612776,s345->2012193221,s45->1087305495,s56->1807274369}}];
ExtaFacN=Expand[(s12 s123-s123^2-s123 s34-s12 s56+s123 s56)/.PhaseSpacePointsCut2,Modulus->$P];
Fitvec=Expand[Fitvec*ExtaFacN,Modulus->$P];
Reco6=ReconstructAlg[Fitvec,PhaseSpacePointsCut2[[All,{2,3,5,6,7,8,9,10},2]],PhaseSpacePointsCut[[1,{2,3,5,6,7,8,9,10},1]],6,0,{},1,1,Debug->True];
Func6=Factor[BuildFunction[Reco6[[1,1]],Reco6[[2]]]/.n_Integer:>RationalReconstruct[n]]/(s12 s123-s123^2-s123 s34-s12 s56+s123 s56)


Powers


Test=Factor[Collect[{Func1,Func2,Func3,Func4,1,Func6} . Map[Times@@Power[vars,#]&,Powers],_rt]/.rt[x_]:>0]


RecoDlogNum=Collect[Numerator[Together[{Func1,Func2,Func3,Func4,1,Func6} . Map[Times@@Power[vars,#]&,Powers]]],_rt,Factor];


Get[HomeDir<>"/SetUp/RunSimplifyOnGram.wls"]
SimplifyOnVarietyFactoredBest[RecoDlogNum/.rt[x_]:>0]


RecoDlogNum=RecoDlogNum/.rt[1]rt[2]:>root[GramA]root[sqrt2];
RecoDlogDen=RecoDlogNum/.root[x_]root[y_]:>-root[x]root[y];


DLog=Log[RecoDlogNum/RecoDlogDen];


Dmt2=Expand[D[DLog,mt2]/.Derivative[1][root][x_]:>root[x]/(2x)/.PhaseSpacePoints[[2]]/.rttoN,Modulus->$P]
DS16=Expand[D[DLog,s16]/.Derivative[1][root][x_]:>root[x]/(2x)/.PhaseSpacePoints[[2]]/.rttoN,Modulus->$P]


var=mt2;
EqnConstFull=Sum[D[G6,var] ds[var],{var,diffInvariants}];
diffauxvar=First[Solve[EqnConstFull==0,ds[s16]]];
sixpointdiff=Coefficient[diffauxvar[[1,2]],ds[var]];
TestEntN=Expand[Dmt2+sixpointdiff DS16/.PhaseSpacePoints[[2]],Modulus->$P]
Expand[FitVec[[2]]/TestEntN,Modulus->$P]//RationalReconstruct


(* ::Section:: *)
(*Back To Cannonical Gram:*)


DLog=DLog/.root[x_]:>root[Expand[x]];


Num=Collect[Numerator[First[Cases[{DLog},_Log,Infinity]/.Log[x_]:>x]],_root,Factor];
NumNew=Collect[Numerator[Together[Num/.root[Expand[GramA]]->(Gram2L root[GramC] )/GramC]],_root,Factor];

usedroots=Times@@Cases[NumNew,_root,Infinity]
bvac=Factor[Coefficient[NumNew,usedroots]]
avac=Factor[NumNew/.root[x_]:>0]
Export[CurrentDir<>"HandRecoLetters/"<>ToString[StringForm["DLog-``-``.txt",pos1,pos2]],{{pos1,pos2},avac,bvac,usedroots}]


Num=Collect[Numerator[First[Cases[{DLog},_Log,Infinity]/.Log[x_]:>x]],_root,Factor];
(*NumNew=Num*)
usedroots=Times@@Cases[Num,_root,Infinity]
bvac=Factor[Coefficient[Num,usedroots]]
avac=Factor[Num/.root[x_]:>0]
Export[CurrentDir<>"HandRecoLetters/"<>ToString[StringForm["NCR_DLog-``-``.txt",pos1,pos2]],{{pos1,pos2},avac,bvac,usedroots}]
Export[CurrentDir<>"HandRecoLetters/"<>ToString[StringForm["NCR_IntegratedFunc-``-``.txt",pos1,pos2]],{{pos1,pos2},DLog}]



