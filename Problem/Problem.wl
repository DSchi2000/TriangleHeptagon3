(* ::Package:: *)

$P=2^31-1
NewIntDt=(790928058 (222921522+t) (338898196+t) (1889436628+t) (806839788+748986484 t+t^2) (1862599513+1806822014 t+t^2) root[708665852 (655191859+t) (1411357388+t)])/((293157856+t) (655191859+t) (890640996+t) (1351940416+t) (1391409935+t) (1411357388+t) (1428569219+t) (1713209739+t) root[650988685 (222921522+t)^2 (338898196+t)^2])


(* ::Section:: *)
(*Load Problem*)


(*HomeDir="/home/dschiebe/Documents/PhD-Files/TriangleHeptagon3";
Get["/home/dschiebe/Documents/PhD-Files/TriangleHeptagon3/files/ExtraFunctions.m"]*)


FFLib`$InstallDir="/home/dschiebe/Documents/packages/fflib-master";
Get[FFLib`$InstallDir<>"/src/fflib.m"];


(* ::Section:: *)
(*Integrate*)


Get["/home/dschiebe/Documents/packages/trager/Trager.wl"]
(*Get["/home/daniel/Documents/packages/trager/Trager.wl"]*)
roots=DeleteDuplicates[Cases[NewIntDt,_root,Infinity]]
rootrepls=Thread[Rule[roots,Map[rt[#]&,Range[Length[roots]]]]]
qring=Expand[Table[rt[i]^2-(roots[[i]]/.root[x_]:>x),{i,Range[Length[roots]]}],Modulus->$P]
rtvars=Table[rt[i],{i,Range[Length[roots]]}]
invrootrepls = Reverse /@ rootrepls;
NewIntDt/.rootrepls
Dlog=TragerLogSubtractionNumeric[NewIntDt/.rootrepls,t,rtvars,qring,Modulus->$P]
Dlog=Dlog/.invrootrepls;


$Version
