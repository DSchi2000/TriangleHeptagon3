(* ::Package:: *)
Get["/home/dschiebe/installs/amflow/AMFlow.m"];
SetReductionOptions["IBPReducer" -> "Kira"];

momMap  = Thread[{p[1],p[2],p[3],p[4],p[5],p[6]} -> {pp1,pp2,pp3,pp4,pp5,pp6}];
loopMap = Thread[{k[1],k[2]} -> {kk1,kk2}];
fullMap = Join[momMap, loopMap];

AMFlowInfo["Family"] = HPT3;
AMFlowInfo["Loop"] = {kk1, kk2};
AMFlowInfo["Leg"] = {pp1, pp2, pp3, pp4, pp5, pp6};
AMFlowInfo["Conservation"] = {pp6 -> -pp1-pp2-pp3-pp4-pp5};

kin = ReadList["/home/dschiebe/PhD_Files/TriangleHeptagon3/SetUp/mandelstam_kinematics.txt", Expression];
kin = Select[kin, MatchQ[#, (p[_]^2 -> _)]&];
sp  = ReadList["/home/dschiebe/PhD_Files/TriangleHeptagon3/SetUp/mandelstam_scalarproducts.txt", Expression];
AMFlowInfo["Replacement"] = Join[kin, sp] /. fullMap;

(* HPT3 propagators: mass insertion is on propagator 8 (p1+..+p5 chain), NOT propagator 7 as in HPT1 *)
AMFlowInfo["Propagator"] = {
  k[1]^2, (k[1]+p[1])^2, (k[2]-k[1])^2, (k[2]+p[1])^2, (k[2]+p[1]+p[2])^2,
  (k[2]+p[1]+p[2]+p[3])^2, (k[2]+p[1]+p[2]+p[3]+p[4])^2,
  (k[2]+p[1]+p[2]+p[3]+p[4]+p[5])^2 - mt2, k[2]^2,
  (k[1]+p[2])^2, (k[1]+p[3])^2, (k[1]+p[4])^2, (k[1]+p[5])^2
} /. fullMap;

AMFlowInfo["Numeric"] = Get["/home/dschiebe/PhD_Files/TriangleHeptagon3/BoundaryConditions/PhysicalPhaseSpacePoint.m"];
AMFlowInfo["NThread"] = 20;

ints = Get["/tmp/claude-1005/-home-dschiebe/56e49e41-7c21-4ed2-89f2-8dd66aa77786/scratchpad/hpt3_union_targets.m"];
target = (j[HPT3, Sequence @@ #]) & /@ ints;
Print["number of target integrals: ", Length[target]];

precision = 15;
epsorder = 7;

sol = SolveIntegrals[target, precision, epsorder];
Put[sol, "/home/dschiebe/PhD_Files/TriangleHeptagon3/BoundaryConditions/AMFlowRun1/sol_hpt3_combined_eps7"];
Print["DONE"];
Quit[];
