ClearAll["Global`*"];
Get[FileNameJoin[{DirectoryName[$InputFileName],"family.wl"}]];
If[FileExistsQ[FileNameJoin[{reductionDir,"userSystem","ibp.kira"}]],
 Print["Refusing to overwrite an existing generated workspace."];Exit[2]];

(* Preflight: geometry, index mapping, symmetry, and K derivative. *)
bp=((q+l)^2-K^2)(K^2-(q-l)^2);
wedge[f_,g_]:=Together[Det[{{D[Log[f],q],D[Log[f],l]},
 {D[Log[g],q],D[Log[g],l]}}]];
minusRoot=(K-q+l)/(K+q-l);
checks=Join[bConsistencyChecks[],<|
 "NegativePochhammer"->zeroQ[timeFactor[-1]-1/eta],
 "PochhammerRecurrence"->And@@Table[
  zeroQ[timeFactor[a+1]-(a+1+eta) timeFactor[a]],{a,-3,3}],
 "RadialDlogGeometry"->zeroQ[-wedge[minusRoot,q]/2
  -K((q+l)^2-K^2)/(q bp)],
 "BaikovDerivative"->zeroQ[D[bp,q]/(2 q)+D[bp,l]/(2 l)-4 K^2],
 "ContactHasNoLoopTimeSource"->FreeQ[dIntegral[BDelta[0,1,2],K],_BTop],
 "BareIntegralDerivativeTargets"->zeroQ[
  dExpression[BTop[0,0,0,0],k1]+BTop[1,0,0,0]],
 "EqualRegulatorFirstThree"->matrixZeroQ[(topLift[[1;;3]]/.delta->1)-
  {ep^2 K BTop[-1,-1,2,2],-ep K BTop[0,-1,1,2],ep K BTop[-1,0,1,2]}]
 |>];
Print["PREFLIGHT ",InputForm[checks]];
If[!And@@Values[checks],Exit[3]];

derivatives=Flatten[Table[dExpression[expr,var],
 {expr,Join[unreducedBasis,rawMasterCandidates]},{var,{k1,k2,K}}]];
targets=DeleteDuplicates@bCanonicalize@Join[rawMasterCandidates,
 Cases[Join[unreducedBasis,derivatives],_BTop|_BDelta,Infinity]];
Print["Generating full T+C equations with independent d,rho1,rho2 ..."];
equations=bSeedAllRect[Range[-3,4],Range[-3,4],Range[-6,8],Range[momentumSeedMin,momentumSeedMax],Range[momentumSeedMin,momentumSeedMax]];
settings=ExportBThetaDeltaSystem[reductionDir,equations,
 Cases[targets,_BTop],Cases[targets,_BDelta],"ReductionMode"->"Exact","Parallel"->4,
 "Settings"-><|"SpecializationAfterReduction"->specialization,
 "CurrentRadialSeed"->Last[lowerSeeds],"DirectSpatialKDerivative"->True,
 "Preflight"->checks,"SeedRanges"->{{-3,4},{-6,8},{momentumSeedMin,momentumSeedMax}}|>];
Export[FileNameJoin[{reductionDir,"run.sh"}],
 "#!/bin/sh\nset -eu\n# No cleanup/reset in this independent workspace.\nexec \"${KIRA_BIN:-kira}\" --parallel=\"${KIRA_PARALLEL:-4}\" jobs.yaml\n","Text"];
Put[<|"Regulators"->specialization,"TimeRegulator"->eta,
 "Measure"->"exp(3 EulerGamma ep) d^d p / pi^((d-1)/2), unchanged",
 "LowerSeeds"->lowerSeeds,"QuotientPeriods"->quotientPeriods,
 "TopLifts"->topLift,"Basis"->unreducedBasis,"CommonDegree"->commonDegree,
 "Derivatives"->derivatives,"Checks"->checks,"Settings"->settings|>,
 FileNameJoin[{projectDir,"construction.m"}]];
Print["Generated ",InputForm[settings]];
