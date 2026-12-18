ClearAll["Global`*"];
Get[FileNameJoin[{DirectoryName[$InputFileName],"family.wl"}]];
$HistoryLength=0;
construction=Get[FileNameJoin[{projectDir,"construction.m"}]];
masterData=bReadMasters[reductionDir,"masters"];
If[masterData===$Failed || masterData["Count"]!=10,
 Print["FATAL master count: ",InputForm[masterData]];Exit[2]];
masters=masterData["Integrals"];
toNum=Dispatch@Get[FileNameJoin[{reductionDir,"result","repBTheta2num.m"}]];
fromNum=Dispatch@Get[FileNameJoin[{reductionDir,"result","repkira2BTheta.m"}]];
rules=Get[FileNameJoin[{reductionDir,"results","Tuserweight","kira_list.m"}]];
Print["Specializing the freshly computed generic rules (not the old epsilon table) ..."];
specializedRules=rules/.HoldPattern[Rule[lhs_,rhs_]]:>
 Rule[lhs,Collect[rhs/.specialization,_Tuserweight,Together]];
rulesDispatch=Dispatch[specializedRules];
reduce[expr_]:=Module[{out},
 out=Expand[(bCanonicalize[Expand[expr/.K^2->ks2]]/.bZeroRules)/.toNum];
 out=FixedPoint[Expand[#/.rulesDispatch]&,out];
 out=Expand[out/.fromNum/.specialization/.ks2->K^2];
 If[!FreeQ[out,_Tuserweight],Print["FATAL unmapped integral"];Exit[3]];
 Collect[out,_BTop|_BDelta,Together]];
closure[expr_]:=Complement[DeleteDuplicates@Cases[expr,_BTop|_BDelta,Infinity],masters];
Print["Reducing the current geometric lifts in the fresh full-family table ..."];
reducedBasis=reduce /@ unreducedBasis;
If[closure[reducedBasis]!={},Print["FATAL basis closure ",closure[reducedBasis]];Exit[4]];
H=coefficientRow[#,masters]& /@ reducedBasis;
det=Factor[Det[H]];
If[zeroQ[det],Print["FATAL singular basis"];Exit[5]];
Put[<|"Masters"->masters,"UnreducedBasis"->unreducedBasis,
 "ReducedBasis"->reducedBasis,"BasisTransform"->H,"Determinant"->det|>,
 FileNameJoin[{projectDir,"basis_reductions.m"}]];
Print["Basis determinant: ",InputForm[det]];

(* Guesses are tests only; failed guesses do not replace exact dlog lifts. *)
shortCandidates=Join[contactBasis,{
 eta^2 K/ep (BTop[0,-1,1,2]-BTop[-1,0,1,2]-BTop[-1,-1,1,3]),
 2 delta(2 ep-1) BTop[0,-1,1,1],
 2 delta(2 ep-1) BTop[-1,0,1,1],
 -eta K BTop[0,-1,1,2],eta K BTop[-1,0,1,2],
 eta^2/ep(-BTop[-1,-1,0,3]+(4 ep-1)BTop[-1,-1,1,2]),
 eta^2 K BTop[-1,-1,2,2]}];
shortChecks=MapThread[matrixZeroQ[coefficientRow[reduce[#1]-#2,masters]]&,
 {shortCandidates,reducedBasis}];
Print["Short candidate identity checks: ",InputForm[shortChecks]];

Print["Differentiating and reducing in k1,k2,K (literal spatial derivative) ..."];
rawDerivatives=Association@Table[var->(reduce[dIntegral[#,var]]& /@ masters),{var,{k1,k2,K}}];
directDerivatives=Association@Table[var->(reduce[dExpression[#,var]]& /@ unreducedBasis),{var,{k1,k2,K}}];
derivativeClosure=closure[Join[Values[rawDerivatives],Values[directDerivatives]]];
Put[<|"Masters"->masters,"RawDerivatives"->rawDerivatives,
 "DirectDerivatives"->directDerivatives,"Closure"->derivativeClosure|>,
 FileNameJoin[{projectDir,"derivative_reductions.m"}]];
If[derivativeClosure!={},
 Print["FATAL derivative closure: ",InputForm[derivativeClosure]];Exit[6]];
rawA=Map[(coefficientRow[#,masters]& /@ #)&,rawDerivatives];
Hinv=Together[Inverse[H]];
canonicalA=Association@Table[var->Together[(D[H,var]+H.rawA[var]).Hinv],{var,{k1,k2,K}}];
derivativeAgreement=Association@Table[var->matrixZeroQ[
 (coefficientRow[#,masters]& /@ directDerivatives[var])-(D[H,var]+H.rawA[var])],{var,{k1,k2,K}}];
Print["Direct derivative checks: ",InputForm[derivativeAgreement]];
epsilonChecks=Association@Table[var->matrixZeroQ[D[canonicalA[var]/ep,ep]],{var,{k1,k2,K}}];
Print["Strict epsilon checks: ",InputForm[epsilonChecks]];
eulerCheck=matrixZeroQ[k1 canonicalA[k1]+k2 canonicalA[k2]+K canonicalA[K]-commonDegree IdentityMatrix[10]];
curvature[a_,xx_,b_,yy_]:=Together[D[b,xx]-D[a,yy]+b.a-a.b];
flatChecks=Association@Table[ToString[pair,InputForm]->matrixZeroQ[
 curvature[canonicalA[pair[[1]]],pair[[1]],canonicalA[pair[[2]]],pair[[2]]]],
 {pair,{{k1,k2},{k1,K},{k2,K}}}];
Put[<|"Regulators"->specialization,"Masters"->masters,"Basis"->unreducedBasis,
 "ReducedBasis"->reducedBasis,"BasisTransform"->H,"Determinant"->det,
 "RawMatrices"->rawA,"CanonicalMatrices"->canonicalA,
 "DirectDerivatives"->directDerivatives,"ShortCandidates"->shortCandidates,
 "ShortChecks"->shortChecks,"CommonDegree"->commonDegree,
 "Checks"-><|"DerivativeAgreement"->derivativeAgreement,"StrictEpsilon"->epsilonChecks,
 "Euler"->eulerCheck,"Flatness"->flatChecks|>|>,FileNameJoin[{projectDir,"three_scale_cde.m"}]];
If[!TrueQ[And@@Join[Values[derivativeAgreement],Values[epsilonChecks],Values[flatChecks],{eulerCheck}]],
 Print["FATAL canonical checks failed; saved diagnostics"];Exit[7]];

(* The checks above use fhat. The final dimensional dlog connection uses
   f=K^(-commonDegree) fhat, just as the current equal-regulator reference. *)
unscaledCanonicalA=canonicalA;
canonicalA=Association@Table[var->Together[unscaledCanonicalA[var]-
 If[var===K,commonDegree/K IdentityMatrix[10],0]],{var,{k1,k2,K}}];
dimensionlessEulerCheck=matrixZeroQ[
 k1 canonicalA[k1]+k2 canonicalA[k2]+K canonicalA[K]];

(* Extract eight dimensional letters without constructing x,y first. *)
letters={K,k1,k2,K-k1,K+k1,K-k2,K+k2,k1+k2};
residueAt[mat_,var_,root_]:=Map[
 If[zeroQ[#],0,Together[Limit[(var-root)#,var->root]]]&,mat,{2}];
residues={
 residueAt[canonicalA[K]/ep,K,0],
 residueAt[canonicalA[k1]/ep,k1,0],
 residueAt[canonicalA[k2]/ep,k2,0],
 residueAt[canonicalA[k1]/ep,k1,K],
 residueAt[canonicalA[k1]/ep,k1,-K],
 residueAt[canonicalA[k2]/ep,k2,K],
 residueAt[canonicalA[k2]/ep,k2,-K],
 residueAt[canonicalA[k1]/ep,k1,-k2]};
dlogChecks=Association@Table[var->matrixZeroQ[canonicalA[var]-ep Sum[
 residues[[j]] D[Log[letters[[j]]],var],{j,Length[letters]}]],{var,{k1,k2,K}}];
constantResidues=And@@(FreeQ[#,k1|k2|K|ep]& /@ Flatten[residues]);
Print["Dimensional dlog checks: ",InputForm[dlogChecks],"; constant residues: ",constantResidues];
If[!TrueQ[And@@Values[dlogChecks] && constantResidues],Exit[8]];

(* Optional historical delta=1 regression is omitted from this current-paper package. *)
regression=<||>;

(* Pull back the verified dimensionless connection to blow-up coordinates. *)
xyA=<|x->Together[(-K/x^2 canonicalA[k1])/.{k1->K/x,k2->K/y}],
 y->Together[(-K/y^2 canonicalA[k2])/.{k1->K/x,k2->K/y}]|>;
uvA=<|u->Together[v xyA[x]/.{x->u v,y->v}],
 v->Together[(u xyA[x]+xyA[y])/.{x->u v,y->v}]|>;
uvLetters={u,v,1-u v,1+u v,1-v,1+v,1+u};
uvResidues={residues[[2]]*(-1)+residues[[4]]*(-1)+residues[[5]]*(-1)+residues[[8]]*(-1),
 -residues[[2]]-residues[[3]]-residues[[4]]-residues[[5]]-residues[[6]]-residues[[7]]-residues[[8]],
 residues[[4]],residues[[5]],residues[[6]],residues[[7]],residues[[8]]};
uvChecks=Association@Table[var->matrixZeroQ[uvA[var]-ep Sum[
 uvResidues[[j]] D[Log[uvLetters[[j]]],var],{j,7}]],{var,{u,v}}];
commute=matrixZeroQ[uvResidues[[1]].uvResidues[[2]]-uvResidues[[2]].uvResidues[[1]]];
blockChecks=And@@Flatten[Table[matrixZeroQ[
 r[[groups[[i]],Flatten[Drop[groups,i]]]]],{r,residues},
 {groups,{{Range[3],Range[4,6],Range[7,9],{10}}}},{i,1,3}]];
result=<|"Regulators"->specialization,"Basis"->unreducedBasis,
 "ShortCandidates"->shortCandidates,"ShortChecks"->shortChecks,
 "ScaleRemovalFactor"->K^(-commonDegree),"ThreeScaleMatrices"->canonicalA,
 "UnscaledThreeScaleMatrices"->unscaledCanonicalA,
 "Letters"->letters,"Residues"->AssociationThread[letters,residues],
 "Blowup"-><|"Variables"->{u,v},"Definition"->{k1->K/(u v),k2->K/v},
 "Matrices"->uvA,"Letters"->uvLetters,"Residues"->AssociationThread[uvLetters,uvResidues],
 "Ru"->uvResidues[[1]],"Rv"->uvResidues[[2]]|>,
 "Checks"-><|"DerivativeAgreement"->derivativeAgreement,"EpsilonForm"->epsilonChecks,
 "Euler"->eulerCheck,"DimensionlessEuler"->dimensionlessEulerCheck,
 "Flatness"->flatChecks,"Dlog"->dlogChecks,
 "ConstantResidues"->constantResidues,
 "BlowupDlog"->uvChecks,"CommutingBoundaryResidues"->commute,
 "BlockTriangular"->blockChecks|>,
 "Provenance"-><|"IBPGenerator"->FileNameJoin[{Nest[DirectoryName,DirectoryName[$InputFileName],2],"research","ibp","ibp.wl"}],
 "KiraRules"->FileNameJoin[{reductionDir,"results","Tuserweight","kira_list.m"}],
 "KiraRulesSHA256"->FileHash[FileNameJoin[{reductionDir,"results","Tuserweight","kira_list.m"}],"SHA256"],
 "Construction"->FileNameJoin[{projectDir,"construction.m"}]|>|>;
Put[result,FileNameJoin[{projectDir,"cde.m"}]];
Put[result["Checks"],FileNameJoin[{projectDir,"canonical_checks.m"}]];
Print["FINAL CHECKS ",InputForm[result["Checks"]]];
If[!TrueQ[And@@Join[Values[regression],Values[uvChecks],
 {commute,blockChecks,dimensionlessEulerCheck}]],Exit[9]];
