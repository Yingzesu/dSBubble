(* Final audits use only the freshly constructed symbolic outputs. *)
ClearAll["Global`*"];
Get[FileNameJoin[{DirectoryName[$InputFileName],"family.wl"}]];
cde=Get[FileNameJoin[{projectDir,"cde.m"}]];
bd=Get[FileNameJoin[{projectDir,"boundary.m"}]];
If[!And@@Values[bd["Checks"]],Print["FATAL boundary checks"];Exit[2]];
br=Get[FileNameJoin[{projectDir,"basis_reductions.m"}]];
res=Values[cde["Residues"]];
zeroResidues=res/.delta->0;
finiteResidues=FreeQ[zeroResidues,Indeterminate|ComplexInfinity|DirectedInfinity];
det=br["Determinant"];
simpleDegeneracy=zeroQ[det/.delta->0] && !zeroQ[Limit[det/delta,delta->0]];
compactAmps=Values[bd["CompactGammaAmplitudes"]];
combinedBoundary=Together[Transpose[bd["ModeVectors"]].compactAmps];
zeroBoundary=combinedBoundary/.delta->0;
zeroAmps=compactAmps/.delta->0;
expectedZeroBoundary={zeroAmps[[1]],zeroAmps[[2]],zeroAmps[[3]],
 -zeroAmps[[1]]/2,0,zeroAmps[[5]],0,0,zeroAmps[[2]]/2,zeroAmps[[3]]/2};
finiteBoundary=FreeQ[zeroBoundary,Indeterminate|ComplexInfinity|DirectedInfinity];
zeroBoundaryCheck=matrixZeroQ[zeroBoundary-expectedZeroBoundary];

(* At generic delta the gamma products prove UT to all orders after the
   optional common factor. Also check every saved coefficient explicitly. *)
weightSet[0]:={};
weightSet[expr_]/;FreeQ[expr,Pi|_Log|_Zeta|_GPL|EulerGamma]:={0};
weightSet[Pi]:={1};weightSet[Log[_]]:={1};
weightSet[Zeta[n_Integer]]:={n};weightSet[GPL[word_List,_]]:={Length[word]};
weightSet[expr_Plus]:=Union@@(weightSet /@ List@@expr);
weightSet[expr_Times]:=Fold[
 DeleteDuplicates[Flatten[Outer[Plus,#1,#2]]]&, {0},weightSet /@ List@@expr];
weightSet[Power[base_,n_Integer]]:=n weightSet[base];
weightSet[expr_]:={"unrecognized"};
pure=bd["OptionalPureCoefficients"];
weightChecks=Association@Table[n->And@@Table[
 zeroQ[expr] || weightSet[expr]=={n+2},{expr,pure[n]}],{n,Keys[pure]}];
gammaLinearCheck=matrixZeroQ[bd["LinearLogCoefficients"]+
 2(delta-1)EulerGamma -(-I Pi delta+Log[2]{-2,-2,2,-2,0,0,-2,2})];

(* GPL endpoint differentiation verifies the horizontal recursion directly.
   The vertical recursion is checked before multiplication by the horizontal
   transport. Flatness then extends that boundary solution to both variables. *)
gplDerivativeRules={
 HoldPattern[Derivative[orders_,1][GPL][word_List,z_]]/;
  (orders===0 || (ListQ[orders] && AllTrue[orders,#===0&])):>
  If[word=={},0,If[Length[word]==1,1,GPL[Rest[word],z]]/(z-First[word])],
 GPL[{},_]->1};
coeff=bd["GPLLaurentCoefficientsThroughEpsilonOne"];
lowest=bd["LaurentLowestPower"];
horizontalChecks=Association@Table[n->matrixZeroQ[
 (D[coeff[n],u]/.gplDerivativeRules)-
 (cde["Blowup"]["Matrices"][u]/ep).coeff[n-1]],{n,lowest+1,1}];
uvr=Values[cde["Blowup"]["Residues"]];
vm=uvr[[{2,5,6}]];vl={0,1,-1};
vop[0]:=IdentityMatrix[10];
vop[n_]:=Total[Table[(Dot@@vm[[word]])GPL[vl[[word]],v],
 {word,Tuples[Range[3],n]}]];
vconnection=vm[[1]]/v+vm[[2]]/(v-1)+vm[[3]]/(v+1);
verticalChecks=Association@Table[n->matrixZeroQ[
 (D[vop[n],v]/.gplDerivativeRules)-vconnection.vop[n-1]],{n,1,3}];
If[!And@@Join[Values[horizontalChecks],Values[verticalChecks]],
 Put[<|"FirstVerticalOperator"->vop[1],
  "FirstVerticalDerivative"->D[vop[1],v],
  "DerivativeRules"->gplDerivativeRules,
  "FirstVerticalDifference"->Together[(D[vop[1],v]/.gplDerivativeRules)-vconnection],
  "FirstHorizontalDifference"->Together[(D[coeff[lowest+1],u]/.gplDerivativeRules)-
   (cde["Blowup"]["Matrices"][u]/ep).coeff[lowest]]|>,
  FileNameJoin[{projectDir,"mpl_diagnostics.m"}]]];
tangentCompatibility=And@@Table[matrixZeroQ[
 uvr[[1]].uvr[[j]]-uvr[[j]].uvr[[1]]],{j,{2,5,6}}];

(* Save the explicit matrices as nonzero entry lists too: row,column,value.
   These are a lossless presentation of the same full 10x10 residues. *)
sparseEntries[mat_]:=Flatten[Table[If[zeroQ[mat[[i,j]]],Nothing,
 {i,j,Factor[mat[[i,j]]]}],{i,10},{j,10}],1];
sparseMatrices=<|"Order"->"contact(1:3),H(4:6),V(7:9),terminal(10)",
 "Dimensional"->Map[sparseEntries,cde["Residues"]],
 "Blowup"->Map[sparseEntries,cde["Blowup"]["Residues"]]|>;
Put[sparseMatrices,FileNameJoin[{projectDir,"residue_nonzero_entries.m"}]];
checks=<|"FiniteDeltaZeroResidues"->finiteResidues,
 "BasisTransformSimpleZeroAtDeltaZero"->simpleDegeneracy,
 "FiniteNormalizedBoundaryDeltaZero"->finiteBoundary,
 "ExactBoundaryDeltaZeroFormula"->zeroBoundaryCheck,
 "PureLaurentWeightChecks"->weightChecks,
 "AllOrderGammaLinearNormalization"->gammaLinearCheck,
 "HorizontalGPLRecursion"->horizontalChecks,
 "VerticalGPLRecursion"->verticalChecks,
 "TangentialCompatibility"->tangentCompatibility|>;
Put[<|"Checks"->checks,"DeltaZeroResidues"->zeroResidues,
 "DeltaZeroBoundary"->zeroBoundary,"DeltaZeroAmplitudes"->zeroAmps,
 "DeterminantDividedByDeltaLimit"->Limit[det/delta,delta->0],
 "Caveat"->"Limits concern regulator-normalized canonical combinations, not unnormalized negative-time-power integrals. Generic mode decomposition is not invertible at delta=0."|>,
 FileNameJoin[{projectDir,"limits.m"}]];
Print["LIMIT/GPL CHECKS ",InputForm[checks]];
If[!TrueQ[And@@Join[Select[Values[checks],BooleanQ],
 Flatten[Values /@ Select[Values[checks],AssociationQ]]]],Exit[3]];
