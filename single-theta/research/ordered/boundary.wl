(* Boundary modes and region amplitudes for the freshly constructed current
   radial basis. Old boundary constants are NOT construction inputs. *)
ClearAll["Global`*"];
Get[FileNameJoin[{DirectoryName[$InputFileName],"family.wl"}]];
$HistoryLength=0;
cde=Get[FileNameJoin[{projectDir,"cde.m"}]];
If[!TrueQ[And@@Flatten[Values /@ Select[Values[cde["Checks"]],AssociationQ]]
  && And@@Select[Values[cde["Checks"]],BooleanQ]],
 Print["FATAL: canonical checks are not all true"];Exit[2]];
If[!And@@cde["ShortChecks"],Print["FATAL: short representatives not proved"];Exit[3]];
basis=cde["ShortCandidates"];
ru=cde["Blowup"]["Ru"];rv=cde["Blowup"]["Rv"];
dim=3-2 ep;phase=-Exp[-I Pi eta];
bubbleCoefficient[b1_,b2_]:=(Sqrt[Pi] Exp[3 EulerGamma ep] *
 Gamma[(b1+b2-dim)/2]Gamma[(dim-b1)/2]Gamma[(dim-b2)/2]/
 (Gamma[b1/2]Gamma[b2/2]Gamma[dim-(b1+b2)/2]));
angularCoefficient=2 Sqrt[Pi] Exp[3 EulerGamma ep]/Gamma[dim/2];
regionKernel[BTop[a1_,a2_,b1_,b2_],region_]:=Module[
 {alpha=a1+eta,beta=a2+eta,m=dim-b1-b2,nu=a1+a2+2+2 eta},
 Switch[region,
  "Soft",phase Gamma[alpha+1]Gamma[beta+1]bubbleCoefficient[b1,b2],
  "Semihard",phase angularCoefficient 2^(-m)
   Gamma[alpha+1]Gamma[m]Gamma[beta+1-m],
  "Hard",phase angularCoefficient 2^(-m)
   Gamma[m]Gamma[nu-m]Gamma[m-beta-1]Gamma[1-m]/Gamma[-beta]]];
regionPower[BTop[a1_,a2_,b1_,b2_],region_]:=Module[
 {alpha=a1+eta,nu=a1+a2+2+2 eta,m=dim-b1-b2},
 Switch[region,"Soft",{alpha+1,nu},"Semihard",{alpha+1,nu-m},"Hard",{nu-m,nu-m}]];
terms[expr_]:=With[{ex=Expand[expr]},If[Head[ex]===Plus,List@@ex,{ex}]];
regionCoefficient[expr_,region_,target_]:=Total[Table[
 ints=Cases[term,_BTop,Infinity];
 If[Length[ints]!=1,Print["FATAL nonlinear region term"];Exit[4]];
 int=First[ints];
 If[matrixZeroQ[regionPower[int,region]-target],
  (Together[term/int]/.K->1)regionKernel[int,region],0],
 {term,terms[expr]}]];

(* Solve both residue equations, with anchors distinguishing degenerate
   homogeneous directions. This includes the full upstream source, not
   an assumption that each block is homogeneous. *)
vecVariables=Array[vv,10];
modeVector[pair_,anchors_]:=Module[{equations,sol},
 equations=Join[Thread[(ru-pair[[1]]IdentityMatrix[10]).vecVariables==0],
  Thread[(rv-pair[[2]]IdentityMatrix[10]).vecVariables==0],anchors];
 sol=Solve[equations,vecVariables];
 If[Length[sol]!=1 || !FreeQ[vecVariables/.First[sol],Alternatives@@vecVariables],
  Print["FATAL ambiguous mode ",InputForm[{pair,sol}]];Exit[5]];
 Together[vecVariables/.First[sol]]];
contactPair={2 delta,2 delta};softPair={delta,2 delta};
semiPair={delta,2+2 delta};hardPair={2+2 delta,2+2 delta};
vectors=Join[Table[modeVector[contactPair,Thread[Take[vecVariables,3]==UnitVector[3,j]]],{j,3}],
 {modeVector[softPair,Join[Thread[Take[vecVariables,3]=={0,0,0}],
  {vecVariables[[4]]==1,vecVariables[[9]]==0,vecVariables[[10]]==0}]],
 modeVector[semiPair,{vecVariables[[6]]==1}],
 modeVector[hardPair,{vecVariables[[6]]==1}],
 modeVector[softPair,Join[Thread[Take[vecVariables,3]=={0,0,0}],
  {vecVariables[[4]]==0,vecVariables[[9]]==1,vecVariables[[10]]==0}]],
 modeVector[softPair,Join[Thread[Take[vecVariables,3]=={0,0,0}],
  {vecVariables[[4]]==0,vecVariables[[9]]==0,vecVariables[[10]]==1}]]}];
pairs={contactPair,contactPair,contactPair,softPair,semiPair,hardPair,softPair,softPair};
names={"n1","n2","n3","c12","c14","c44","d12","b4"};
Print["Full common mode vectors: ",InputForm[vectors]];

(* Rows are the three H directions; the duals act on (f4,f5,f6). *)
hDirections=Transpose[vectors[[{4,5,6},4;;6]]];
hDuals=Together[Inverse[hDirections]];
c12=regionCoefficient[hDuals[[1]].basis[[4;;6]],"Soft",ep softPair];
c14=regionCoefficient[hDuals[[2]].basis[[4;;6]],"Semihard",ep semiPair];
c44=regionCoefficient[hDuals[[3]].basis[[4;;6]],"Hard",ep hardPair];
d12=regionCoefficient[basis[[9]],"Soft",ep softPair];
b4=regionCoefficient[basis[[10]],"Soft",ep softPair];
contacts=(phase Gamma[1+2 eta] *
 {(1-2 ep)^2/ep^2 bubbleCoefficient[1,1],
  (4 ep-1)/ep bubbleCoefficient[1,2],bubbleCoefficient[2,2]});
amps=Join[contacts,{c12,c14,c44,d12,b4}];
If[!VectorQ[amps] || Length[amps]!=8 || !FreeQ[amps,_Join|_Dot|_BTop],
 Print["FATAL malformed amplitude list: ",InputForm[amps]];Exit[8]];
boundary=Together[Transpose[vectors].amps];
If[!VectorQ[boundary] || Length[boundary]!=10,
 Print["FATAL malformed boundary vector"];Exit[9]];
eigenChecks=Table[matrixZeroQ[(ru-pairs[[j,1]]IdentityMatrix[10]).vectors[[j]]]
 && matrixZeroQ[(rv-pairs[[j,2]]IdentityMatrix[10]).vectors[[j]]],{j,8}];

(* The two absent V homogeneous modes are tested against all simple
   representatives' region lattices and previously determined source modes. *)
absentPairs={{delta,4+2 delta},{4+2 delta,4+2 delta}};
lattices=DeleteDuplicates@Join[
 Flatten[Table[regionPower[int,reg],{int,{BTop[0,-1,1,2],BTop[-1,0,1,2]}},
  {reg,{"Soft","Semihard","Hard"}}],1],ep pairs];
integerDescendantQ[source_,target_]:=And@@(
 IntegerQ[#]&&TrueQ[#>=0]& /@ (Together /@ (target-source)));
absenceChecks=Table[!AnyTrue[lattices,integerDescendantQ[#,ep pair]&],{pair,absentPairs}];

(* Exact Gamma recurrence and duplication expose all Laurent poles. The
   remaining Gamma arguments are 1+s ep, so log-Gamma gives an all-order
   weight check without residual half-integer polygamma constants. *)
normalizedGamma[z_]:=Module[{c=Together[z/.ep->0],s=Together[(z-(z/.ep->0))/ep]},
 Switch[c,0,Gamma[1+s ep]/(s ep),
  1/2,Sqrt[Pi] 2^(-2 s ep)Gamma[1+2 s ep]/Gamma[1+s ep],
  -1/2,Sqrt[Pi] 2^(-2 s ep)Gamma[1+2 s ep]/((s ep-1/2)Gamma[1+s ep]),
  3/2,(s ep+1/2)Sqrt[Pi] 2^(-2 s ep)Gamma[1+2 s ep]/Gamma[1+s ep],
  2,(1+s ep)Gamma[1+s ep],_,Gamma[Expand[z]]]];
normalizedAmps=Factor /@ (amps/.Gamma[z_]:>normalizedGamma[z]);
gammaNumeratorSlopes={{2 delta,2,-1,-1},{2 delta,1,-2,-2},
 {2 delta,2,-2},{delta,delta,2,-1,-1},{delta,delta+2,-1},
 {-1,2+2 delta,2,-delta-2},{delta,delta,1,-2,-2},{delta,delta,2,-2}};
gammaDenominatorSlopes={{1,-2},{-4},{1,-1,-1},{1,-2},{},{-delta},{-4},{1,-1,-1}};
externalLogSlopes=3 EulerGamma-I Pi delta+Log[2]{-2,-2,2,-2,0,0,-2,2};
ampLeadingFactors={2,2,-Pi^2,-2,4/(delta+2),
 delta^2/((delta+2)(delta+1)),2,-Pi^2};
strippedAmps=Factor /@ (normalizedAmps/.{_Gamma->1,
  HoldPattern[Power[E,z_]]/;!FreeQ[z,ep]:>1,
  HoldPattern[Power[2,z_]]/;!FreeQ[z,ep]:>1});
ampPolePowers=(Exponent[Numerator[Together[#]],ep]-
 Exponent[Denominator[Together[#]],ep])& /@ strippedAmps;
compactAmps=Table[ampLeadingFactors[[j]]ep^ampPolePowers[[j]] *
 Exp[externalLogSlopes[[j]]ep] *
 (Times@@(Gamma[1+# ep]& /@ gammaNumeratorSlopes[[j]]))/
 (Times@@(Gamma[1+# ep]& /@ gammaDenominatorSlopes[[j]])),{j,8}];
gammaRatioSimplify[expr_]:=Together[ExpandAll[expr/.
 HoldPattern[Power[2,z_]]/;!FreeQ[z,ep]:>Exp[z Log[2]]]];
compactChecks=MapThread[zeroQ[gammaRatioSimplify[#1/#2]-1]&,{normalizedAmps,compactAmps}];
If[!And@@compactChecks,
 Put[<|"NormalizedAmplitudes"->normalizedAmps,"Stripped"->strippedAmps,
  "Powers"->ampPolePowers,"CompactAmplitudes"->compactAmps,
  "Ratios"->MapThread[Together[#1/#2]&,{normalizedAmps,compactAmps}]|>,
  FileNameJoin[{projectDir,"gamma_diagnostics.m"}]];
 Print["FATAL compact Gamma checks ",InputForm[compactChecks],
  "; powers ",InputForm[ampPolePowers],"; first ratio ",
  InputForm[Together[normalizedAmps[[1]]/compactAmps[[1]]]]];Exit[11]];
Print["Computed amplitude pole powers: ",ampPolePowers];
Print["Expanding the independently matched amplitudes through epsilon^1 ..."];
linearLogs=Table[Together[externalLogSlopes[[j]]-EulerGamma *
 (Total[gammaNumeratorSlopes[[j]]]-Total[gammaDenominatorSlopes[[j]]])],{j,8}];
ampSeries=Table[ampLeadingFactors[[j]]ep^ampPolePowers[[j]] *
 Normal[Series[Exp[linearLogs[[j]]ep+Sum[(-1)^n Zeta[n]/n *
  (Total[gammaNumeratorSlopes[[j]]^n]-Total[gammaDenominatorSlopes[[j]]^n])ep^n,
  {n,2,1-ampPolePowers[[j]]}]],{ep,0,1-ampPolePowers[[j]]}]],{j,8}];
boundarySeries=Expand[Transpose[vectors].ampSeries];
If[!VectorQ[boundarySeries] || Length[boundarySeries]!=10,
 Print["FATAL malformed boundary series"];Exit[10]];
coefficients=Association@Table[n->(Factor /@ (Coefficient[#,ep,n]& /@ boundarySeries)),{n,-4,1}];
lowest=Min[Select[Keys[coefficients],!matrixZeroQ[coefficients[#]]&]];
If[lowest===Infinity || !IntegerQ[lowest],Print["FATAL lowest order"];Exit[6]];
Print["Computed lowest epsilon power: ",lowest];
Print["Leading boundary coefficient: ",InputForm[coefficients[lowest]]];
Print["Subleading boundary coefficient: ",InputForm[coefficients[lowest+1]]];

(* Common normalization factors do not affect the scale CDE. Check the
   minimal gamma_E removal, rather than assume e^(3 gamma_E ep) remains UT. *)
alternateSeries=Expand[Normal[Series[Exp[2(delta-1)EulerGamma ep],{ep,0,3}]]boundarySeries];
alternateCoefficients=Association@Table[n->(Factor /@ (Coefficient[#,ep,n]& /@ alternateSeries)),{n,lowest,1}];
eulerGammaRemoved=FreeQ[Values[alternateCoefficients],EulerGamma];

(* Chen/GPL recursion in the SAME blow-up coordinates. At weight one the
   full dlog primitive is explicit; higher weights are finite GPL word sums. *)
uvLetters=cde["Blowup"]["Letters"];uvResidues=Values[cde["Blowup"]["Residues"]];
w1=Sum[uvResidues[[j]] Log[uvLetters[[j]]],{j,Length[uvLetters]}];
oneFoldChecks=Association@Table[var->matrixZeroQ[D[w1,var]-cde["Blowup"]["Matrices"][var]/ep],{var,{u,v}}];
Uletters={0,1/v,-1/v,-1};Umatrices=uvResidues[[{1,3,4,7}]];
Vletters={0,1,-1};Vmatrices=uvResidues[[{2,5,6}]];
uWord[0]:=IdentityMatrix[10];vWord[0]:=IdentityMatrix[10];
uWord[n_Integer?Positive]:=Total[Table[
 (Dot@@Umatrices[[word]]) GPL[Uletters[[word]],u],{word,Tuples[Range[4],n]}]];
vWord[n_Integer?Positive]:=Total[Table[
 (Dot@@Vmatrices[[word]]) GPL[Vletters[[word]],v],{word,Tuples[Range[3],n]}]];
wordOperators=Association@Table[n->Sum[uWord[p].vWord[n-p],{p,0,n}],{n,0,3}];
gplCoefficients=Association@Table[n->Sum[
 wordOperators[p].coefficients[n-p],{p,0,n-lowest}],{n,lowest,1}];

checks=<|"AllFullModeEigenEquations"->And@@eigenChecks,
 "NoAbsentVModeLattice"->And@@absenceChecks,
 "ExplicitWeightOneDerivative"->And@@Values[oneFoldChecks],
 "LowestOrderComputed"->IntegerQ[lowest],"ExactCompactGammaProducts"->And@@compactChecks,
 "OptionalEulerGammaNormalization"->eulerGammaRemoved|>;
result=<|"Regulators"->specialization,"Basis"->basis,"CommonDegree"->commonDegree,
 "ModeNames"->names,"ModePairs"->pairs,"ModeVectors"->vectors,
 "HDualProjectors"->hDuals,"Amplitudes"->AssociationThread[names,amps],
 "CompactGammaAmplitudes"->AssociationThread[names,compactAmps],
 "AmplitudePolePowers"->AssociationThread[names,ampPolePowers],
 "GammaNumeratorSlopes"->gammaNumeratorSlopes,
 "GammaDenominatorSlopes"->gammaDenominatorSlopes,
 "LinearLogCoefficients"->linearLogs,
 "BoundaryVector"->boundary,"LaurentLowestPower"->lowest,
 "BoundaryLaurentCoefficients"->coefficients,"OptionalPureCoefficients"->alternateCoefficients,
 "OptionalNormalization"->Exp[2(delta-1)EulerGamma ep],
 "GPLWeightOneOperator"->w1,"GPLWordOperators"->wordOperators,
 "GPLLaurentCoefficientsThroughEpsilonOne"->gplCoefficients,
 "GPLPath"->"Tangential (0,0) -> (0,v) -> (u,v), unit tangent convention",
 "AbsentVPairs"->absentPairs,"Lattices"->lattices,"Checks"->checks|>;
Put[result,FileNameJoin[{projectDir,"boundary.m"}]];
Put[checks,FileNameJoin[{projectDir,"boundary_checks.m"}]];
Print["BOUNDARY/GPL CHECKS ",InputForm[checks]];
If[!And@@Values[checks],Exit[7]];
