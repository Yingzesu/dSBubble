(* Explicit component expansion for the current delta-epsilon basis.
   Inputs are only the accepted CDE and the boundary Gamma coefficients.
   No Kira reduction, basis change or numerical integration is performed. *)
ClearAll["Global`*"];
root=FileNameJoin[{Nest[DirectoryName,DirectoryName[$InputFileName],2],"research","ordered"}];
c=Get[FileNameJoin[{root,"cde.m"}]];
b=Get[FileNameJoin[{root,"boundary.m"}]];
res=Together[c["Blowup"]["Residues"]];
ul={0,-1,1/v,-1/v}; vl={0,1,-1};
um=Lookup[res,{u,1+u,1-u v,1+u v}];
vm=Lookup[res,{v,1-v,1+v}];
bc=b["OptionalPureCoefficients"];
zeroQ[x_]:=And@@(Together[#]===0& /@ Flatten[{x}]);
wordApply[m_,letters_,0,z_,vec_]:=vec;
wordApply[m_,letters_,n_,z_,vec_]:=Total[Table[
  GPL[letters[[w]],z] Fold[#2.#1&,vec,Reverse[m[[w]]]],
  {w,Tuples[Range[Length[letters]],n]}]];
raw=Association@Table[n->Expand[Sum[
  wordApply[um,ul,p,u,wordApply[vm,vl,q,v,bc[n-2-p-q]]],
  {p,0,n},{q,0,n-p}]],{n,0,3}];
reference=Association@Table[n->Expand[Sum[
  (2(delta-1)EulerGamma)^j/Factorial[j] *
  b["GPLLaurentCoefficientsThroughEpsilonOne"][n-2-j],
  {j,0,n}]],{n,0,3}];
comparison=Association@Table[n->zeroQ[raw[n]-reference[n]],{n,0,3}];
Print["Component recursion comparison: ",InputForm[comparison]];
(* Extract the known common phase solely to reduce repeated terms in print:
   A_n = [epsilon^n] exp(i pi delta epsilon) epsilon^2 f.
   The displayed I3 uses -i pi delta I2 + pi^2 delta^2 I1/2
   + i pi^3 delta^3 I0/6 plus A3. This is not a new integral basis. *)
realPart=Association@Table[n->Expand[Sum[
  (I Pi delta)^j/Factorial[j] raw[n-j],{j,0,n}]],{n,0,3}];
elementaryRules={
  GPL[word_List,z_]/;Length[word]>0 && SameQ@@word :>
    (Switch[First[word],0,Log[z],-1,Log[1+z],
      1,Log[1-z],1/v,Log[1-u v],-1/v,Log[1+u v],
      _,GPL[{First[word]},z]])^Length[word]/Factorial[Length[word]]};
(* Shuffle reduction into a Lyndon-word basis, separately at each endpoint.
   The longest Lyndon prefix gives the Chen--Fox--Lyndon factorization.
   A non-Lyndon word is the lexicographically largest term in the shuffle
   of its nonincreasing Lyndon factors, allowing triangular elimination. *)
shuffle[{},a_List]:={a}; shuffle[a_List,{}]:={a};
shuffle[a_List,b_List]:=shuffle[a,b]=Join[
 Prepend[#,First[a]]& /@ shuffle[Rest[a],b],
 Prepend[#,First[b]]& /@ shuffle[a,Rest[b]]];
less[a_,bb_]:=Module[{j=1,n=Min[Length[a],Length[bb]]},
 While[j<=n && a[[j]]===bb[[j]],j++];
 If[j<=n,a[[j]]<bb[[j]],Length[a]<Length[bb]]];
lyndon[w_]:=Length[w]==1 || And@@Table[less[w,Drop[w,j]],{j,1,Length[w]-1}];
factors[{}]:={};
factors[w_]:=Module[{n=Max@Select[Range[Length[w]],lyndon[Take[w,#]]&]},
 Prepend[factors[Drop[w,n]],Take[w,n]]];
reduceWord[w_,z_]:=reduceWord[w,z]=Module[{letters,ww,fs,sh,ct,mult},
 letters=If[z===u,ul,vl]; ww=Flatten[FirstPosition[letters,#]& /@ w];
 If[lyndon[ww],Return[GPL[w,z]/.elementaryRules]];
 fs=factors[ww];
 sh=Fold[Function[{existing,next},Flatten[Function[prior,shuffle[prior,next]] /@ existing,1]],{{}},fs];
 ct=Tally[sh]; mult=Last@First@Select[ct,First[#]===ww&];
 (Times@@(reduceWord[letters[[#]],z]& /@ fs)-
 Total[(Last[#]reduceWord[letters[[First[#]]],z])& /@
 Select[ct,First[#]=!=ww&]])/mult];
shuffleReduce[ex_]:=ex/.GPL[w_List,z_]:>reduceWord[w,z];
collectGPL[ex_]:=Collect[Expand[ex],DeleteDuplicates[Cases[ex,_GPL,Infinity]],Factor];
compact=Map[collectGPL[shuffleReduce[#]]&,realPart];
compactI2=collectGPL[shuffleReduce[raw[2]]];
sizes=Table[{n,i,Length[If[Head[compact[n][[i]]]===Plus,List@@compact[n][[i]],{compact[n][[i]]}]],
 StringLength[ToString[TeXForm[compact[n][[i]]]]]}, {n,{2,3}},{i,10}];
Print["Phase-stripped expression sizes: ",InputForm[sizes]];
(* Historical equal-regulator GPL comparison is not an input to the current solution. *)
firstZero=Association@Table[i->zeroQ[raw[1][[i]]],{i,{3,7,8,10}}];
(* Derivative of the endpoint u; v boundary transport is separately audited
   in limits.wl. *)
gplRules={HoldPattern[Derivative[orders_,1][GPL][word_List,z_]]/;
 (orders===0 || (ListQ[orders] && AllTrue[orders,#===0&])):>
 If[word=={},0,If[Length[word]==1,1,GPL[Rest[word],z]]/(z-First[word])],GPL[{},_]->1};
derivChecks=Association@Table[n->zeroQ[(D[raw[n],u]/.gplRules)-
 (c["Blowup"]["Matrices"][u]/ep).raw[n-1]],{n,1,3}];
shuffleChecks=Association@Table[n->zeroQ[shuffleReduce[realPart[n]-compact[n]]],{n,0,3}];
compactDerivative=Association@Table[n->zeroQ[shuffleReduce[
 (D[compact[n],u]/.gplRules)-(c["Blowup"]["Matrices"][u]/ep).compact[n-1]]],{n,1,3}];
checks=<|"StoredComparison"->comparison,
 "ShuffleCompaction"->shuffleChecks,
 "CompactHorizontalRecursion"->compactDerivative,
 "FirstOrderZeros"->firstZero,"HorizontalRecursion"->derivChecks|>;
Put[<|"I"->raw,"PhaseStripped"->realPart,"CompactPhaseStripped"->compact,
 "CompactI2"->compactI2,"Sizes"->sizes,"Checks"->checks|>,
 FileNameJoin[{root,"mpl.m"}]];
Print["ALL CHECKS: ",InputForm[checks]];
If[!And@@Flatten[Values /@ Values[checks]],Exit[1]];
