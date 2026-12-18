(* Build the current mixed MPL solution from its current CDE and region-derived boundary.
   This program does not read Python outputs, the ordered solution, or chapter-7 claims. *)
ClearAll["Global`*"];
root=DirectoryName[$InputFileName];
Get[FileNameJoin[{root,"lib","mpl.wl"}]];
Get[FileNameJoin[{root,"lib","gamma.wl"}]];
mixed=Get[FileNameJoin[{root,"inputs","mixed_cde.m"}]];
r=mixed["Residues"];basis=mixed["Basis"]/.K->1;
rho=delta ep;dim=3-2ep;
measure=Exp[(1+2delta)EulerGamma ep];
bubble[b1_,b2_]:=If[MemberQ[{b1,b2},0],0,
 Sqrt[Pi]measure Gamma[(b1+b2-dim)/2]Gamma[(dim-b1)/2]Gamma[(dim-b2)/2]/
 (Gamma[b1/2]Gamma[b2/2]Gamma[dim-(b1+b2)/2])];
leadingRegions[Jm[n1_,n2_,b1_,b2_]]:=Module[{out={},a1=n1+rho,a2=n2+rho,c,pw,pref,cc},
 c=2-b1-b2-2ep;pw=3-b1-b2;
 If[n1==0&&n2==0,AppendTo[out,{mode[delta,2delta],bubble[b1,b2]}]];
 pref=2^(b1+b2-2+2ep)Sqrt[Pi]measure/Gamma[3/2-ep];
 If[n1==0&&pw-n2==0,AppendTo[out,{mode[delta,2+2delta],pref Gamma[c+1]Gamma[a2-c-1]/Gamma[a2]}]];
 If[pw-n1-n2==0,cc=c-a2;AppendTo[out,{mode[2+2delta,2+2delta],pref Gamma[cc+1]Gamma[a1-cc-1]/Gamma[a1]}]];
 If[!((n1!=0||pw-n2<=0)&&pw-n1-n2<=0),caFail["additional region powers required",{n1,n2,b1,b2}]];
 out];
pairs={mode[delta,2delta],mode[delta,2+2delta],mode[2+2delta,2+2delta]};
regions=Association@Table[p->ConstantArray[0,7],{p,pairs}];
Do[ints=DeleteDuplicates@Cases[basis[[i]],_Jm,{0,Infinity}];
 Do[cf=Coefficient[Expand[basis[[i]]],int];
 Do[p=term[[1]];vec=regions[p];vec[[i]]+=cf term[[2]];regions[p]=vec,{term,leadingRegions[int]}],{int,ints}],{i,7}];
ru=-(r[k1]+r[K-k1]+r[K+k1]+r[k1-k2]);rv=2(1+delta)IdentityMatrix[7]+r[K];
(* Test exact Gamma identities after integer shifts; retain residuals if any. *)
exactEigenChecks=Association@Table[p->And@@(TrueQ[Together[PowerExpand[glNormalize[#]]]===0]& /@
 Flatten[{ru.regions[p]-p[[1]]regions[p],rv.regions[p]-p[[2]]regions[p]}]),{p,pairs}];
Print["EXACT_REGION_EIGENVECTORS ",InputForm[exactEigenChecks]];
If[!And@@Values[exactEigenChecks],caFail["mixed boundary eigenvectors",exactEigenChecks]];
(* Fhat = exp(-2 delta EulerGamma ep) F. The conversion is regulator-only,
   so it leaves the CDE unchanged. Time Gamma factors are restored downstream. *)
series=glLaurent[Exp[-2delta EulerGamma ep]#,1]& /@ Total[Values[regions]];
bc=Association@Table[n->(Together[Coefficient[#,ep,n]]& /@ series),{n,-2,1}];
If[!FreeQ[Values[bc],EulerGamma],caFail["mixed Gamma-free normalization",bc]];
Put[<|"ExactRegions"->regions,"BoundaryCoefficients"->bc,"ExactEigenChecks"->exactEigenChecks,
 "Normalization"->"Fhat=exp(-2 delta EulerGamma ep) F; K=1"|>,FileNameJoin[{root,"results","mixed_boundary.m"}]];
ul={0,1,1/v,-1/v};vl={0,1,-1};
um={ru,r[k1-k2],r[K-k1],r[K+k1]};vm={rv,r[K-k2],r[K+k2]};
kinRules={k1->1/(u v),k2->1/v,K->1};
full[var_]:=Total@KeyValueMap[With[{w=Together[#1/.kinRules]},D[w,var]/w #2]&,r];
fullU=full[u];fullV=full[v];
zeroMatrixQ[m_]:=And@@(TrueQ[Together[#]===0]& /@ Flatten[m]);
connectionChecks=<|
 "ScaleResidueSum"->zeroMatrixQ[Total[Values[r]]+2(1+delta)IdentityMatrix[7]],
 "UPartialFractions"->zeroMatrixQ[fullU-Sum[um[[j]]/(u-ul[[j]]),{j,4}]],
 "VBoundaryPartialFractions"->zeroMatrixQ[(Map[Together,fullV,{2}]/.u->0)-Sum[vm[[j]]/(v-vl[[j]]),{j,3}]],
 "ClosedConnection"->zeroMatrixQ[D[fullU,v]-D[fullV,u]],
 "FlatConnection"->zeroMatrixQ[fullU.fullV-fullV.fullU],
 "CompatibleTangentialLimit"->zeroMatrixQ[ru.Sum[vm[[j]]/(v-vl[[j]]),{j,3}]-Sum[vm[[j]]/(v-vl[[j]]),{j,3}].ru]|>;
Print["MIXED_CONNECTION_CHECKS ",InputForm[connectionChecks]];
If[!And@@Values[connectionChecks],caFail["mixed connection",connectionChecks]];
segment[letters_,mats_,0,z_]:=IdentityMatrix[7];
segment[letters_,mats_,j_,z_]:=Total[Table[(Dot@@mats[[word]])GPL[letters[[word]],z],{word,Tuples[Range[Length[letters]],j]}]];
coeff=Association@Table[n->Expand[Sum[segment[ul,um,j,u].segment[vl,vm,jj,v].bc[n-j-jj],
 {j,0,n+2},{jj,0,n+2-j}]],{n,-2,1}];
canon=Map[caExpr /@ #&,coeff];
matCanon[m_,vec_]:=Table[caAdd@@Table[caScale[vec[[j]],m[[i,j]]],{j,7}],{i,7}];
au=Sum[um[[j]]/(u-ul[[j]]),{j,4}];av0=Sum[vm[[j]]/(v-vl[[j]]),{j,3}];
checks=Association@Table[n-><|
 "URecursion"->And@@MapThread[caZeroQ[caAdd[#1,caScale[#2,-1]]]&, {caD[#,u]& /@ canon[n],matCanon[au,canon[n-1]]}],
 "VBoundaryRecursion"->And@@MapThread[caZeroQ[caAdd[#1,caScale[#2,-1]]]&, {caD[caReg[#,u],v]& /@ canon[n],matCanon[av0,caReg[#,u]& /@ canon[n-1]]}],
 "TangentialBoundary"->And@@Table[caZeroQ[caAdd[caReg[caReg[canon[n][[i]],u],v],caConst[-bc[n][[i]]]]],{i,7}]|>,{n,-1,1}];
Print["MIXED_MPL_CHECKS ",InputForm[checks]];
If[!And@@Flatten[Values /@ Values[checks]],caFail["mixed MPL checks",checks]];
Put[<|"Coefficients"->coeff,"CanonicalCoefficients"->canon,"BoundaryCoefficients"->bc,
 "UResidues"->AssociationThread[ul,um],"VResidues"->AssociationThread[vl,vm],
 "Checks"->checks,"ConnectionChecks"->connectionChecks,
 "Definition"->"Fhat=Sum[ep^n Coefficients[n],{n,-2,1}]+O[ep^2]; F=exp(2 delta EulerGamma ep) Fhat"|>,
 FileNameJoin[{root,"results","mixed_mpl.m"}]];
Print["MIXED_MPL_COMPLETE"];
