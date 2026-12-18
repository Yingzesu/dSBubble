(* Massless phi3 SK sum through ep^0, with the E1<->E2 ordering taken from the crossed CDE solution
   (crossing/crossed_methodA.m) instead of the weight<=2 classical map.
   Conventions identical to ../massless_phi3.wl. *)
ClearAll["Global`*"];
here=DirectoryName[$InputFileName]; ml=ParentDirectory[here]; phys=ParentDirectory[ml];
Get[FileNameJoin[{phys,"lib","mpl.wl"}]];
ordered=Get[FileNameJoin[{phys,"inputs","ordered_mpl.m"}]]["I"];
crossed=Get[FileNameJoin[{here,"crossed_methodA.m"}]]["g"];
mixed=Get[FileNameJoin[{phys,"results","mixed_mpl.m"}]];
coef=Get[FileNameJoin[{ml,"massless_coefficients.m"}]];
old=Get[FileNameJoin[{ml,"massless_phi3_result.m"}]];
kin={k1->1/(u v),k2->1/v}; swap={k1->k2,k2->k1};
oc=Association@Table[n->(caExpr /@ ordered[n+2]),{n,-2,1}];
gc=Association@Table[n->(caExpr /@ crossed[n+2]),{n,-2,1}];
mc=mixed["CanonicalCoefficients"];
timeGamma=Exp[Sum[2(-1)^j Zeta[j](delta ep)^j/j,{j,2,5}]];
nmax=0;
combine[vec_,idx_List,cs_List,nlo_,nhi_]:=Module[{ser,jmin=-4},
 ser=Table[Table[SeriesCoefficient[cs[[i]],{ep,0,j}],{j,jmin,nhi+2}],{i,Length[idx]}];
 Association@Table[n->caAdd[caConst[0],Sequence@@Flatten[Table[
   If[KeyExistsQ[vec,n-j],caScale[vec[n-j][[idx[[i]]]],Together[ser[[i,j-jmin+1]]/.kin]],<||>],
   {i,Length[idx]},{j,jmin,nhi+2}]]],{n,nlo,nhi}]];
cT=coef["cT"]/.dl->delta; cM=coef["cM"]/.dl->delta;
idx={1,4,5,6};
T12=combine[oc,idx,cT/@idx,-3,nmax];
T21=combine[gc,idx,(cT[#]/.swap)&/@idx,-3,nmax];
(* contact: coefficient antisymmetric and g_1=f_1, so the f_1 parts of T12 and T21 cancel *)
c1=combine[oc,{1},{cT[1]},-3,nmax]; c1s=combine[gc,{1},{cT[1]/.swap},-3,nmax];
Print["CHECK contact cancels between orderings: ",And@@Table[caZeroQ[caAdd[c1[n],c1s[n]]],{n,-3,nmax}]];
X=combine[mc,{1,2,3},timeGamma/(delta^2 ep^2){cM[1],cM[2],cM[3]},-3,nmax];
comp=<|"++"->Association@Table[n->caScale[caAdd[T12[n],T21[n]],-1],{n,-3,nmax}]|>;
comp["--"]=Map[caConjugate,comp["++"],{2}];
comp["+-"]=X; comp["-+"]=X;
S=Association@Table[n->caAdd@@Table[comp[t][n],{t,{"++","--","+-","-+"}}],{n,-3,nmax}];
chkOld=Table[n->caZeroQ[caAdd[S[n],caScale[caExpr[old["S"][n]],-1]]],{n,-3,-1}];
Print["CHECK ep^-3..-1 identical to the earlier result (classical crossing): ",chkOld];
Print["CHECK S real (Im part zero): ",Table[n->caZeroQ[caAdd[S[n],caScale[Map[caConjugate,S[n]],-1]]],{n,-3,nmax}]];
dlead[a_]:=If[Length[a]==0,"zero",Min[Table[Exponent[Numerator[Together[cc]],delta,Min]-Exponent[Denominator[Together[cc]],delta,Min],{cc,Values[a]}]]];
Do[Print["S ep^",n,": #terms ",Length[S[n]],", leading delta power ",dlead[S[n]],", denominators ",
  InputForm[Union@Flatten[FactorList[Denominator[Together[#]]][[All,1]]&/@Values[S[n]]]]],{n,-3,nmax}];
Do[Print["component ",t," ep^",n,": leading delta power ",dlead[comp[t][n]]],{t,{"++","+-"}},{n,-3,nmax}];
(* delta-pole structure of S^0: Laurent coefficients in delta *)
S0=caToExpression[S[0]];
Put[<|"S"->Map[caToExpression,S],"Components"->Map[Map[caToExpression],comp],
  "Conventions"->"K=1; k1=1/(u v), k2=1/v, 0<u,v<1; S=-2Re(T12+T21)+2X; T21 from the crossed CDE (crossing/methodA.wl)"|>,
 FileNameJoin[{here,"massless_phi3_eps0_result.m"}]];
Print["MASSLESS_EPS0_DONE"];
