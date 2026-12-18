(* Massless phi3 bubble: SK sum from the existing ordered/mixed MPL solutions.
   Mirrors physical/phi3_phi4.wl conventions exactly (K=1, k1=1/(u v), k2=1/v, 0<u,v<1):
     ordered piece = coefficients x ordered["I"];  mixed piece = coefficients x timeGamma/(delta^2 ep^2) x mixed CanonicalCoefficients,
     timeGamma = Exp[2 delta EulerGamma ep] Gamma[1+delta ep]^2.
   Massless: S = -2 Re[T12+T21] + 2 X.  Outputs ep^-3 .. ep^-1 (crossing uses the weight<=2 classical map of lib/mpl.wl). *)
ClearAll["Global`*"];
here=DirectoryName[$InputFileName]; root=ParentDirectory[here];
Get[FileNameJoin[{root,"lib","mpl.wl"}]];
ordered=Get[FileNameJoin[{root,"inputs","ordered_mpl.m"}]]["I"];
mixed=Get[FileNameJoin[{root,"results","mixed_mpl.m"}]];
coef=Get[FileNameJoin[{here,"massless_coefficients.m"}]];
kin={k1->1/(u v),k2->1/v};
oc=Association@Table[n->(caExpr /@ ordered[n+2]),{n,-2,1}];
mc=mixed["CanonicalCoefficients"];
timeGamma=Exp[Sum[2(-1)^j Zeta[j](delta ep)^j/j,{j,2,4}]];   (* = e^{2 delta gamma ep} Gamma(1+delta ep)^2 through ep^4 *)
nmax=-1;
(* generic Laurent combination: out[n] = Sum_i Sum_j c_i^(j) vec[n-j][[idx_i]] *)
combine[vec_,idx_List,cs_List,nlo_,nhi_]:=Module[{ser,jmin=-4},
 ser=Table[Table[SeriesCoefficient[cs[[i]],{ep,0,j}],{j,jmin,nhi+2}],{i,Length[idx]}];
 Association@Table[n->caAdd[caConst[0],Sequence@@Flatten[Table[
   If[KeyExistsQ[vec,n-j],caScale[vec[n-j][[idx[[i]]]],Together[ser[[i,j-jmin+1]]/.kin]],<||>],
   {i,Length[idx]},{j,jmin,nhi+2}]]],{n,nlo,nhi}]];
cross[a_Association]:=Map[caExpr[caClassical[caToExpression[#]]/.{u->1/u,v->u v}]&,a];
(* ---- check 1: the generic code reproduces the stored conformal phi3 SK sum (sk_sum.m) ---- *)
den=(1-2ep)(1-2(1+delta)ep);
t3=combine[oc,{4,5,6},{-1/delta^2,k1/(2delta),k2/(2delta)}/den,-2,0];
m3=combine[mc,{1,2,3},2timeGamma/delta^2/den {-1,-delta k1/2,delta k2/2},-2,0];
s3=Association@Table[n->caAdd[caScale[caRe[caAdd[t3[n],cross[t3][n]]],2],m3[n]],{n,-2,0}];
stored=Get[FileNameJoin[{root,"results","sk_sum.m"}]]["SumBeforeDeltaLimitPhi3"];
chk1=And@@Table[caZeroQ[caAdd[s3[n],caScale[stored[n],-1]]],{n,-2,0}];
Print["CHECK conformal phi3 reproduced: ",chk1];
If[!chk1,caFail["conformal check",0]];
(* ---- massless ---- *)
cT=coef["cT"]/.dl->delta; cM=coef["cM"]/.dl->delta;
T12=combine[oc,{1,4,5,6},{cT[1],cT[4],cT[5],cT[6]},-3,nmax];
T21=cross[T12];
X=combine[mc,{1,2,3},timeGamma/(delta^2 ep^2){cM[1],cM[2],cM[3]},-3,nmax];
comp=<|"++"->Association@Table[n->caScale[caAdd[T12[n],T21[n]],-1],{n,-3,nmax}]|>;
comp["--"]=Map[caConjugate,comp["++"],{2}];
comp["+-"]=X; comp["-+"]=X;
S=Association@Table[n->caAdd@@Table[comp[t][n],{t,{"++","--","+-","-+"}}],{n,-3,nmax}];
Do[Print["S order ep^",n,": #terms ",Length[S[n]],"  denominators ",InputForm[Union@Flatten[FactorList[Denominator[Together[#]]][[All,1]]&/@Values[S[n]]]]],{n,-3,nmax}];
Do[Print["S order ep^",n," delta-Laurent leading power: ",
  Min[Table[Exponent[Numerator[Together[c]],delta,Min]-Exponent[Denominator[Together[c]],delta,Min],{c,Values[S[n]]}]]],{n,-3,nmax}];
Do[Print["COMPONENT ",t," order ep^",n," delta-leading: ",
  If[Length[comp[t][n]]==0,"zero",Min[Table[Exponent[Numerator[Together[c]],delta,Min]-Exponent[Denominator[Together[c]],delta,Min],{c,Values[comp[t][n]]}]]]],{t,{"++","+-"}},{n,-3,nmax}];
Put[<|"S"->Map[caToExpression,S],"Components"->Map[Map[caToExpression],comp],
  "Conventions"->"K=1; k1=1/(u v), k2=1/v, 0<u,v<1; S=-2Re(T12+T21)+2X; normalisation as physical/phi3_phi4.wl"|>,
 FileNameJoin[{here,"massless_phi3_result.m"}]];
Put[Map[caClassical[caToExpression[#]]&,S],FileNameJoin[{here,"massless_phi3_classical.m"}]];
Print["MASSLESS_PHI3_DONE"];
