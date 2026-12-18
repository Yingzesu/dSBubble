(* Primary pipeline: existing ordered Mathematica MPL -> physical SK sums.
   No Python output or final physical formula is read here. K=1 throughout. *)
ClearAll["Global`*"];
root=DirectoryName[$InputFileName];
Get[FileNameJoin[{root,"lib","mpl.wl"}]];
ordered=Get[FileNameJoin[{root,"inputs","ordered_mpl.m"}]]["I"];
mixed=Get[FileNameJoin[{root,"results","mixed_mpl.m"}]];
kin={k1->1/(u v),k2->1/v,kt->(1+u)/(u v),K->1};
oc=Association@Table[n->(caExpr /@ ordered[n+2]),{n,-2,0}];
mc=mixed["CanonicalCoefficients"];
den=(1-2ep)(1-2(1+delta)ep);
(* Coefficients multiplying fhat_4,fhat_5,fhat_6 or Fhat_1,Fhat_2,Fhat_3. *)
redT3={-1/delta^2,k1/(2delta),k2/(2delta)}/den;
redT4={0,-ep/(2(1-2ep)kt),-ep/(2(1-2ep)kt)};
(* exp(2 delta gamma ep) Gamma(1+delta ep)^2; only weight <=2 is required. *)
timeGamma=1+Zeta[2]delta^2 ep^2;
redM3=2timeGamma/delta^2/den {-1,-delta k1/2,delta k2/2};
redM4=-ep timeGamma/((1-2ep)(k1-k2)){0,1,1};
combine[vec_,indices_,red_]:=Module[{pc},
 pc=Table[Coefficient[Normal@Series[red[[i]],{ep,0,2}],ep,j]/.kin,{i,3},{j,0,2}];
 Association@Table[n->caAdd@@Flatten[Table[
 caScale[vec[n-j][[indices[[i]]]],pc[[i,j+1]]],{j,0,n+2},{i,3}]],{n,-2,0}]];
t3=combine[oc,{4,5,6},redT3];t4=combine[oc,{4,5,6},redT4];
m3=combine[mc,{1,2,3},redM3];m4=combine[mc,{1,2,3},redM4];
cross[a_Association]:=Map[caExpr[caClassical[caToExpression[#]]/.{u->1/u,v->u v}]&,a];
x3=cross[t3];x4=cross[t4];
Print["ORDERED_CROSSING_COMPLETE"];
s3=Association@Table[n->caAdd[caScale[caRe[caAdd[t3[n],x3[n]]],2],m3[n]],{n,-2,0}];
s4=Association@Table[n->caAdd[caScale[caRe[caAdd[t4[n],x4[n]]],-2],m4[n]],{n,-2,0}];
finiteDelta[a_Association]:=caClean[Map[Function[c,Module[{q=Together[c],val},
 val=If[TrueQ[(Denominator[q]/.delta->0)===0],Limit[q,delta->0],q/.delta->0];
 If[!FreeQ[val,Indeterminate|ComplexInfinity|DirectedInfinity],caFail["uncancelled delta pole",q]];val]],a]];
p3=finiteDelta /@ s3;p4=finiteDelta /@ s4;
components[ta_,xa_,ma_,sign_]:=Module[{pp},
 pp=Association@Table[n->caScale[caAdd[ta[n],xa[n]],sign],{n,-2,0}];
 <|"++"->pp,"--"->Map[Map[caConjugate],pp],
 "+-"->Map[caScale[#,1/2]&,ma],"-+"->Map[caScale[#,1/2]&,ma]|>];
c3=components[t3,x3,m3,1];c4=components[t4,x4,m4,-1];
assemblyQ[cs_,s_]:=And@@Table[caZeroQ[caAdd[
 caAdd@@Table[cs[tag][n],{tag,{"++","--","+-","-+"}}],caScale[s[n],-1]]],{n,-2,0}];
checks=<|"DeltaPoleCancellationPhi3"->FreeQ[Values[p3],delta],
 "DeltaPoleCancellationPhi4"->FreeQ[Values[p4],delta],
 "EulerGammaAbsent"->FreeQ[{Values[p3],Values[p4]},EulerGamma],
 "Phi4DoublePoleZero"->caZeroQ[p4[-2]],
 "FourComponentAssemblyPhi3"->assemblyQ[c3,s3],
 "FourComponentAssemblyPhi4"->assemblyQ[c4,s4]|>;
If[!And@@Values[checks],caFail["physical checks",checks]];
Put[<|"OrderedPhi3"->t3,"CrossedPhi3"->x3,"MixedPhi3"->m3,
 "OrderedPhi4"->t4,"CrossedPhi4"->x4,"MixedPhi4"->m4,
 "SumBeforeDeltaLimitPhi3"->s3,"SumBeforeDeltaLimitPhi4"->s4,
 "Phi3"->p3,"Phi4"->p4,"Checks"->checks,
 "SKComponentsPhi3"->c3,"SKComponentsPhi4"->c4,
 "ReductionCoefficients"-><|"Tphi3"->redT3,"Tphi4"->redT4,"Mphi3"->redM3,"Mphi4"->redM4|>,
 "Conventions"->"K=1; k1=1/(u v), k2=1/v, 0<u,v<1. phi3=2Re(T12+T21)+M; phi4=-2Re(T12+T21)+M. Orders ep^-2 through ep^0."|>,
 FileNameJoin[{root,"results","sk_sum.m"}]];
