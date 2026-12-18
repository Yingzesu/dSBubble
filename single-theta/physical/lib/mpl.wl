(* Exact shuffle/fibration algebra in the real chamber 0<u<1, 0<v<1.
   All routines are Mathematica code; no Python or external GPL package is used. *)
ClearAll[caW,caFail,caConst,caClean,caAdd,caScale,caShuffle,caMul,caPower,
 caExpr,caLog,caLi2,caInt,caReg,caD,caClassicalGPL,caClassical,
 caConjugate,caRe,caZeroQ,caToExpression];
caFail[tag_,data_]:=(Print["FAIL ",tag," ",InputForm[data]];
 If[Length[$ScriptCommandLine]>0,Exit[1],Abort[]]);
caConst[x_]:=If[TrueQ[x===0],<||>,<|caW[{},{}]->x|>];
caClean[a_Association]:=Select[Map[Together[Expand[#]]&,a],!TrueQ[#===0]&];
caAdd[a___Association]:=caClean[Merge[{a},Total]];
caScale[a_Association,c_]:=If[TrueQ[c===0],<||>,Map[c #&,a]];
caShuffle[{},b_List]:={b};caShuffle[a_List,{}]:={a};
caShuffle[a_List,b_List]:=caShuffle[a,b]=Join[
 Prepend[#,First[a]]& /@ caShuffle[Rest[a],b],
 Prepend[#,First[b]]& /@ caShuffle[a,Rest[b]]];
caMul[a_Association,b_Association]:=Module[{rules={},ka,kb,c},
 Do[ka=First[ra];kb=First[rb];c=Last[ra]Last[rb];
 Do[AppendTo[rules,caW[wu,wv]->c],
 {wu,caShuffle[ka[[1]],kb[[1]]]},{wv,caShuffle[ka[[2]],kb[[2]]]}],
 {ra,Normal[a]},{rb,Normal[b]}];
 If[rules==={},<||>,caClean[Merge[Association /@ (List /@ rules),Total]]]];
caPower[a_Association,n_Integer?NonNegative]:=Nest[caMul[#,a]&,caConst[1],n];
caULetters={0,-1,1,1/v,-1/v};caVLetters={0,-1,1};
caUFactors={u,1+u,1-u,1-u v,1+u v};caVFactors={v,1+v,1-v};
caLog[r_]:=caLog[r]=Module[{x=Together[r],out=<||>,ct=1,hit,ratio,fac,power,sg},
 Do[sg=side[[2]];
 Do[fac=pair[[1]];power=pair[[2]];
 If[FreeQ[fac,u|v],ct*=fac^(sg power),
 hit=SelectFirst[Join[caUFactors,caVFactors],FreeQ[Together[fac/#],u|v]&,Missing["NotFound"]];
 If[MissingQ[hit],caFail["log alphabet",{r,fac}]];
 ratio=Together[fac/hit];ct*=ratio^(sg power);
 out=caAdd[out,caScale[Which[
 MemberQ[caUFactors,hit],<|caW[{caULetters[[First@FirstPosition[caUFactors,hit]]]},{ }]->1|>,
 True,<|caW[{}, {caVLetters[[First@FirstPosition[caVFactors,hit]]]}]->1|>],sg power]]],
 {pair,FactorList[side[[1]]]}],{side,{{Numerator[x],1},{Denominator[x],-1}}}];
 If[!TrueQ[ct>0],caFail["nonpositive log constant",{r,ct}]];
 caAdd[out,caConst[Log[ct]]]];
caReg[a_Association,var_]:=Module[{rules={},k,c},
 Do[k=First[r];c=Last[r];
 If[If[var===u,k[[1]]==={},k[[2]]==={}],
 If[!FreeQ[c,var],c=Limit[c,var->0,Direction->"FromAbove",Assumptions->If[var===u,0<v<1,True]]];
 AppendTo[rules,k->c]],{r,Normal[a]}];
 If[rules==={},<||>,caClean[Association[rules]]]];
caInt[a_Association,var_]:=Module[{rules={},k,p,terms,num,den,root,coeff,alphabet},
 alphabet=If[var===u,caULetters,caVLetters];
 Do[k=First[r];p=Apart[Together[Last[r]],var];
 If[var===v&&k[[1]]=!={},caFail["v integral has u word",r]];
 terms=If[Head[p]===Plus,List@@p,{p}];
 Do[If[TrueQ[t===0],Continue[]];num=Numerator[Together[t]];den=Denominator[Together[t]];
 If[Exponent[den,var]=!=1,caFail["non-dlog coefficient",{t,var}]];
 coeff=Together[num/Coefficient[den,var,1]];
 root=Together[-Coefficient[den,var,0]/Coefficient[den,var,1]];
 If[!FreeQ[coeff,var]||!AnyTrue[alphabet,TrueQ[Together[#-root]===0]&],caFail["pole",{t,root}]];
 AppendTo[rules,If[var===u,caW[Prepend[k[[1]],root],k[[2]]],caW[{},Prepend[k[[2]],root]]]->coeff],
 {t,terms}],{r,Normal[a]}];
 If[rules==={},<||>,caClean[Merge[Association /@ (List /@ rules),Total]]]];
caLi2[r_]:=caLi2[r]=Module[{x=Together[r],var,dl,out,x0,bnd,lg},
 If[FreeQ[x,u|v],Return[caConst[Switch[x,0,0,1,Pi^2/6,-1,-Pi^2/12,1/2,Pi^2/12-Log[2]^2/2,_,PolyLog[2,x]]]]];
 var=If[!FreeQ[x,u],u,v];dl=Together[D[x,var]/x];
 out=caInt[caScale[caLog[1-x],-dl],var];
 x0=Limit[x,var->0,Direction->"FromAbove",Assumptions->If[var===u,0<v<1,True]];
 bnd=Which[x0===-Infinity,
 lg=caLog[-x];caReg[caAdd[caConst[-Pi^2/6],caScale[caMul[lg,lg],-1/2]],var],
 x0===Infinity,caFail["Li2 positive infinity",x],
 TrueQ[Together[x0-1]===0],caConst[Pi^2/6],
 True,caLi2[x0]];
 caAdd[out,bnd]];
caExpr[x_]:=Module[{h=Head[x]},Which[
 TrueQ[x===0],<||>,
 FreeQ[x,_GPL|_Log|_PolyLog],caConst[x],
 h===Plus,caAdd@@(caExpr /@ (List@@x)),
 h===Times,Fold[caMul,caConst[1],caExpr /@ (List@@x)],
 h===Power&&IntegerQ[x[[2]]]&&x[[2]]>=0,caPower[caExpr[x[[1]]],x[[2]]],
 h===GPL,If[x[[1]]==={},caConst[1],Which[x[[2]]===u,<|caW[x[[1]],{}]->1|>,x[[2]]===v,<|caW[{},x[[1]]]->1|>,True,caFail["GPL endpoint",x]]],
 h===Log,If[FreeQ[x,u|v],caConst[x],caLog[x[[1]]]],
 h===PolyLog&&x[[1]]===2,caLi2[x[[2]]],
 True,caFail["unhandled expression",x]]];
caD[a_Association,var_]:=Module[{out=<||>,k,c,der,tail},
 Do[k=First[r];c=Last[r];out=caAdd[out,caConst[0],If[TrueQ[D[c,var]===0],<||>,<|k->D[c,var]|>]];
 If[var===u&&k[[1]]=!={},tail=caW[Rest[k[[1]]],k[[2]]];out=caAdd[out,<|tail->c/(u-First[k[[1]]])|>]];
 If[var===v,If[k[[1]]=!={},caFail["v derivative with parameter-dependent u words",r]];
 If[k[[2]]=!={},tail=caW[{},Rest[k[[2]]]];out=caAdd[out,<|tail->c/(v-First[k[[2]]])|>]]],
 {r,Normal[a]}];caClean[out]];
caClassicalGPL[{},z_]:=1;
caClassicalGPL[{a_},z_]:=If[TrueQ[a===0],Log[z],Log[1-z/a]];
caClassicalGPL[{a_,b_},z_]:=Module[{sample},Which[
 a===0&&b===0,Log[z]^2/2,
 a===0,-PolyLog[2,z/b],
 b===0,Log[z]Log[1-z/a]+PolyLog[2,z/a],
 TrueQ[Together[a-b]===0],Log[1-z/a]^2/2,
 True,sample=N[(1-a/b)/.{u->1/3,v->1/4}];
 If[TrueQ[sample>0],Log[1-a/b]Log[1-z/a]-PolyLog[2,(z-a)/(b-a)]+PolyLog[2,-a/(b-a)],
 caClassicalGPL[{a},z]caClassicalGPL[{b},z]-caClassicalGPL[{b,a},z]]]];
caClassical[x_]:=x/.GPL[w_List,z_]:>caClassicalGPL[w,z];
caConjugate[x_]:=x/.Complex[a_,b_]:>Complex[a,-b];
caRe[a_Association]:=caClean[Map[(#+caConjugate[#])/2&,a]];
caZeroQ[a_Association]:=Length[caClean[a]]===0;
caToExpression[a_Association]:=Total[KeyValueMap[#2 GPL[#1[[1]],u]GPL[#1[[2]],v]&,a]]/.GPL[{},_]->1;
