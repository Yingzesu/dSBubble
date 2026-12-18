(* Print the current components without one-letter GPL aliases.
   Computational log variables below are substituted out of the output. *)
ClearAll["Global`*"];
root=FileNameJoin[{Nest[DirectoryName,DirectoryName[$InputFileName],2],"research","ordered"}];
x=Get[FileNameJoin[{root,"mpl.m"}]];
zeroQ[ex_]:=And@@(Together[#]===0& /@ Flatten[{ex}]);
toLogs={Log[u]->lu,Log[v]->lv,Log[1+u]->lp,Log[1+v]->lq,
 Log[1-u v]->lmuv,Log[1+u v]->lpuv,Log[1-v]->lmv,Log[2]->l2};
fromLogs={lu->Log[u],lv->Log[v],lp->Log[1+u],lq->Log[1+v],
 lmuv->Log[1-u v],lpuv->Log[1+u v],lmv->Log[1-v],l2->Log[2],
 ll->Log[u v/(1+u)],mm->Log[v/(1+v)]};
polycompact[ex_]:=Module[{num,den,cands,orders},
 num=Numerator[Together[ex]]; den=Denominator[Together[ex]];
 orders={{ll,mm,lu,lp,lv,lq,lmuv,lpuv,lmv,l2,delta},
 {delta,lmuv,lpuv,lmv,lu,lp,lv,lq,ll,mm,l2},
 {lmuv,lpuv,lmv,l2,lu,lp,lv,lq,ll,mm,delta}};
 cands=Join[{Factor[ex],FactorTerms[ex]},
  Table[Collect[ex,ord,Factor],{ord,orders}],
  Table[Normal[HornerForm[num,ord]]/Factor[den],{ord,orders}],
  Table[Collect[num,ord,Factor]/Factor[den],{ord,orders}]];
 First@MinimalBy[cands,StringLength[tex[#/.fromLogs]]&]];
relogs[ex_,variant_]:=Module[{a,vars,out},
 a=Expand[ex/.toLogs];
 a=Switch[variant,1,a/.lu->ll+lp-lv,2,a/.{lu->ll+lp-lv,lv->mm+lq},_,a];
 vars=DeleteDuplicates[Cases[a,_GPL,Infinity]];
 out=Collect[a,vars,polycompact];
 out/.fromLogs];
tex0[ex_]:=StringReplace[ToString[TeXForm[ex]],{
 "\\text{delta}"->"\\delta","\\zeta (2)"->"\\zeta(2)","\\zeta (3)"->"\\zeta(3)",
 " i "->" \\ii ","\\log (2)"->"\\log 2","\\log ^2(2)"->"\\log^2 2",
 "\\log ^3(2)"->"\\log^3 2","\\log (u)"->"\\log u","\\log (v)"->"\\log v",
 "\\log (u+1)"->"\\log(1+u)","\\log (v+1)"->"\\log(1+v)",
 "\\log (u v+1)"->"\\log(1+uv)","\\log (1-u v)"->"\\log(1-uv)"}];
tex[ex_]:=Module[{g,atoms,a,s,rules},
 g=DeleteDuplicates[Cases[ex,_GPL,Infinity]];
 atoms=Table[Symbol["gplatom"<>ToString[j]],{j,Length[g]}];
 a=ex/.Thread[g->atoms];
 s=tex0[a];
 rules=Table["\\text{gplatom"<>ToString[j]<>"}"->
   "G\\bigl("<>StringRiffle[tex0 /@ g[[j,1]],","]<>";"<>tex0[g[[j,2]]]<>"\\bigr)",
   {j,Length[g]}];
 StringReplace[s,rules]];
best[ex_]:=First@MinimalBy[Table[relogs[ex,j],{j,0,2}],StringLength[tex[#]]&];
r2=best /@ x["CompactPhaseStripped"][2];
r3=best /@ x["CompactPhaseStripped"][3];
(* Reuse already printed lower-order components, rather than inventing
   names for log(2), transport matrices, or phase-stripped coefficients. *)
i2=best /@ x["CompactI2"];
checks=<|"I2LogCollection"->zeroQ[(i2-x["CompactI2"])/.toLogs],
 "PhasePartReality"->FreeQ[r2,I]&&FreeQ[r3,I]|>;
(* Log collection is equality in the positive chamber: undo ll=lu-lp+lv
   and mm=lv-lq instead of asking Simplify to guess branches. *)
undo[ex_]:=ex/.{Log[u v/(1+u)]->Log[u]+Log[v]-Log[1+u],
 Log[v/(1+v)]->Log[v]-Log[1+v]};
checks["I2LogCollection"]=zeroQ[undo[i2]-x["CompactI2"]];
checks["R2LogCollection"]=zeroQ[undo[r2]-x["CompactPhaseStripped"][2]];
checks["R3LogCollection"]=zeroQ[undo[r3]-x["CompactPhaseStripped"][3]];
terms[ex_]:=If[Head[ex]===Plus,List@@ex,{ex}];
(* One algebraic term per input line; the next formatter packs lines using
   measured TeX width. It may split polynomial coefficients but never
   changes their values. *)
rawTerms[ex_]:=tex /@ terms[ex];
oneLetter={GPL[{a_},z_]:>Switch[a,0,Log[z],-1,Log[1+z],1,Log[1-z],
 1/v,Log[1-u v],-1/v,Log[1+u v]]};
simpleR3=best /@ (x["PhaseStripped"][3]/.oneLetter);
simpleI2=best /@ (x["I"][2]/.oneLetter);
groupRepeated[ex_]:=Module[{ts=terms[ex],plain,other,records,groups,out},
 plain=Select[ts,Length[Cases[#,_GPL,Infinity]]==1 &&
   FreeQ[Together[#/First[Cases[#,_GPL,Infinity]]],_Log]&];
 other=Complement[ts,plain];
 records=Table[Module[{g=First[Cases[t,_GPL,Infinity]],cf,nc},
  cf=Factor[Together[t/g]];
  nc=First@MinimalBy[{cf,-cf},StringLength[ToString[InputForm[#]]]&];
  {nc,Together[cf/nc]g}],{t,plain}];
 groups=GatherBy[records,First];
 out=Join[(First[First[#]]Total[#[[All,2]]]& /@ groups),other];
 If[!zeroQ[Total[out]-ex],Print["FATAL: repeated coefficient grouping"];Exit[2]];
 out];
simpleGroups2=groupRepeated /@ simpleI2;
simpleGroups3=groupRepeated /@ simpleR3;
checks["PrintedI2Exact"]=zeroQ[undo[simpleI2]-(x["I"][2]/.oneLetter)];
checks["PrintedRealI3Exact"]=zeroQ[undo[simpleR3]-(x["PhaseStripped"][3]/.oneLetter)];
Print["Unshuffled explicit sizes: ",InputForm[Table[{i,StringLength[tex[simpleI2[[i]]]],StringLength[tex[simpleR3[[i]]]],
 Length[terms[simpleR3[[i]]]]},{i,4,10}]]];
data=<|"Checks"->checks,
 "I2"->Table[<|"component"->i,"terms"->rawTerms[i2[[i]]]|>,{i,4,10}],
 "R3"->Table[<|"component"->i,"terms"->rawTerms[r3[[i]]]|>,{i,4,10}],
 "SimpleI2"->Table[<|"component"->i,"terms"->rawTerms[simpleI2[[i]]]|>,{i,4,10}],
 "SimpleR3"->Table[<|"component"->i,"terms"->rawTerms[simpleR3[[i]]]|>,{i,4,10}],
 "GroupedI2"->Table[<|"component"->i,"terms"->(tex /@ simpleGroups2[[i]])|>,{i,4,10}],
 "GroupedR3"->Table[<|"component"->i,"terms"->(tex /@ simpleGroups3[[i]])|>,{i,4,10}]|>;
Put[<|"I2"->i2,"R3"->r3,"PrintedI2"->simpleI2,"PrintedRealI3"->simpleR3,
 "GroupedI2"->simpleGroups2,"GroupedRealI3"->simpleGroups3,"Checks"->checks|>,
 FileNameJoin[{root,"printed_mpl.m"}]];
Export[FileNameJoin[{root,"mpl_terms.json"}],data,"RawJSON"];
Print["PRINT CHECKS: ",InputForm[checks]];
Print["Compact output sizes: ",InputForm[Table[{i,StringLength[tex[i2[[i]]]],StringLength[tex[r3[[i]]]]},{i,4,10}]]];
If[!And@@Values[checks],Exit[1]];
