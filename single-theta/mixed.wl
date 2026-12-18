(* Current paper generic-delta mixed basis; reads package-local inputs only. *)
ClearAll["Global`*"];
root=DirectoryName[$InputFileName];
src=FileNameJoin[{root,"research","mixed"}];
a=Get[FileNameJoin[{src,"cde.m"}]];
(* Build the generic-delta mixed residues directly in current paper order. *)
c=Get[FileNameJoin[{root,"research","ordered","cde.m"}]];
r=c["Residues"];ord=Range[4,10];
mr=Association@Table[w->Together[(r[Switch[w,k1,k1,K-k1,K+k1,K+k1,K-k1,k1-k2,k1+k2,_,w]]-
 If[w===K,2(1+delta)IdentityMatrix[10],0])[[ord,ord]]],
 {w,{K,k1,k2,K-k1,K+k1,K-k2,K+k2,k1-k2}}];
checks=Association@Table[w->And@@Flatten[Map[Together[#]===0&,(mr[w]/.delta->1)-a["Residues"][w],{2}]],{w,Keys[mr]}];
fb={-K/ep Jm[0,0,1,3]-delta K Jm[1,0,1,2]-delta K Jm[0,1,1,2],
 -2(2ep-1)/ep Jm[1,0,1,1],2(2ep-1)/ep Jm[0,1,1,1],
 K Jm[1,0,1,2],K Jm[0,1,1,2],
 -Jm[0,0,0,3]/ep+(4ep-1)Jm[0,0,1,2]/ep,K Jm[0,0,2,2]};
to=Dispatch@Get[FileNameJoin[{src,"result","repJm2num.m"}]];
from=Dispatch@Get[FileNameJoin[{src,"result","repkira2Jm.m"}]];
rules=Dispatch@Get[FileNameJoin[{src,"results","Tuserweight","kira_list.m"}]];
canon[expr_]:=expr/.Jm[n1_,n2_,b1_,b2_]:>If[OrderedQ[{b1,b2}],Jm[n1,n2,b1,b2],Jm[n1,n2,b2,b1]];
reduce[expr_]:=Together[Expand[Expand[canon[expr/.K^2->ks2]]/.to]/.rules/.from/.ks2->K^2];
basisChecks=Table[Together[reduce[fb[[j]]/.delta->1]-a["ReducedDlogBasis"][[j]]]===0,{j,7}];
If[!And@@Join[Values[checks],basisChecks],Print["MISMATCH ",checks," ",basisChecks];Exit[2]];
Put[<|"Basis"->fb,"BasisSymbols"->Table[F[j],{j,7}],"Residues"->mr,
 "Regulators"->{d->3-2ep,rho1->delta ep,rho2->delta ep},
 "Derivation"->"Sign continuation of current generic-delta ordered top quotient in the latest paper order; no new mixed Kira run",
 "DeltaOneMatchesReorderedKiraResult"->checks,"DeltaOneShortBasisIdentities"->basisChecks|>,
 FileNameJoin[{root,"mixed.m"}]];
Export[FileNameJoin[{root,"checks","mixed_basis_checks.json"}],<|
 "Residues"->Association[KeyValueMap[ToString[#1,InputForm]->#2&,checks]],
 "ShortBasis"->basisChecks,"SourcePermutation"->{4,5,6,2,3,7,1}|>,"RawJSON"];
Print["CURRENT_MIXED_CHECKS ",checks," ",basisChecks];
