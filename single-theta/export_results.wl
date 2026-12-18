(* Regenerate the five portable data files from the saved single-ordering calculation. *)
ClearAll["Global`*"];
base=DirectoryName[ExpandFileName[$InputFileName]];
dest=FileNameJoin[{DirectoryName[base],"results"}];
read[name_]:=Get[FileNameJoin[{base,name}]];
write[name_,expr_]:=Put[expr,FileNameJoin[{dest,name<>".m"}]];
Get[FileNameJoin[{base,"physical/lib/mpl.wl"}]];
ordered=read["research/ordered/mpl.m"]["I"];
mixed=read["physical/results/mixed_mpl.m"]["Coefficients"];
sk=read["physical/results/sk_sum.m"];
low=read["physical/massless_phi3/massless_phi3_classical.m"];
read["physical/massless_phi3/crossing/massless_phi3_eps0_classical.m"];
If[!And@@(AssociationQ /@ {ordered,mixed,sk,low})||!ValueQ[S0classical],Exit[1]];
write["ordered_masters",Association@Table[n->ordered[n+2],{n,-2,1}]];
write["mixed_masters",Association@Table[n->Sum[(2 delta EulerGamma)^j/j! mixed[n-j],{j,0,n+2}],{n,-2,1}]];
Do[raw=sk["SumBeforeDeltaLimitPhi"<>ToString[r]];
 write["phi"<>ToString[r],Association@Table[n->(caClassical[caToExpression[raw[n]]]/.{u->E2/E1,v->1/E2}),{n,If[r==3,-2,-1],0}]],{r,{3,4}}];
write["chi3",Append[Association@Table[n->(low[n]/.{u->E2/E1,v->1/E2}),{n,-3,-1}],0->S0classical]];
Print["Exported five Laurent coefficient files."];
