(* Method B: E1<->E2 crossing by direct GPL transformation with PolyLogTools (ToFibrationBasis),
   g_B(u,v) = f(1/u, u v) rewritten in the fibration basis {u, v} (u-GPLs with v-dependent letters,
   v-GPLs with constant letters).  Compared exactly with method A (crossed_methodA.m).
   Plus an independent numerical check with GiNaC (ginsh): f evaluated directly at (1/u, u v) vs g_A at (u,v). *)
ClearAll["Global`*"];
here=DirectoryName[$InputFileName]; phys=ParentDirectory[ParentDirectory[here]];
(* Set HPL_PATH and POLYLOGTOOLS_PATH to the installation directories;
   put ginsh on PATH or set GINSH to its executable. *)
ginshBin=Replace[Environment["GINSH"], $Failed -> "ginsh"];
$HPLPath=Environment["HPL_PATH"]; AppendTo[$Path,$HPLPath];
$PolyLogPath=Environment["POLYLOGTOOLS_PATH"];
SetDirectory[$PolyLogPath]; Get["PolyLogTools.m"]; ResetDirectory[];
Get[FileNameJoin[{phys,"lib","mpl.wl"}]];
fI=Get[FileNameJoin[{phys,"inputs","ordered_mpl.m"}]]["I"];
gA=Get[FileNameJoin[{here,"crossed_methodA.m"}]]["g"];
phi={u->1/u,v->u v};
canon[x_]:=x/.GPL[w_List,z_]:>GPL[Together/@w,z];
caEq[a_,b_]:=caZeroQ[caAdd[caExpr[canon[a]],caScale[caExpr[canon[b]],-1]]];
(* ---------- analytic: ToFibrationBasis on every distinct crossed GPL ---------- *)
fx=Table[fI[n][[i]]/.phi,{n,0,3},{i,10}];
gl=Union@Cases[fx,GPL[_List,_],Infinity];
Print["distinct crossed GPLs: ",Length[gl]];
toG[GPL[w_List,z_]]:=If[w==={},1,G@@Append[w,z]];
fromG[x_]:=x/.G[a___,z_]/;(z===u||z===v):>GPL[{a},z];
t0=AbsoluteTime[];
rules=Table[Module[{r=ToFibrationBasis[toG[g],{u,v}]},
   r=fromG[r];
   If[!FreeQ[r,G],Print["FAIL leftover G: ",InputForm[g]," -> ",InputForm[r]];Exit[1]];
   g->r],{g,gl}];
Print["ToFibrationBasis done in ",Round[AbsoluteTime[]-t0]," s"];
Print["constants appearing: ",Union@Cases[rules[[All,2]],_Zeta|_Log|_PolyLog|Pi|_MZV|_mzv,Infinity]];
gB=Association@Table[n->Expand[fx[[n+1]]/.rules],{n,0,3}];
cmp=Table[{n,i,caEq[gB[n][[i]],gA[n][[i]]]},{n,0,3},{i,10}];
Print["CHECK method B = method A, all 10 components, weights 0..3: ",And@@Flatten[cmp[[All,All,3]]]];
If[!And@@Flatten[cmp[[All,All,3]]],Print["mismatches: ",Select[Flatten[cmp,1],!Last[#]&]]];
Put[gB,FileNameJoin[{here,"crossed_methodB.m"}]];
(* ---------- numerical: GiNaC directly on f(1/u,uv) and on g_A(u,v) ---------- *)
pts={{u->1/3,v->2/5,delta->3/7},{u->5/7,v->1/4,delta->-11/5},{u->1/10,v->9/10,delta->2}};
ginsh[gs_List]:=Module[{inp,out,vals},
  inp="Digits=45;\n"<>StringJoin[("evalf(G({"<>StringRiffle[ToString[InputForm[#]]&/@#[[1]],","]<>"},"<>ToString[InputForm[#[[2]]]]<>"));\n")&/@gs];
  out=RunProcess[{ginshBin},"StandardOutput",inp];
  vals=ToExpression[StringReplace[#,{"E"->"*^"}]]&/@Select[StringTrim/@StringSplit[out,"\n"],#=!=""&];
  If[Length[vals]=!=Length[gs]+1,Print["FAIL ginsh output length ",Length[vals]," vs ",Length[gs]+1];Print[out];Exit[1]];
  Thread[(GPL@@@gs)->Rest[vals]]];
devs=Table[Module[{F,Gx,gls,vr},
  F=Table[(fI[n][[i]]/.phi)/.pt,{n,{2,3}},{i,10}];
  Gx=Table[gA[n][[i]]/.pt,{n,{2,3}},{i,10}];
  gls=Union@Cases[{F,Gx},GPL[w_List,z_]/;w=!={},Infinity];
  vr=ginsh[List@@@gls];
  Max[Abs[N[(F/.GPL[{},_]->1/.vr)-(Gx/.GPL[{},_]->1/.vr),30]]]],{pt,pts}];
Print["GiNaC: max |f(1/u,uv) - g_A(u,v)| at weights 2,3 for the 3 points: ",devs];
Print["CHECK GiNaC numerical crossing: ",Max[devs]<10^-25];
Print["METHOD_B_DONE"];
