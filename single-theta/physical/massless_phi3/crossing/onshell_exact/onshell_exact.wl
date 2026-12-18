(* On-shell (E1=E2=p) coefficients of the massless phi^3 bubble S through eps^0,
   derived PURELY SYMBOLICALLY from the exact GPL result ../massless_phi3_eps0_result.m.
   Conventions of the input: K=p=1, k1=E1=1/(u v), k2=E2=1/v, 0<u,v<1.
   On-shell point: u->1 (E1=E2), then v->1 (E2=p).
   Method:
   (1) u->1: every G(w;u) whose word starts with the singular letter 1 is rewritten by
       shuffle regularisation as a polynomial in Lu=G(1;u)=log(1-u) with coefficients
       G(w';u), w' not starting with 1 (finite at u=1).  Then u=1 everywhere; the remaining
       G(w';1), letters in {0,+-1,+-1/v}, are converted exactly to the v-fibration basis
       (constant letters) with PolyLogTools ToFibrationBasis.  All v-GPL products are
       linearised with the shuffle product; the coefficients of Lu^k (k>=1) are then
       required to vanish identically (rational functions of v, delta in front of
       linearly independent v-GPLs and constants).
   (2) v->1: the same shuffle regularisation in v with Lv=G(1;v)=log(1-v); v=1; the
       remaining G(w;1), w in {0,+-1}^n not starting with 1, n<=3, are evaluated exactly
       by PolyLogTools/HPL (alternating MZVs -> Log[2], Pi^2, Zeta[3]).  Coefficients of
       Lv^k (k>=1) must vanish identically.
   No numerics are used to determine anything; the only numerics is an optional final
   GiNaC sanity print. *)
ClearAll["Global`*"];
t00=AbsoluteTime[];
here=DirectoryName[$InputFileName]; cross=ParentDirectory[here];
(* Set HPL_PATH and POLYLOGTOOLS_PATH to the installation directories;
   put ginsh on PATH or set GINSH to its executable. *)
ginshBin=Replace[Environment["GINSH"], $Failed -> "ginsh"];
$HPLPath=Environment["HPL_PATH"]; AppendTo[$Path,$HPLPath];
$PolyLogPath=Environment["POLYLOGTOOLS_PATH"];
SetDirectory[$PolyLogPath]; Get["PolyLogTools.m"]; ResetDirectory[];
Print["===== onshell_exact.wl start ",DateString[]," ====="];

inp=Get[FileNameJoin[{cross,"massless_phi3_eps0_result.m"}]];
Print["input conventions: ",inp["Conventions"]];
S0=inp["S"];
Print["input free of I: ",FreeQ[Values[S0],Complex]];

(* ---------- shuffle algebra on words ---------- *)
shuffle[{},b_List]:={b}; shuffle[a_List,{}]:={a};
shuffle[a_List,b_List]:=shuffle[a,b]=Join[Prepend[#,First[a]]&/@shuffle[Rest[a],b],Prepend[#,First[b]]&/@shuffle[a,Rest[b]]];
(* reg[w,L,gw]: G(w;z) as polynomial in L=G(1;z) with coefficients gw[w'], w' not starting with 1 *)
lead1[w_List]:=LengthWhile[w,#===1&];
reg[w_List,L_,gw_]:=Module[{k=lead1[w],wp,others,sh},
  Which[w==={},1, k==0,gw[w], k==Length[w],L^k/k!,
   True, wp=Drop[w,k];
     sh=shuffle[{1},Drop[w,1]];               (* {1} sh 1^{k-1} w' *)
     others=DeleteCases[sh,w,{1},k];          (* drop the k copies of w itself *)
     If[Length[others]=!=Length[sh]-k,Print["FAIL shuffle bookkeeping"];Exit[1]];
     Expand[(L*reg[Drop[w,1],L,gw]-Total[reg[#,L,gw]&/@others])/k]]];

(* linearise products of GPL[...,z] via shuffle *)
lin[e_,z_]:=Module[{x=Expand[e]},
  x=x/.GPL[a_List,z]^n_Integer/;n>1:>Times@@Table[gtmp[a],{n}];
  x=x/.GPL[a_List,z]:>gtmp[a];
  x=Expand[x]//.gtmp[a_]*gtmp[b_]:>Total[gtmp/@shuffle[a,b]];
  Expand[x]/.gtmp[a_]:>GPL[a,z]];

(* ================= step 1: u -> 1 ================= *)
t0=AbsoluteTime[];
gu=Union@Cases[Values[S0],GPL[_List,u],Infinity];
Print["distinct u-GPLs: ",Length[gu],";  divergent at u=1 (leading letter 1): ",Count[gu,GPL[{1,___},u]]];
regU=Thread[gu->(reg[#[[1]],Lu,gU]&/@gu)];
(* after regularisation set u=1: gU[w] -> G(w;1) as function of v *)
gU1=Union@Cases[regU[[All,2]],gU[_],Infinity];
Print["regular words at u=1 to convert: ",Length[gU1]];
toFib[w_List]:=Module[{r=ToFibrationBasis[G@@Append[w,1],{v}]},
  r=r/.G[z__,c_?NumericQ]/;(Union[{z}]==={0}):>Log[c]^Length[{z}]/Length[{z}]!;  (* exact: G(0^n;c)=log^n(c)/n! *)
  r=r/.G[a___,v]:>GPL[{a},v];
  If[!FreeQ[r,G]||!FreeQ[r,HPL]||!FreeQ[r,Complex],Print["FAIL conversion of G(",w,";1): ",InputForm[r]];Exit[1]];
  If[!FreeQ[r/.GPL[_,v]->0,v],Print["FAIL v left outside GPL in ",w]];
  Expand[r]];
convU=Table[gU[w]->toFib[w],{w,gU1[[All,1]]}];
Print["ToFibrationBasis conversions done; letters in v: ",Union@Flatten@Cases[convU[[All,2]],GPL[a_,v]:>a,Infinity],
  "; constants: ",Union@Cases[convU[[All,2]],_Log|_Zeta|Pi|_PolyLog,Infinity]];
Su=Association@Table[n->Module[{x=S0[n]/.regU},
   x=x/.u->1;            (* only rational prefactors and gU contain u now *)
   If[!FreeQ[x,u],Print["FAIL u left"];Exit[1]];
   x=x/.convU; lin[x,v]],{n,-3,0}];
Print["u->1 done in ",Round[AbsoluteTime[]-t0]," s"];
(* check log(1-u) coefficients vanish identically *)
zeroQ[e_]:=Module[{x=Expand[e],objs,cl},
  objs=Union@Cases[x,GPL[_,_]|Log[2]|Pi|Zeta[3],Infinity];
  cl=CoefficientRules[x,objs];
  And@@(Together[#[[2]]]===0&/@cl)];
logU=Table[{n,k,zeroQ[Coefficient[Su[n],Lu,k]]},{n,-3,0},{k,1,3}];
Print["log(1-u)^k coefficients (n,k,vanish?): ",logU];
okU=And@@Flatten[logU[[All,All,3]]];
Print["CHECK all log(1-u) coefficients cancel identically: ",okU];
Su=Map[Expand[#/.Lu->0]&,Su];

(* ================= step 2: v -> 1 ================= *)
t0=AbsoluteTime[];
gv=Union@Cases[Values[Su],GPL[_List,v],Infinity];
Print["distinct v-GPLs after step 1: ",Length[gv],";  letters: ",Union@Flatten[gv[[All,1]]],";  divergent at v=1: ",Count[gv,GPL[{1,___},v]]];
regV=Thread[gv->(reg[#[[1]],Lv,gV]&/@gv)];
gV1=Union@Cases[regV[[All,2]],gV[_],Infinity];
val1[w_List]:=Module[{r=G@@Append[w,1]},
  r=Expand[r];
  If[!FreeQ[r,G]||!FreeQ[r,HPL]||!FreeQ[r,PolyLog]||!FreeQ[r,Complex],Print["FAIL value G(",w,";1)=",InputForm[r]];Exit[1]];
  r];
valV=Table[gV[w]->val1[w],{w,gV1[[All,1]]}];
Print["exact G(w;1) values used:"]; Scan[Print["  G(",#[[1,1]],";1) = ",InputForm[#[[2]]]]&,valV];
Sv=Association@Table[n->Module[{x=Su[n]/.regV},
   x=x/.v->1; If[!FreeQ[x,v],Print["FAIL v left"];Exit[1]];
   Expand[x/.valV]],{n,-3,0}];
logV=Table[{n,k,zeroQ[Coefficient[Sv[n],Lv,k]]},{n,-3,0},{k,1,3}];
Print["log(1-v)^k coefficients (n,k,vanish?): ",logV];
okV=And@@Flatten[logV[[All,All,3]]];
Print["CHECK all log(1-v) coefficients cancel identically: ",okV];
Print["v->1 done in ",Round[AbsoluteTime[]-t0]," s"];
s=Association@Table[n->Collect[Expand[Sv[n]/.Lv->0],{Log[2],Pi,Zeta[3]},Factor],{n,-3,0}];

(* ================= step 3: compare with paper ================= *)
d=delta; L=Log[2];
paper=<|
 -3-> -16/(9 d^2) - 16/(9 d (1+d)),
 -2-> -32(1-L)/(9 d^2) - (320-192 L)/(27 d) - 76/(27(1+d)),
 -1-> -4/(27 d^2)(24 L^2-48 L+Pi^2) - 4/(27 d)(72 L^2-208 L+64+5 Pi^2) + 4(100-3 Pi^2)/(81(1+d)) - 8/81 (72 L^2-297 L+229+6 Pi^2),
 0-> 8/(27 d^2)(8 L^3-24 L^2+Pi^2 L-Pi^2+26 Zeta[3]) + 16/(81 d)(48 L^3-192 L^2+(96+9 Pi^2) L-11 Pi^2+93 Zeta[3]) + (57 Pi^2-616-720 Zeta[3])/(243(1+d)) + 2/243 (1440 L^3-7308 L^2+(6600+360 Pi^2) L-687 Pi^2+1552+1584 Zeta[3]) + 2 d/81 (192 L^3-1188 L^2+(1832+48 Pi^2) L-125 Pi^2-416+96 Zeta[3])
|>;
diff=Association@Table[n->Simplify[Together[s[n]-paper[n]]],{n,-3,0}];
Do[Print["s[",n,"] = ",InputForm[s[n]]];
   Print["   partial fractions in delta: ",InputForm[Collect[Apart[Expand[s[n]],delta],{delta},Simplify]]];
   Print["   Simplify[s[",n,"] - paper] = ",InputForm[diff[n]]],{n,-3,0}];
okP=And@@(#===0&/@Values[diff]);
Print["CHECK derived == paper for all n=-3..0: ",okP];

Put[<|"s"->s,"paper"->paper,"difference"->diff,
  "logCancellation"-><|"u"->logU,"v"->logV|>,
  "Conventions"->"s_n = coefficient of eps^n of S at u=1, v=1 (E1=E2=p=1), d=delta; derived symbolically from massless_phi3_eps0_result.m"|>,
  FileNameJoin[{here,"onshell_exact_result.m"}]];

(* ================= optional sanity print (numerics, not used above) ================= *)
Module[{eps=1/10^6,pt,gl,inpg,out,vals,rule,num,ex},
 pt={u->1-eps,v->1-eps,delta->3/7};
 gl=Union@Cases[Values[S0],GPL[w_List,z_]/;w=!={},Infinity]/.pt;
 inpg="Digits=40;\n"<>StringJoin[("evalf(G({"<>StringRiffle[ToString[InputForm[#]]&/@#[[1]],","]<>"},"<>ToString[InputForm[#[[2]]]]<>"));\n")&/@(List@@@gl)];
 out=RunProcess[{ginshBin},"StandardOutput",inpg];
 vals=ToExpression[StringReplace[#,{"E"->"*^"}]]&/@Select[StringTrim/@StringSplit[out,"\n"],#=!=""&];
 If[Length[vals]===Length[gl]+1,
  rule=Thread[gl->Rest[vals]];
  Do[num=N[(S0[n]/.pt)/.rule,25]; ex=N[s[n]/.delta->3/7,25];
     Print["sanity (GiNaC, u=v=1-10^-6, delta=3/7) n=",n,": S=",num,"  s_exact=",ex],{n,-3,0}],
  Print["sanity print skipped (ginsh output length mismatch)"]]];

Print["total run time ",Round[AbsoluteTime[]-t00]," s"];
Print["ONSHELL_EXACT_DONE"];
