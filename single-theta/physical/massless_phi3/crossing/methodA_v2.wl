(* Method A: E1<->E2 crossing of the ordered (++) solution by solving the pulled-back CDE.
   g(u,v) := f(1/u, u v)  (k1<->k2 with K=1, k1=1/(u v), k2=1/v).
   g obeys dg = ep (A'_u du + A'_v dv) g with the pulled-back connection.
   Fibration as in research/ordered/mpl.wl: g = W'_u(u;v) W'_v(v) b'.
   b' fixed by g(1,v)=f(1,v) (u=1 is E1=E2) in the limit v->0.
   Inputs: research/ordered/cde.m, boundary.m, physical/inputs/ordered_mpl.m.  Nothing existing is modified. *)
ClearAll["Global`*"];
here=DirectoryName[$InputFileName]; phys=ParentDirectory[ParentDirectory[here]]; root=ParentDirectory[phys];
Get[FileNameJoin[{phys,"lib","mpl.wl"}]];
c=Get[FileNameJoin[{root,"research","ordered","cde.m"}]];
bnd=Get[FileNameJoin[{root,"research","ordered","boundary.m"}]];
fI=Get[FileNameJoin[{phys,"inputs","ordered_mpl.m"}]]["I"];
bc=bnd["OptionalPureCoefficients"];
Print["bc keys: ",Keys[bc]];
zeroQ[x_]:=And@@(TrueQ[Together[#]===0]&/@Flatten[{x}]);
check[name_,val_]:=(Print["CHECK ",name,": ",val]; If[!TrueQ[val],caFail[name,0]]);
Au=Together[c["Blowup"]["Matrices"][u]/ep]; Av=Together[c["Blowup"]["Matrices"][v]/ep];
check["connection ep-free",FreeQ[{Au,Av},ep]];
ul={0,-1,1/v,-1/v}; vl={0,1,-1};
resid[A_,var_,ls_]:=Table[Map[Together[Together[(var-a)#]/.var->a]&,A,{2}],{a,ls}];
decompQ[A_,var_,ls_,M_]:=zeroQ[A-Sum[M[[k]]/(var-ls[[k]]),{k,Length[ls]}]];
(* original f: rebuild its fibration and compare with the stored solution *)
Mf=resid[Au,u,ul]; Nf=resid[Av/.u->0,v,vl];
check["f: A_u dlog in u, constant residues",decompQ[Au,u,ul,Mf]&&FreeQ[Mf,u|v]];
check["f: A_v(u=0) dlog in v",decompQ[Av/.u->0,v,vl,Nf]&&FreeQ[Nf,u|v]];
wordApply[m_,letters_,0,z_,vec_]:=vec;
wordApply[m_,letters_,n_,z_,vec_]:=Total[Table[
  GPL[letters[[w]],z] Fold[#2.#1&,vec,Reverse[m[[w]]]],
  {w,Tuples[Range[Length[letters]],n]}]];
build[Mu_,Nv_,bb_]:=Association@Table[n->Expand[Sum[
  wordApply[Mu,ul,p,u,wordApply[Nv,vl,q,v,bb[n-2-p-q]]],{p,0,n},{q,0,n-p}]],{n,0,3}];
fRe=build[Mf,Nf,bc];
caEq[a_,b_]:=caZeroQ[caAdd[caExpr[a],caScale[caExpr[b],-1]]];
check["f rebuilt = stored ordered_mpl I (weights 0..3)",And@@Table[And@@Table[caEq[fRe[n][[i]],fI[n][[i]]],{i,10}],{n,0,3}]];
(* pulled-back connection *)
phi={u->1/u,v->u v};
Aup=Together[(Au/.phi)(-1/u^2)+(Av/.phi) v]; Avp=Together[(Av/.phi) u];
check["g: flatness dA'=0",zeroQ[D[Aup,v]-D[Avp,u]]];
check["g: flatness A'^A'=0",zeroQ[Aup.Avp-Avp.Aup]];
Mg=resid[Aup,u,ul]; Ng=resid[Avp/.u->0,v,vl];
check["g: A'_u dlog in u, constant residues",decompQ[Aup,u,ul,Mg]&&FreeQ[Mg,u|v]];
check["g: A'_v(u=0) dlog in v",decompQ[Avp/.u->0,v,vl,Ng]&&FreeQ[Ng,u|v]];
check["g: u=0 residue commutes with A'_v(u=0)",zeroQ[Mg[[1]].(Avp/.u->0)-(Avp/.u->0).Mg[[1]]]];
(* G(w;1) for w in {0,-1}^{<=3}, shuffle-regularised (G(0;1)=0) *)
Gt[w_,t_]:=caClassicalGPL[w,t];
G1[{}]=1;
G1[w_List]:=G1[w]=Which[
  AllTrue[w,#===0&],0,
  Length[w]<=2,FullSimplify[Limit[Gt[w,t],t->1,Direction->"FromBelow"]],
  True,FullSimplify[Integrate[Gt[Rest[w],t]/(t-First[w]),{t,0,1}]]];
gtab=Table[w->G1[w],{k,1,3},{w,Tuples[{0,-1},k]}]//Flatten;
Print["G(w;1) table: ",InputForm[gtab]];
gnum=Table[w->NIntegrate[If[Length[w]==1,1/(t-w[[1]]),Gt[Rest[w],t]/(t-First[w])],{t,0,1},WorkingPrecision->30,PrecisionGoal->20],
  {w,Select[Tuples[{0,-1},3],!AllTrue[#,#===0&]&]}];
check["G(w;1) weight-3 closed forms vs NIntegrate",And@@Table[Abs[N[G1[First[r]],30]-Last[r]]<10^-18,{r,gnum}]];
tr[m_]:=Map[Sum[ep^j Coefficient[Expand[#],ep,j],{j,0,3}]&,m,{2}];
id=IdentityMatrix[10]; mp[m_,0]:=id; mp[m_,j_Integer?Positive]:=m.mp[m,j-1];
W0[M_]:=tr[id+Sum[ep^k G1[w] Dot@@(M[[If[#===0,1,2]]]&/@w),{k,1,3},{w,Tuples[{0,-1},k]}]];
Wf0=W0[Mf]; Wg0=W0[Mg];
Wg0inv=tr[Sum[mp[id-Wg0,j],{j,0,3}]];
check["W'_0(1) inverse",zeroQ[tr[Wg0inv.Wg0]-id]];
expN[N0_,s_]:=Sum[(s ep L)^j mp[N0,j]/j!,{j,0,3}];
bvec=Sum[ep^n bc[n],{n,-2,1}];
bpvec=Expand[expN[Ng[[1]],-1].Wg0inv.Wf0.expN[Nf[[1]],1].bvec];
bp=Association@Table[n->Together[Coefficient[Expand[ep^2 bpvec],ep,n+2]],{n,-2,1}];
check["b' independent of log v (matching consistent)",And@@Table[zeroQ[D[bp[n],L]],{n,-2,1}]];
bp=Map[#/.L->0&,bp];
gA=build[Mg,Ng,bp];
(* checks: contact components are k1+k2 symmetric, so g_i=f_i for i=1,2,3 *)
check["g_contact = f_contact (i=1,2,3, weights 0..3)",And@@Table[And@@Table[caEq[gA[n][[i]],fI[n][[i]]],{i,3}],{n,0,3}]];
(* weight<=2: compare numerically with the classical crossing used before *)
crossCl[x_]:=caClassical[x]/.{u->1/u,v->u v};
pts={{u->1/3,v->2/5,delta->3/7},{u->5/7,v->1/4,delta->-11/5},{u->1/10,v->9/10,delta->2}};
dev=Max@Flatten@Table[Abs[N[(caClassical[gA[n][[i]]]-crossCl[fI[n][[i]]])/.pt,40]],{n,0,2},{i,10},{pt,pts}];
Print["max |g_A - classical cross| at weights<=2: ",dev];
Print["CHECK weight<=2 agrees with classical crossing: ",dev<10^-25];
Put[<|"g"->gA,"bprime"->bp,"Mg"->Mg,"Ng"->Ng,"Gat1"->gtab,
 "Definition"->"g(u,v)=f(1/u,u v); g[n] = ep^(n-2) coefficient, same normalisation as ordered_mpl.m I"|>,
 FileNameJoin[{here,"crossed_methodA.m"}]];
(* export the GPLs needed for an independent GiNaC check at weight 3 (and 2) *)
gpls={};
reg[x_]:=x/.GPL[w_,z_]:>(AppendTo[gpls,{w,z}];GPL[w,z]);
expG=Table[{pt,n,i,Expand[gA[n][[i]]/.pt]},{pt,pts},{n,{2,3}},{i,10}];
expF=Table[{pt,n,i,Expand[(fI[n][[i]]/.phi)/.pt]},{pt,pts},{n,{2,3}},{i,10}];
gpls=Union@Cases[{expG,expF}[[All,All,All,All,4]],GPL[w_,z_]:>{w,z},Infinity];
Export[FileNameJoin[{here,"ginac_request.json"}],
 Table[<|"letters"->ToString[InputForm[#]]&/@g[[1]],"arg"->ToString[InputForm[g[[2]]]]|>,{g,gpls}],"JSON"];
Put[<|"pts"->pts,"G"->expG,"F"->expF,"gpls"->gpls|>,FileNameJoin[{here,"ginac_exprs.m"}]];
Print["exported ",Length[gpls]," GPLs for GiNaC"];
Print["METHOD_A_DONE"];
