(* Laurent expansions of affine Gamma products, using exact shifts to 1 or 1/2. *)
ClearAll[glNormalize,glLaurent];
glNormalize[x_]:=x/.Gamma[arg_]:>Module[{a=Expand[arg],a0,n},
 a0=a/.ep->0;If[!MatchQ[a0,_Rational|_Integer],caFail["non-rational Gamma intercept",a]];
 n=Ceiling[a0]-1;
 Which[n>0,Gamma[Expand[a-n]]Product[a-j,{j,1,n}],
 n<0,Gamma[Expand[a-n]]/Product[a+j,{j,0,-n-1}],True,Gamma[a]]];
glLaurent[x_,nmax_Integer]:=Module[{y=glNormalize[x]},
 y=y/.Gamma[arg_]:>Module[{a0=arg/.ep->0,c},
 c=Together[(arg-a0)/ep];
 If[!MemberQ[{1,1/2},a0],caFail["Gamma base",arg]];
 Gamma[a0]Exp[Sum[If[j==1,-EulerGamma-If[a0===1/2,2Log[2],0],(-1)^j Factorial[j-1] If[a0===1/2,2^j-1,1] Zeta[j]](c ep)^j/j!,{j,1,5}]]];
 If[!FreeQ[y,_Gamma],caFail["unexpanded Gamma",y]];
 Expand[Normal[Series[y,{ep,0,nmax}]]]];
