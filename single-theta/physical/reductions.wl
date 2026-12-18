(* Four physical reductions, proved algebraically from elementary identities.
   The angular identity is derived in README.md; no Kira/Python output is needed. *)
ClearAll["Global`*"];
root=DirectoryName[$InputFileName];
Get[FileNameJoin[{root,"lib","mpl.wl"}]];
rho=delta ep;h=1-2ep-2rho;den=(1-2ep)h;
(* a=T[0,-1;1,1], b=T[-1,0;1,1], c=T[0,-1;1,2]
   -T[-1,0;1,2]-T[-1,-1;1,3]; X=T[-1,-1;1,1]. *)
tBasis={f4->delta^2 ep K c,f5->2delta(2ep-1)a,f6->2delta(2ep-1)b};
(* Sum of time IBPs: kt T00 = rho(a+b). *)
t4=-ep(f5+f6)/(2(1-2ep)(k1+k2));
checkT4=Together[(t4/.tBasis)-rho(a+b)/(k1+k2)]===0;
(* Euler plus angular IBP:
   den X = -ep K^2 c +(2ep-1)(k1 a+k2 b). *)
t3=(-K f4/delta^2+(k1 f5+k2 f6)/(2delta))/den;
checkT3=Together[(t3/.tBasis)-(-ep K^2 c+(2ep-1)(k1 a+k2 b))/den]===0;
mixed=Get[FileNameJoin[{root,"inputs","mixed_cde.m"}]];
fb=mixed["Basis"];
j4=-ep(fb[[2]]+fb[[3]])/(2(1-2ep)(k1-k2));
(* Partial fraction: (k1-k2) J11 = J01-J10. *)
checkJ4=Together[j4-(Jm[0,1,1,1]-Jm[1,0,1,1])/(k1-k2)]===0;
(* For X=Jm[0,0;1,1], the angular identity is
   K d_K X = ep K^2/(1-2ep) (J0013+rho(J1012+J0112)).
   d_ki X=-rho J_(ei); Euler gives h X=sum_i ki d_ki X+K d_K X. *)
j3=ep^2(-K fb[[1]]-delta(k1 fb[[2]]-k2 fb[[3]])/2)/den;
fromEuler=(-rho(k1 Jm[1,0,1,1]+k2 Jm[0,1,1,1])+
 ep K^2/(1-2ep)(Jm[0,0,1,3]+rho(Jm[1,0,1,2]+Jm[0,1,1,2])))/h;
checkJ3=Together[j3-fromEuler]===0;
checks=<|"Tphi4TimeIBP"->checkT4,"Tphi3AngularIBPAndEuler"->checkT3,
 "Jphi4PartialFraction"->checkJ4,"Jphi3AngularIBPAndEuler"->checkJ3|>;
Print["PHYSICAL_REDUCTION_CHECKS ",InputForm[checks]];
Put[checks,FileNameJoin[{root,"checks","reduction_checks.m"}]];
If[!And@@Values[checks],caFail["reductions",checks]];
