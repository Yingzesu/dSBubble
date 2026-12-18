(* Run in a fresh Wolfram kernel. *)
root=DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]];
read[name_]:=Get[FileNameJoin[{root,"results",name<>".m"}]];
check[label_,x_]:=If[!TrueQ[x],Print["FAIL: ",label];Exit[1]];
ord=read["ordered_masters"];mix=read["mixed_masters"];
cub=read["phi3"];quart=read["phi4"];chi=read["chi3"];
check["master indices",Keys[ord]===Keys[mix]===Range[-2,1]&&
 Dimensions[Values[ord]]==={4,10}&&Dimensions[Values[mix]]==={4,7}];
check["ordered leading",Together[ord[-2][[5]]+ord[-2][[6]]-2]===0];
check["mixed leading",mix[-2][[1]]===2];
check["SK indices",Keys[cub]===Range[-2,0]&&Keys[quart]==={-1,0}&&Keys[chi]===Range[-3,0]];
check["chi3 leading",Together[chi[-3]+16 E1^3 E2^3/(9 delta^2)+8(E1^3+E2^3)/(9 delta(1+delta))]===0];
k=E1+E2; ell=2(1+delta)Log[k]; aa=2k/(1+delta);bb=4k(2+delta)/(1+delta);
fin=-4Pi^2/3-2k(Log[k/(1+E1)]^2+Log[k/(1+E2)]^2)+(2+k)Log[(1+E1)/(1+E2)]^2+
 4(1-E1)PolyLog[2,(1-E1)/(1+E2)]+4(1-E2)PolyLog[2,(1-E2)/(1+E1)]+
 2(E1-E2)(PolyLog[2,(E2-E1)/(1+E2)]-PolyLog[2,(E1-E2)/(1+E1)]);
ref3={aa,bb-ell aa,k(8(3+3delta+delta^2)+Pi^2(1-2delta^2)/6)/(1+delta)-ell bb+ell^2 aa/2+fin};
ref4={4/k,4/k(2-ell-2/(E2-E1)(E2 Log[(E1+1)/k]-E1 Log[(E2+1)/k]))};
Do[rules=Thread[{E1,E2,delta}->point];
 check[point,Max[Abs[N[Join[Values[cub],Values[quart]]/.rules,55]-N[Join[ref3,ref4]/.rules,55]]]<10^-35];
 check["chi3 numerical evaluation",VectorQ[N[Values[chi]/.rules,40],NumberQ]],
 {point,{{4,2,3/7},{5,3/2,-1/3},{7/2,3,2/5}}}];
Print["PASS: master dimensions, leading coefficients and SK sample checks."];
