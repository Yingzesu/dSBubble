ClearAll["Global`*"];
root=DirectoryName[DirectoryName[$InputFileName]];
Get[FileNameJoin[{root,"lib","mpl.wl"}]];
Print["LOGTEST ",InputForm[caLog[(1+u)/(u(1+v))]]];
tests=Flatten[Table[
 With[{expr=caClassicalGPL[w,z]},
 {z,w,caZeroQ[caAdd[caExpr[expr],caScale[caExpr[GPL[w,z]],-1]]]}],
 {z,{u,v}},{w,If[z===u,Tuples[{0,-1,1,1/v,-1/v},2],Tuples[{0,-1,1},2]]}],1];
Print["ALGEBRA ",InputForm[tests]];
If[!And@@tests[[All,3]],Exit[2]];
Print["ALL_ALGEBRA_CHECKS_PASS"];
