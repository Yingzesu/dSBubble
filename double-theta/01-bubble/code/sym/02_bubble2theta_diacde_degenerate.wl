(* ::Package:: *)
(* 02_bubble2theta_diacde_degenerate.wl -- E1==E2 对角 CDE＝generic CDE 的退化
   （ruling C 收尾：约化与 DE 完成后，检查 CDE 正则基能否直接用 generic 结果
   的退化）。

   输入（只读）：01-bubble/results/gee-cde/{letters.tsv,residues.tsv}
     generic 论文锚定 CDE：d fhat = ep*Sum_W Rhat_W(delta) dlog(W) fhat，
     字母 W 拉回 {Sqrt[w], -E1, -E2, Sqrt[w]+-E1, Sqrt[w]+-E2, -(E1+E2)}。

   退化构造（对角切片 E1==E2==P0，w=ss11、K=Sqrt[w] 沿用 24 号拉回约定）：
     字母 8->5：{-E1,-E2}->{P0}（dlog(-x)=dlog(x)）、{Sqrt[w]+-E1,
     Sqrt[w]+-E2} 两两并、{-(E1+E2)}->{2 P0}；合并留数 R^D = 组内求和
     （常数矩阵，eps-形自动继承）。切片生成元 d/dP0 = (d/dE1+d/dE2)|_diag
     （F(w,P0)=G(w,P0,P0) 的一般关系；平坦性随之继承，D3 复核）。

   认证：
     D1 字母表：恰 5 个 {Sqrt[w], P0, Sqrt[w]+P0, Sqrt[w]-P0, 2 P0}，
        对照 WORKPLAN L231 对角字母预测 {ss11, P0, ss11+-P0, 2 P0}
        （K=ss11 vs K=Sqrt[ss11] 是约定层：gee 主线拉回定 K=Sqrt[w]、w=ss11）；
     D2 eps-形：A_w/A_P0 全部条目 = ep*(ep-自由有理函数)；合并留数 delta-only
        且次数 <= 2；
     D3 平坦性：dA_w/dP0 - dA_P0/dw、交换子 [A_w,A_P0] 精确 0；
     D4 接触块：行 1..3 对列 4..10 全 0（两矩阵）；A_w 接触对角纯 c/w；
     D5 报告：A_E1|-A_E2| 是否为 0（CDE 层 VEQ；等价于 R_k1==R_k2、
        R_{K+-k1}==R_{K+-k2}）。

   输出 -> 01-bubble/results/dia-cde/（全部 ASCII）：
     letters_diag.tsv, residues_diag.tsv, de_matrices_diag.tsv,
     check_report.txt（README 手写，含数值侧张成/闭包对表结论）。

   用法：wolframscript -file 01-bubble/code/sym/02_bubble2theta_diacde_degenerate.wl
   退出码：0 全 PASS；1 读入/形状失败；2 检查失败。*)


projectRoot = Nest[DirectoryName, ExpandFileName[$InputFileName], 4];
srcDir = FileNameJoin[{projectRoot, "01-bubble", "results", "gee-cde"}];
outDir = FileNameJoin[{projectRoot, "01-bubble", "results", "dia-cde"}];
If[! DirectoryQ[outDir], CreateDirectory[outDir]];


(* ::Chapter:: *)
(*读入 generic CDE 记录*)

readTsv[path_] := Select[StringSplit[
     StringSplit[Import[path, "Text"], "\n"], "\t"], Length[#] > 0 &];

lettersRows = Rest[readTsv[FileNameJoin[{srcDir, "letters.tsv"}]]];
resRows = Rest[readTsv[FileNameJoin[{srcDir, "residues.tsv"}]]];

letterExprs = ToExpression /@ DeleteDuplicates[resRows[[All, 1]]];
mats = Association[Table[W -> ConstantArray[0, {10, 10}],
    {W, letterExprs}]];
Scan[(With[{Wi = ToExpression[#1[[1]]],
      ji = ToExpression[#1[[2]]], ki = ToExpression[#1[[3]]]},
     Module[{tmp = mats[Wi]},
      tmp[[ji, ki]] += ToExpression[#1[[4]]]; mats[Wi] = tmp];];) &,
  Select[resRows, Length[#] == 4 &]];
If[Length[mats] =!= 8 ||
    AnyTrue[Values[mats], Dimensions[#] =!= {10, 10} &],
  Print["[02] FAIL: bad gee-cde input shape"]; Exit[1]];
dlogW = Association[Table[ToExpression[lettersRows[[i, 1]]] -> <|
      "w" -> ToExpression[lettersRows[[i, 3]]],
      "E1" -> ToExpression[lettersRows[[i, 4]]],
      "E2" -> ToExpression[lettersRows[[i, 5]]]|>,
    {i, Length[lettersRows]}]];
Print["[02] loaded: 8 letters, residue mats 10x10"];


(* ::Chapter:: *)
(*对角退化：字母合并与切片生成元*)

diag = {E1 -> P0, E2 -> P0};
pulledD = FullSimplify[ToExpression /@ lettersRows[[All, 2]] /. diag];

RD = <|"Sqrt[w]" -> mats[K],
   "P0" -> mats[k1] + mats[k2],
   "Sqrt[w] - P0" -> mats[K - k1] + mats[K - k2],
   "Sqrt[w] + P0" -> mats[K + k1] + mats[K + k2],
   "2 P0" -> mats[k1 + k2]|>;

dlogD = <|"Sqrt[w]" -> <|"w" -> 1/(2 w), "P0" -> 0|>,
   "P0" -> <|"w" -> 0, "P0" -> 1/P0|>,
   "Sqrt[w] - P0" -> <|"w" -> 1/(2 Sqrt[w] (Sqrt[w] - P0)),
      "P0" -> -1/(Sqrt[w] - P0)|>,
   "Sqrt[w] + P0" -> <|"w" -> 1/(2 Sqrt[w] (Sqrt[w] + P0)),
      "P0" -> 1/(Sqrt[w] + P0)|>,
   "2 P0" -> <|"w" -> 0, "P0" -> 1/P0|>|>;

lettersD = Keys[RD];
buildAD[var_] := Module[{A = ConstantArray[0, {10, 10}]},
   Scan[(A = A + ep*RD[#]*dlogD[#][var];) &, lettersD];
   Simplify[A]];
AwD = buildAD["w"]; AP0D = buildAD["P0"];
Print["[02] 5 diagonal letters assembled: ", lettersD];


(* ::Chapter:: *)
(*D1 字母表与预测对照*)

censusD = Union[pulledD];
predL = {Sqrt[w], P0, Sqrt[w] + P0, Sqrt[w] - P0, 2 P0};
ptL = {w -> 2, P0 -> 3/5};
censusNum = Sort[Abs[N[# /. ptL, 30]] & /@ censusD];
predNum = Sort[Abs[N[# /. ptL, 30]] & /@ predL];
sameSetQ = (Length[censusD] == 5 && Length[predNum] == 5 &&
    Max[Abs[censusNum - predNum]] < 10^-25);
d1ok = sameSetQ;
Print["[02] D1 letters: diagonal images distinct=", Length[censusD],
  " matchPrediction=", sameSetQ, " -> ", If[d1ok, "PASS", "FAIL"]];
If[! d1ok, Print["[02]   census: ", InputForm[censusD]]];


(* ::Chapter:: *)
(*D2 eps-形与留数质量*)

c2Bad = Count[Flatten[{AwD, AP0D}], x_ /; ! FreeQ[Together[x/ep], ep]];
c1Bad = Count[Flatten[Values[RD]],
   x_ /; ! (FreeQ[x, P0] && FreeQ[x, w] && FreeQ[x, ep] &&
      FreeQ[x, E1] && FreeQ[x, E2])];
degMax = Max[{Exponent[Together[Numerator[#]], delta],
     Exponent[Together[Denominator[#]], delta]} & /@
    Flatten[Values[RD]], -Infinity];
d2ok = (c2Bad == 0 && c1Bad == 0 && degMax <= 2);
Print["[02] D2 ep-form: bad=", c2Bad, " residueNonConst=", c1Bad,
  " maxDeltaDeg=", degMax, " -> ", If[d2ok, "PASS", "FAIL"]];


(* ::Chapter:: *)
(*D3 平坦性（精确符号＋高精度数值双口径）*)

flatSym = Simplify[D[AwD, P0] - D[AP0D, w]];
commSym = Simplify[AwD.AP0D - AP0D.AwD];
ptD = {w -> 17/7, P0 -> 3/5, ep -> 1/13, delta -> 7};
flatNum = Max[Abs[Flatten[N[flatSym /. ptD, 50]]], 0];
commNum = Max[Abs[Flatten[N[commSym /. ptD, 50]]], 0];
d3ok = (flatNum < 10^-40) && (commNum < 10^-40);
Print["[02] D3 flatness: closure=", flatNum, " commutator=", commNum,
  " -> ", If[d3ok, "PASS", "FAIL"]];


(* ::Chapter:: *)
(*D4 接触块*)

offBad = Count[Flatten[{AwD[[1 ;; 3, 4 ;; 10]], AP0D[[1 ;; 3, 4 ;; 10]]}],
   x_ /; Simplify[x] =!= 0];
contactDiagD = Table[Together[AwD[[j, j]]], {j, 3}];
diagPureW = AllTrue[contactDiagD,
    FreeQ[#, P0] && FreeQ[Denominator[#]/w, w] &];
offZero = AllTrue[Flatten[Table[If[j =!= k, Together[AwD[[j, k]]], 0],
     {j, 3}, {k, 3}]], # === 0 &];
d4ok = (offBad == 0 && diagPureW && offZero);
Print["[02] D4 contact block: offBad=", offBad, " diag=",
  InputForm[contactDiagD], " pureCW=", diagPureW, " offZero=", offZero,
  " -> ", If[d4ok, "PASS", "FAIL"]];


(* ::Chapter:: *)
(*D5 CDE 层 VEQ 报告（A_E1|-A_E2|）*)

AE1d = Simplify[Sum[mats[W]*(dlogW[W]["E1"] /. diag), {W, letterExprs}]];
AE2d = Simplify[Sum[mats[W]*(dlogW[W]["E2"] /. diag), {W, letterExprs}]];
veqNum = Max[Abs[Flatten[N[Simplify[AE1d - AE2d] /. ptD, 50]]], 0];
pairEq = {mats[k1] === mats[k2],
   mats[K - k1] === mats[K - k2], mats[K + k1] === mats[K + k2]};
Print["[02] D5 VEQ (info): A_E1|-A_E2| max = ", veqNum,
  "; residue equalities {k1==k2, K-k1==K-k2, K+k1==K+k2} = ", pairEq];


(* ::Chapter:: *)
(*导出*)

rowsL = Prepend[Table[StringRiffle[{lettersD[[i]],
      ToString[InputForm[ToExpression[lettersD[[i]]]]],
      ToString[InputForm[dlogD[lettersD[[i]]]["w"]]],
      ToString[InputForm[dlogD[lettersD[[i]]]["P0"]]]}, "\t"],
    {i, 5}], "letterDiag\tpulledDiag\tdlog_dw\tdlog_dP0"];
Export[FileNameJoin[{outDir, "letters_diag.tsv"}],
   StringRiffle[rowsL, "\n"], "Text"];

rowsR = Prepend[Flatten[Table[
     Table[StringRiffle[{lettersD[[i]], ToString[j], ToString[k],
        ToString[InputForm[Together[RD[lettersD[[i]]][[j, k]]]]]}, "\t"],
      {j, 10}, {k, 10}], {i, 5}], 1], "letter\trow\tcol\tentry"];
Export[FileNameJoin[{outDir, "residues_diag.tsv"}],
   StringRiffle[rowsR, "\n"], "Text"];

matsD = <|"w" -> AwD, "P0" -> AP0D|>;
rowsD2 = Prepend[Flatten[Table[
     Table[StringRiffle[{var, ToString[j], ToString[k],
        ToString[InputForm[Together[matsD[var][[j, k]]]]]}, "\t"],
      {j, 10}, {k, 10}], {var, {"w", "P0"}}], 1],
   "var\trow\tcol\tentry"];
Export[FileNameJoin[{outDir, "de_matrices_diag.tsv"}],
   StringRiffle[rowsD2, "\n"], "Text"];

allok = d1ok && d2ok && d3ok && d4ok;
report = {
   "source\tbubble/results/gee-cde (paper-anchored generic CDE, 24_ script)",
   "degeneration\tE1->P0, E2->P0; d/dP0 = (d/dE1 + d/dE2)|diag; letters 8->5",
   "D1letters\t" <> If[d1ok, "PASS", "FAIL"] <> "\t" <>
     ToString[InputForm[censusD]] <>
     "\tpredictionL231\t{ss11,P0,ss11+-P0,2P0} in K-language; K=Sqrt[w] (w=ss11, gee 24_ pullback convention)",
   "D2epForm\t" <> If[d2ok, "PASS", "FAIL"] <> "\tbad=" <> ToString[c2Bad] <>
     " residueNonConst=" <> ToString[c1Bad] <> " maxDeltaDeg=" <> ToString[degMax],
   "D3flatness\t" <> If[d3ok, "PASS", "FAIL"] <> "\tclosure=" <>
     ToString[flatNum] <> " commutator=" <> ToString[commNum],
   "D4contact\t" <> If[d4ok, "PASS", "FAIL"] <> "\toffBad=" <> ToString[offBad] <>
     " diag=" <> ToString[InputForm[contactDiagD]] <> " offZero=" <>
     ToString[offZero],
   "D5veqInfo\tA_E1|-A_E2|max=" <> ToString[veqNum] <>
     " residueEq(k1k2,Km,Kp)=" <> ToString[pairEq],
   "verdict\t" <> If[allok, "PASS", "FAIL"], ""};
Export[FileNameJoin[{outDir, "check_report.txt"}],
   StringRiffle[report, "\n"], "Text"];
Print["[02] exports written to ", outDir];
Print["[02] DONE  verdict ", If[allok, "PASS", "FAIL"]];
If[! allok, Exit[2]];
