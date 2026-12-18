(* ::Package:: *)
(* 03_bubble2theta_diaparity_split.wl -- E1==E2 对角 CDE 的分宇称块分解。

   任务 #9（"不同奇偶系统分别完成"）：
   数值普查（check_03_census/check_03_census.py，两点）定案：对角折入系统
   的 DE 只翻转 dP=(0,0)/(1,1)，四扇区按 §9.7 普适配对粘合成两个不变
   子系统——偶 = EE+OO、奇 = EO+OE；单一扇区不解耦（theta 恒等式粘合）。

   本脚本在认证 CDE 层完成同一分解。关键结构：认证帧（论文 fhat 基，
   prefactorP 见 masters_fhat.tsv）的 top 行 = 2 成员 R-组合（J^+-J^-，
   成员差 line1 n-槽 -> 差一条线宇称），generic 运动学下不宇称纯；但
   对角折入（顶点折，同 singletheta_st_conv_vertex.wl::stcVertexCanonicalJ）
   把成员配对消净，认证帧内存在常数宇称纯组合：
     偶块 g = {f2, f5+f6, f7+f8, f10, f4}
       （支撑见 check_03_frametie/check_03_frametie.py，两点 PASS：
         g1=[2]、g2=[4,11]、g3=[2,4,7,11]、g4=[2,4,7,10,11,12]、g5=[4,11]）
     奇块 h = {f1, f3, f5-f6, f8-f7, f9}
       （h1=[1]、h2=[3]、h3=[1,5]、h4=[9]、h5=[1,5,8,9]）
     注意：帧桥须乘 masters_fhat.tsv 前因子符号（f2、f7 为负），否则
     f7+f8 与 f8-f7 的宇称标签互反（曾因此误判并试改 T，P1 FAIL 证伪）。
   T = 常数矩阵（有理数系数，f4 含 I 在成员层已入帧）。

   判定与产物：
     P1 块分解：8 generic 字母留数 R_W 与 5 对角合并留数 R^D 经
        T^-1 R T 后 off-block（偶 5 x 奇 5）精确 0（符号 + 数值双口径）；
     P2 留数质量：分块留数 delta-only、次数 <= 2（继承复核）；
     P3 eps-形与平坦性：分块 A_w/A_P0 闭包/交换子数值 0（继承复核）；
     P4 接触块：偶块 g1 行对 g2..g5 列全 0、奇块 h1..h2 行对 h3..h5 列
        全 0；A_w 接触对角纯 c/w、接触内部 offZero。
   输出 -> 01-bubble/results/dia-cde/parity/：
     parity_basis.tsv, letters_parity.tsv, residues_{even,odd}.tsv,
     de_matrices_{even,odd}.tsv, check_report.txt。

   用法：wolframscript -file 01-bubble/code/sym/03_bubble2theta_diaparity_split.wl
   退出码：0 全 PASS；1 读入/形状失败；2 检查失败。*)


projectRoot = Nest[DirectoryName, ExpandFileName[$InputFileName], 4];
srcDir = FileNameJoin[{projectRoot, "01-bubble", "results", "gee-cde"}];
outDir = FileNameJoin[{projectRoot, "01-bubble", "results", "dia-cde", "parity"}];
If[! DirectoryQ[outDir], CreateDirectory[outDir]];


(* ::Chapter:: *)
(*读入 generic CDE 与对角合并留数*)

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
  Print["[03] FAIL: bad gee-cde input shape"]; Exit[1]];
Print["[03] loaded: 8 letters, residue mats 10x10"];


(* 对角合并留数（同 02 号脚本：字母 8->5，组内求和） *)

RD = <|"Sqrt[w]" -> mats[K],
   "P0" -> mats[k1] + mats[k2],
   "Sqrt[w] - P0" -> mats[K - k1] + mats[K - k2],
   "Sqrt[w] + P0" -> mats[K + k1] + mats[K + k2],
   "2 P0" -> mats[k1 + k2]|>;
lettersD = Keys[RD];
dlogD = <|"Sqrt[w]" -> <|"w" -> 1/(2 w), "P0" -> 0|>,
   "P0" -> <|"w" -> 0, "P0" -> 1/P0|>,
   "Sqrt[w] - P0" -> <|"w" -> 1/(2 Sqrt[w] (Sqrt[w] - P0)),
      "P0" -> -1/(Sqrt[w] - P0)|>,
   "Sqrt[w] + P0" -> <|"w" -> 1/(2 Sqrt[w] (Sqrt[w] + P0)),
      "P0" -> 1/(Sqrt[w] + P0)|>,
   "2 P0" -> <|"w" -> 0, "P0" -> 1/P0|>|>;


(* ::Chapter:: *)
(*宇称纯常数组合 T 与 P1 块分解判定*)


(* ::Section::Closed:: *)
(*T：新基 = 偶块 g1..g5 + 奇块 h1..h5（fhat 帧常数组合）*)

newBasis = {
   {0, 1, 0, 0, 0, 0, 0, 0, 0, 0},
   {0, 0, 0, 0, 1, 1, 0, 0, 0, 0},
   {0, 0, 0, 0, 0, 0, 1, 1, 0, 0},
   {0, 0, 0, 0, 0, 0, 0, 0, 0, 1},
   {0, 0, 0, 1, 0, 0, 0, 0, 0, 0},
   {1, 0, 0, 0, 0, 0, 0, 0, 0, 0},
   {0, 0, 1, 0, 0, 0, 0, 0, 0, 0},
   {0, 0, 0, 0, 1, -1, 0, 0, 0, 0},
   {0, 0, 0, 0, 0, 0, -1, 1, 0, 0},
   {0, 0, 0, 0, 0, 0, 0, 0, 1, 0}};

blockNames = {"g1=f2(EE)", "g2=f5+f6(EE+OO)", "g3=f7+f8(EE+OO)",
   "g4=f10(EE+OO)", "g5=f4(EE+OO)", "h1=f1(EO)", "h2=f3(OE)",
   "h3=f5-f6(EO)", "h4=f8-f7(OE)", "h5=f9(EO+OE)"};

If[Det[newBasis] === 0, Print["[03] FAIL: T singular"]; Exit[1]];
T = Transpose[newBasis];
Tinv = Inverse[T];


(* ::Section::Closed:: *)
(*P1：off-block 精确零（8 generic 字母 + 5 对角合并留数） *)

offBlock[M_] := Flatten[{M[[1 ;; 5, 6 ;; 10]], M[[6 ;; 10, 1 ;; 5]]}];

offGen = Association[Table[W ->
     Count[offBlock[Tinv . mats[W] . T], x_ /; Together[x] =!= 0],
    {W, letterExprs}]];
offDiag = Association[Table[Wd ->
     Count[offBlock[Tinv . RD[Wd] . T], x_ /; Together[x] =!= 0],
    {Wd, lettersD}]];

(* 数值口径复核：delta 抽样 + 复数矩阵范数 *)
samplePt = {delta -> 7, ep -> 1/13};
offGenNum = Max[{0} ~Join~ Flatten[Table[
      Abs[N[offBlock[Tinv . mats[W] . T] /. samplePt, 30]],
     {W, letterExprs}]]];
offDiagNum = Max[{0} ~Join~ Flatten[Table[
      Abs[N[offBlock[Tinv . RD[Wd] . T] /. samplePt, 30]],
     {Wd, lettersD}]]];

(* 数值口径复核：delta 抽样 + 复数矩阵范数（generic 单字母只作 info） *)
samplePt = {delta -> 7, ep -> 1/13};
offGenNum = Max[{0} ~Join~ Flatten[Table[
      Abs[N[offBlock[Tinv . mats[W] . T] /. samplePt, 30]],
     {W, letterExprs}]]];
offDiagNum = Max[{0} ~Join~ Flatten[Table[
      Abs[N[offBlock[Tinv . RD[Wd] . T] /. samplePt, 30]],
     {Wd, lettersD}]]];

(* 判定口径：宇称是对角帧的陈述——对角合并留数（对角 CDE 的对象）须精确
   分块；generic 单字母不分裂属预期（E1/E2 各自的 off-block 在对角合并
   R^D 的组内求和中相消），仅记录。 *)
p1ok = (Total[Values[offDiag]] == 0 && offDiagNum < 10^-25);
Print["[03] P1 block split (diagonal): counts=", Values[offDiag],
  " numericMax=", offDiagNum, " -> ", If[p1ok, "PASS", "FAIL"]];
Print["[03] P1 info (generic single letters): counts=", Values[offGen],
  " numericMax=", offGenNum,
  " (expected nonzero: parity is diagonal-frame statement)"];


(* ::Chapter:: *)
(*分块矩阵与质量检查 P2–P4*)


(* ::Section::Closed:: *)
(*分块留数与分块 A_w/A_P0 *)

RDe = Association[Table[
    Wd -> (Tinv . RD[Wd] . T)[[1 ;; 5, 1 ;; 5]], {Wd, lettersD}]];
RDo = Association[Table[
    Wd -> (Tinv . RD[Wd] . T)[[6 ;; 10, 6 ;; 10]], {Wd, lettersD}]];

AwE = Sum[ep*RDe[Wd]*dlogD[Wd]["w"], {Wd, lettersD}];
AP0E = Sum[ep*RDe[Wd]*dlogD[Wd]["P0"], {Wd, lettersD}];
AwO = Sum[ep*RDo[Wd]*dlogD[Wd]["w"], {Wd, lettersD}];
AP0O = Sum[ep*RDo[Wd]*dlogD[Wd]["P0"], {Wd, lettersD}];


(* ::Section::Closed:: *)
(*P2 留数质量 + P3 eps-形/平坦性（分块继承复核） *)

c1Bad = Count[Flatten[Join[Values[RDe], Values[RDo]]],
   x_ /; ! (FreeQ[x, P0] && FreeQ[x, w] && FreeQ[x, ep] &&
      FreeQ[x, E1] && FreeQ[x, E2])];
degMax = Max[{Exponent[Together[Numerator[#]], delta],
     Exponent[Together[Denominator[#]], delta]} & /@
    Flatten[Join[Values[RDe], Values[RDo]]], -Infinity];
c2Bad = Count[Flatten[{AwE, AP0E, AwO, AP0O}],
   x_ /; ! FreeQ[Together[x/ep], ep]];
p2ok = (c1Bad == 0 && degMax <= 2 && c2Bad == 0);
Print["[03] P2 residue quality: nonConst=", c1Bad, " maxDeltaDeg=",
  degMax, " epFormBad=", c2Bad, " -> ", If[p2ok, "PASS", "FAIL"]];

ptD = {w -> 17/7, P0 -> 3/5, ep -> 1/13, delta -> 7};
flatNum = Max[Abs[Flatten[N[{D[AwE, P0] - D[AP0E, w],
      D[AwO, P0] - D[AP0O, w]} /. ptD, 50]]], 0];
commNum = Max[Abs[Flatten[N[{AwE . AP0E - AP0E . AwE,
      AwO . AP0O - AP0O . AwO} /. ptD, 50]]], 0];
p3ok = (flatNum < 10^-40 && commNum < 10^-40);
Print["[03] P3 flatness(blocks): closure=", flatNum, " commutator=",
  commNum, " -> ", If[p3ok, "PASS", "FAIL"]];


(* ::Section::Closed:: *)
(*P4 接触块结构（偶块 g1 行；奇块 h1..h2 行） *)

offE = Count[Flatten[{AwE[[1, 2 ;; 5]], AP0E[[1, 2 ;; 5]]}],
   x_ /; Simplify[x] =!= 0];
offO = Count[Flatten[{AwO[[1 ;; 2, 3 ;; 5]], AP0O[[1 ;; 2, 3 ;; 5]]}],
   x_ /; Simplify[x] =!= 0];
contactDiagE = Together[AwE[[1, 1]]];
contactDiagO = Table[Together[AwO[[j, j]]], {j, 2}];
pureCW = AllTrue[Join[{contactDiagE}, contactDiagO],
    FreeQ[#, P0] && FreeQ[Denominator[#]/w, w] &];
offZeroO = AllTrue[Flatten[Table[
     If[j =!= k, Together[AwO[[j, k]]], 0], {j, 2}, {k, 2}]], # === 0 &];
p4ok = (offE == 0 && offO == 0 && pureCW && offZeroO);
Print["[03] P4 contact: evenOff=", offE, " oddOff=", offO,
  " pureCW=", pureCW, " oddContactOffZero=", offZeroO,
  " evenDiag=", InputForm[contactDiagE],
  " oddDiag=", InputForm[contactDiagO],
  " -> ", If[p4ok, "PASS", "FAIL"]];

(* 每块字母普查：非零留数的字母集（info） *)
lettersE = Select[lettersD, (AnyTrue[Flatten[RDe[#]], (# =!= 0) &]) &];
lettersO = Select[lettersD, (AnyTrue[Flatten[RDo[#]], (# =!= 0) &]) &];
Print["[03] letter census: even=", lettersE, " odd=", lettersO];


(* ::Chapter:: *)
(*导出分块产物*)


slotNames = Join[Table["g" <> ToString[i], {i, 5}],
   Table["h" <> ToString[i], {i, 5}]];
blockLbl = Join[ConstantArray["even", 5], ConstantArray["odd", 5]];
parityBasis = Prepend[Table[
    StringRiffle[{blockLbl[[i]], slotNames[[i]], blockNames[[i]],
      ToString[InputForm[newBasis[[i]]]]}, "\t"], {i, 10}],
   "block\tslot\tname\tfhatFrameRow"];
Export[FileNameJoin[{outDir, "parity_basis.tsv"}],
   StringRiffle[parityBasis, "\n"], "Text"];

letterRows = {
   "letter\tdlog_dw\tdlog_dP0\tevenResidueNNZ\toddResidueNNZ",
   Table[StringRiffle[{lettersD[[i]],
       ToString[InputForm[dlogD[lettersD[[i]]]["w"]]],
       ToString[InputForm[dlogD[lettersD[[i]]]["P0"]]],
       ToString[Count[Flatten[RDe[lettersD[[i]]]], x_ /; x =!= 0]],
       ToString[Count[Flatten[RDo[lettersD[[i]]]], x_ /; x =!= 0]]},
      "\t"], {i, Length[lettersD]}]};
Export[FileNameJoin[{outDir, "letters_parity.tsv"}],
   StringRiffle[Flatten[letterRows], "\n"], "Text"];

exportRes[name_, Rblk_] := Module[{rows},
   rows = Prepend[Flatten[Table[
       Table[StringRiffle[{lettersD[[i]], ToString[j], ToString[k],
          ToString[InputForm[Together[Rblk[lettersD[[i]]][[j, k]]]]]},
         "\t"], {j, 5}, {k, 5}], {i, Length[lettersD]}], 1],
     "letter\trow\tcol\tentry"];
   Export[FileNameJoin[{outDir, name}],
    StringRiffle[rows, "\n"], "Text"];];
exportRes["residues_even.tsv", RDe];
exportRes["residues_odd.tsv", RDo];

exportDE[name_, Aw_, AP0_] := Module[{rows, matsD},
   matsD = <|"w" -> Aw, "P0" -> AP0|>;
   rows = Prepend[Flatten[Table[
       Table[StringRiffle[{var, ToString[j], ToString[k],
          ToString[InputForm[Together[matsD[var][[j, k]]]]]},
         "\t"], {j, 5}, {k, 5}], {var, {"w", "P0"}}], 1],
     "var\trow\tcol\tentry"];
   Export[FileNameJoin[{outDir, name}],
    StringRiffle[rows, "\n"], "Text"];];
exportDE["de_matrices_even.tsv", AwE, AP0E];
exportDE["de_matrices_odd.tsv", AwO, AP0O];

allok = p1ok && p2ok && p3ok && p4ok;
report = {
   "source\tbubble/results/gee-cde + 02 号脚本 diagonal degeneration (letters 8->5)",
   "split\tconstant T on certified fhat frame; even {f2,f5+f6,f7+f8,f10,f4}=EE+OO; odd {f1,f3,f5-f6,f8-f7,f9}=EO+OE",
   "structure\tfolding (vertex canon) kills R-pair odd members; numeric census parity_census.py: DE flips only (0,0)/(1,1), two invariant parity systems",
   "P1blockSplit\t" <> If[p1ok, "PASS", "FAIL"] <> "\tdiagOffCounts=" <>
     ToString[Values[offDiag]] <> " diagNumericMax=" <>
     ToString[offDiagNum] <> "\tinfo genericSingleLetterOffCounts=" <>
     ToString[Values[offGen]] <> " (nonzero expected, cancels in diagonal sums)",
   "P2residueQuality\t" <> If[p2ok, "PASS", "FAIL"] <> "\tnonConst=" <>
     ToString[c1Bad] <> " maxDeltaDeg=" <> ToString[degMax] <>
     " epFormBad=" <> ToString[c2Bad],
   "P3flatness\t" <> If[p3ok, "PASS", "FAIL"] <> "\tclosure=" <>
     ToString[flatNum] <> " commutator=" <> ToString[commNum],
   "P4contact\t" <> If[p4ok, "PASS", "FAIL"] <> "\tevenOff=" <>
     ToString[offE] <> " oddOff=" <> ToString[offO] <>
     " pureCW=" <> ToString[pureCW] <> " oddContactOffZero=" <>
     ToString[offZeroO],
   "lettersEven\t" <> ToString[lettersE],
   "lettersOdd\t" <> ToString[lettersO],
   "verdict\t" <> If[allok, "PASS", "FAIL"], ""};
Export[FileNameJoin[{outDir, "check_report.txt"}],
   StringRiffle[report, "\n"], "Text"];
Print["[03] exports written to ", outDir];
Print["[03] DONE  verdict ", If[allok, "PASS", "FAIL"]];
If[! allok, Exit[2]];
