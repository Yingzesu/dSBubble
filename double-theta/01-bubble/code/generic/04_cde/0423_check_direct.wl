(* ::Package:: *)
(* 0423_check_direct.wl —— 直接路线第四步：组装 Ξ 并做 CDE 结构与论文对表检验。
   输入（01-bubble/tmp_results/directu_<stage>/）：
     co2_table.tsv   RR 符号重构 CO[DV,U]（uName, var, half, j, coeff；仅实半）
     u_map.tsv       17 行 U 基（uName, phU, 成员式）
     defn.eqns / dv2.eqns / keep2.txt（provenance 哈希用）
     single-theta/research/ordered/cde.m（论文 CDE 矩阵，只读）
   组装：d(U^B)/dv_backend = Ξ^v U^B（RR 输出，全实）；native 转换
     Ω^ss11 = Ξ^dsc3、Ω^P1 = I Ξ^ip1、Ω^P2 = I Ξ^ip2（∂/∂ip = -I ∂/∂P 链规则），
     变量代入 dsc3->ss11、ip1->I P1、ip2->I P2。
   检验（0417 §4–6 同口径，无任何矩阵求逆）：
     u 子空间不变、v 行不取 u 顶、Euler(-16/13)、8 字母留数常数、dlog 重构、
     论文对表（U^B_i = I^{-phU_i} U_i → expected_ij = I^{phU_j-phU_i} paper_ij，
     含对角共轭回退）、dlog 形式平坦性。
   输出 directu_<stage>/：paperframe_direct_result.m、check_direct_report.txt。 *)

$HistoryLength = 0;
projectRoot = Nest[DirectoryName, AbsoluteFileName[$InputFileName], 5];
stageEnv = Environment["B2T_DE_STAGE"];
stageTag = If[StringQ[stageEnv] && StringLength[stageEnv] > 0, stageEnv, "02_de_lsde"];
outDir = FileNameJoin[{projectRoot, "bubble", "tmp_results", "directu_" <> stageTag}];
logLines = {};
log[x___] := (logLines = Append[logLines, StringRiffle[{x}, " "]]; Print[x];);
hard[msg_] := (log["FATAL ", msg];
   Export[FileNameJoin[{outDir, "check_direct_report.txt"}], StringRiffle[logLines, "\n"], "Text"];
   Exit[1]);

zeroQ[x_] := TrueQ[Together[x] === 0];
matrixZeroQ[m_] := And @@ (zeroQ /@ Flatten[m]);
nM = 17;
uCanon = {"u1", "u2", "u3", "u4", "u5", "u6", "u7", "u8", "u9", "u10",
   "v4", "v5", "v6", "v7", "v8", "v9", "v10"};


(* ::Chapter:: *)
(*1  co2_table/u_map -> Ξ（backend）*)


(* ::Section::Closed:: *)
(*u_map：行序与 phU*)
umRows = Rest[Import[FileNameJoin[{outDir, "u_map.tsv"}], "TSV"]];
If[Length[umRows] =!= 17, hard["u_map 行数 " <> ToString[Length[umRows]]]];
If[umRows[[All, 1]] =!= uCanon, hard["u_map 行序与规范序不符"]];
phU = ToExpression /@ umRows[[All, 2]];
log["[1] phU = ", InputForm[phU]];


(* ::Section::Closed:: *)
(*co2_table：Ξ^v（17x17 实有理，backend 变量）*)
ctRows = Rest[Import[FileNameJoin[{outDir, "co2_table.tsv"}], "TSV"]];
If[ctRows === {}, hard["co2_table 为空"]];
idxU = AssociationThread[uCanon -> Range[17]];
xiBE = AssociationThread[{"dsc3", "ip1", "ip2"} ->
   Table[ConstantArray[0, {17, 17}], 3]];
nHalf1 = 0;
Scan[
  With[{r = #},
    If[Length[r] =!= 5, hard["co2_table 列数 " <> ToString[Length[r]]]];
    With[{i = Lookup[idxU, r[[1]]], v = r[[2]], h = ToExpression[r[[3]]],
       j = ToExpression[r[[4]]], cf = ToExpression[r[[5]]]},
     If[i === Null, hard["co2_table 未知 uName: " <> r[[1]]]];
     If[h =!= 0, nHalf1++];
     xiBE[v] = ReplacePart[xiBE[v], {i, j} -> Together[cf]]]] &,
  ctRows];
If[nHalf1 > 0, hard["co2_table 出现虚半行 " <> ToString[nHalf1] <> " 条"]];
nZeroCells = Count[Flatten[xiBE /@ Keys[xiBE]], 0];
log["[1] co2_table ", ToString[Length[ctRows]], " 行；Ξ 矩阵零元 ",
 ToString[nZeroCells], "/", ToString[3*17*17]];


(* ::Chapter:: *)
(*2  native 转换：Ω^ss11/P1/P2*)


(* ::Section::Closed:: *)
(*链规则与变量代入*)
toNative = {dsc3 -> ss11, ip1 -> I P1, ip2 -> I P2};
vars = {"ss11", "P1", "P2"};
sym = AssociationThread[vars -> {ss11, P1, P2}];
omega = <|"ss11" -> Together[xiBE["dsc3"] /. toNative],
   "P1" -> Together[I*xiBE["ip1"] /. toNative],
   "P2" -> Together[I*xiBE["ip2"] /. toNative]|>;
Do[If[matrixZeroQ[omega[v]], log["[2] 注意：Ω^", v, " 全零"]], {v, vars}];
log["[2] Ω 组装完成（native 框架）"];


(* ::Chapter:: *)
(*3  结构检查（0417 §4 同口径）*)


(* ::Section::Closed:: *)
(*子空间不变与 Euler*)
chkUinv = AssociationThread[vars -> Table[matrixZeroQ[omega[v][[1 ;; 10, 11 ;; 17]]], {v, vars}]];
log["[3] u-subspace invariance (rows u, cols v): ", InputForm[chkUinv]];
chkVnoUtop = AssociationThread[vars -> Table[matrixZeroQ[omega[v][[11 ;; 17, 4 ;; 10]]], {v, vars}]];
log["[3] v rows do not source u-top: ", InputForm[chkVnoUtop]];

eulerM = Together[ss11*omega["ss11"] + P1*omega["P1"] + P2*omega["P2"]];
chkEuler = matrixZeroQ[eulerM + (16/13) IdentityMatrix[nM]];
log["[3] Euler = -16/13 Id: ", chkEuler];


(* ::Section::Closed:: *)
(*8 字母留数常数与 dlog 重构*)
(* 8 字母：native 框架 ss11±P1/ss11±P2（backend 帧 dsc3±I ip1 因式分解后的形，
   直接路线残差分母 (P1^2-ss11^2)(P2^2-ss11^2) 实证；0417 摘要的 ±I P1 是
   backend 字母 dsc3±I*ip1 未做 ip1=I P1 代换的误译） *)
letters = {ss11, P1, P2, ss11 + P1, ss11 - P1, ss11 + P2, ss11 - P2, P1 + P2};
resSpec = {{"ss11", ss11, 0}, {"P1", P1, 0}, {"P2", P2, 0},
   {"ss11", ss11, -P1}, {"ss11", ss11, P1},
   {"ss11", ss11, -P2}, {"ss11", ss11, P2},
   {"P1", P1, -P2}};
residues = Table[
   With[{vname = s[[1]], vv = s[[2]], root = s[[3]]},
    Map[If[zeroQ[#], 0, Together[Limit[(vv - root)*#, vv -> root]]] &,
      13*omega[vname], {2}]],
   {s, resSpec}];
chkConst = And @@ (FreeQ[#, ss11 | P1 | P2] & /@ Flatten[residues]);
log["[3] residues constant (FreeQ kinematics): ", chkConst];

chkDlog = Association[];
Do[
  recon = Sum[residues[[a]]*D[Log[letters[[a]]], sym[v]], {a, Length[letters]}];
  chkDlog[v] = matrixZeroQ[Together[13*omega[v] - recon]];
  log["[3] dlog reconstruction ", v, ": ", chkDlog[v]], {v, vars}];
log["[3] dlog reconstruction (13 Ω = Σ R_a dlog W_a): ", InputForm[chkDlog]];


(* ::Chapter:: *)
(*4  论文对表（相位调整版 0417 §5）*)


(* ::Section::Closed:: *)
(*论文矩阵拉回与 17x17 期望*)
paper = Get[FileNameJoin[{projectRoot, "bubble-single-theta", "research", "ordered", "cde.m"}]];
paperA = paper["UnscaledThreeScaleMatrices"];
pull = {k1 -> -P1, k2 -> -P2, K -> ss11, ep -> 1/13, delta -> 7, eta -> 7/13};
pullSwap = {k1 -> -P2, k2 -> -P1, K -> ss11, ep -> 1/13, delta -> 7, eta -> 7/13};
mkExpected[vname_] := Module[{au, av},
   au = <|"ss11" -> Together[paperA[K] /. pull],
      "P1" -> Together[-paperA[k1] /. pull],
      "P2" -> Together[-paperA[k2] /. pull]|>;
   av = <|"ss11" -> Together[paperA[K] /. pullSwap],
      "P1" -> Together[-paperA[k2] /. pullSwap],
      "P2" -> Together[-paperA[k1] /. pullSwap]|>;
   (* 底左块 7x10：v 行只源接触列 1..3（chkVnoUtop 的结构），cols 4..10 补零；
      ArrayFlatten 平列表 {a,b} 会被当作块行歧义，用 Join[.,.,2] 水平拼 *)
   ArrayFlatten[{{au[vname], ConstantArray[0, {10, 7}]},
      {Join[av[vname][[4 ;; 10, 1 ;; 3]], ConstantArray[0, {7, 7}], 2],
       av[vname][[4 ;; 10, 4 ;; 10]]}}]];
phaseM = Table[I^(phU[[j]] - phU[[i]]), {i, nM}, {j, nM}];
expected = AssociationThread[vars -> Table[mkExpected[v]*phaseM, {v, vars}]];


(* ::Section::Closed:: *)
(*精确对表与对角共轭回退*)
chkPaperExact = AssociationThread[vars -> Table[matrixZeroQ[omega[v] - expected[v]], {v, vars}]];
log["[4] full 17x17 equals phase-adjusted paper expectation: ", InputForm[chkPaperExact]];

chkPaperConj = <|"ss11" -> False, "P1" -> False, "P2" -> False|>;
rowConst = ConstantArray["$", nM];
If[! And @@ Values[chkPaperExact],
 Module[{ch = ConstantArray[Null, nM], changed = True, i, j, w},
  ch[[1]] = 1;
  (* 传播边取三个 Ω^v 的并集：对角共轭须同时满足全部变量，
     仅用 Ω^ss11 会因接触行对角孤立而断链（u1/u2 只出现在自家列） *)
  (* 多种子传播：接触行（u1/u2 等）在 Ψ 内对角孤立，单种子 ch[[1]]=1 无法到达
     其它连通分量；每个分量各自取 1（各分量整体常数自由，对角元不受影响） *)
  While[changed, changed = False;
   Do[
    If[ch[[i]] === Null, ch[[i]] = 1; changed = True];
    If[ch[[i]] =!= Null && ch[[j]] === Null,
     Do[If[! zeroQ[omega[w][[i, j]]],
       ch[[j]] = Together[ch[[i]]*expected[w][[i, j]]/omega[w][[i, j]]]; changed = True;
       Break[]], {w, vars}]], {i, nM}, {j, nM}]];
  rowConst = If[FreeQ[ch, Null], ch, ConstantArray["$", nM]];
  log["[4] row constants ch: ", InputForm[rowConst]];
  If[! FreeQ[ch, Null],
   log["[4] propagation incomplete (disconnected zero pattern)"],
   chkPaperConj = AssociationThread[vars -> Table[
      matrixZeroQ[Table[
        Together[omega[v][[i, j]]*ch[[j]] - expected[v][[i, j]]*ch[[i]]],
       {i, nM}, {j, nM}]], {v, vars}]];
   log["[4] equality up to diagonal conjugation: ", InputForm[chkPaperConj]]]]];


(* ::Chapter:: *)
(*5  平坦性（dlog 重构通过时才有意义）*)


(* ::Section::Closed:: *)
(*曲率＝0*)
If[And @@ Values[chkDlog],
 Module[{reconA, curv},
  reconA = AssociationThread[vars -> Table[
     Together[Sum[residues[[a]]*D[Log[letters[[a]]], sym[v]], {a, 8}]/13], {v, vars}]];
  curv[u_, v_] := Together[D[reconA[u], sym[v]] - D[reconA[v], sym[u]]
      + reconA[u].reconA[v] - reconA[v].reconA[u]];
  chkFlat = {matrixZeroQ[curv["ss11", "P1"]], matrixZeroQ[curv["ss11", "P2"]]};
  log["[5] flatness (ss11,P1),(ss11,P2): ", chkFlat]],
 chkFlat = {"skipped: dlog failed"}];


(* ::Chapter:: *)
(*6  导出与裁定*)


(* ::Section::Closed:: *)
(*result.m 与 report*)
result = <|
   "RowLabels" -> uCanon,
   "PhU" -> phU,
   "OmegaBackend" -> xiBE,
   "Omega" -> omega,
   "Letters" -> letters,
   "Residues" -> AssociationThread[letters -> residues],
   "RowConstants" -> rowConst,
   "Checks" -> <|"UInvariant" -> chkUinv, "VNoUTop" -> chkVnoUtop,
      "Euler" -> chkEuler, "ConstantResidues" -> chkConst,
      "Dlog" -> chkDlog, "PaperExact" -> chkPaperExact,
      "PaperConjugate" -> chkPaperConj, "Flatness" -> chkFlat|>,
   "Provenance" -> <|
      "Co2Table" -> "01-bubble/tmp_results/directu_" <> stageTag <> "/co2_table.tsv",
      "Co2SHA256" -> FileHash[FileNameJoin[{outDir, "co2_table.tsv"}], "SHA256"],
      "Defn" -> "defn.eqns",
      "DefnSHA256" -> FileHash[FileNameJoin[{outDir, "defn.eqns"}], "SHA256"],
      "Dv2" -> "dv2.eqns",
      "Dv2SHA256" -> FileHash[FileNameJoin[{outDir, "dv2.eqns"}], "SHA256"],
      "PaperCDE" -> "single-theta/research/ordered/cde.m"|>|>;
Put[result, FileNameJoin[{outDir, "paperframe_direct_result.m"}]];
Export[FileNameJoin[{outDir, "check_direct_report.txt"}], StringRiffle[logLines, "\n"], "Text"];

allStructural = And @@ Join[Values[chkUinv], Values[chkVnoUtop],
   {chkEuler, chkConst}, Values[chkDlog]];
paperOk = Or[(And @@ Values[chkPaperExact]), (And @@ Values[chkPaperConj])];
log["VERDICT structural (invariance+Euler+const+dlog): ", allStructural];
log["VERDICT paper agreement (exact or diagonal-conjugate): ", paperOk];
log["VERDICT flatness: ", And @@ (chkFlat /. _String -> True)];
Which[
 ! allStructural, Exit[3],
 ! paperOk, Exit[4],
 ! And @@ (chkFlat /. _String -> True), Exit[6],
 True, Exit[0]];
