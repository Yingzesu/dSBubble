(* ::Package:: *)
(* 0505_epsform.wl —— stage 05 之三：ε-form 验证＋论文对表＋留数导出。

   任务（0423_check_direct.wl 的 ε 符号化 check 侧变体）：读 05_reduce 的
   ε 符号 DE 表 co2eps_table.tsv，组装 backend 帧 Ξ(ep)（3×17×17，ep 符号），
   做五组检验，全部通过后导出输运（05 之四）所需的留数。检查项：
     [c1] 直接路线对表：ep=1/13 处 Ξ 逐元恒等于 CDE_DIRECT/co2_table.tsv；
     [c2] ε-form：Ω/ep 完全 ep-free（native 帧 Ξ = ep·Ξ̂，Ξ̂ 只含运动学）；
     [c3] 结构：u 子空间不变（逐变量＋逐字母）、v 行不取 u 顶、Euler
          （Σ_W W∂_W = −2(1+δ)·Id）、8 字母留数常数、dlog 重构；
     [c4] 论文对表：cde.m UnscaledThreeScaleMatrices 以 ep 符号、delta=δ、
          eta=δε 拉回后与 Ξ^v 逐元恒等（相位 I^{phU_j−phU_i}）；留数映射对表：
          u 块 f 帧 R̃_u/R̃_v 按论文 pp-xy＋pp-uv 留数映射（manuscript 
          3501–3505 行）合成，对论文 3512/3527 行印刷矩阵（δ 符号转录）；
          Euler 交叉式；xy 7 字母 u 块 f 帧留数实性。
     [c5] 平坦性：ε 缩放前连接 Σ R̂_a dlog L_a 的曲率＝0。
   导出（全部通过才写）：residues_eps.m（native/xy 留数＋phU＋Checks＋
   provenance 哈希）、residues_eps.tsv（xy 7 字母 u 块 f 帧留数 re/im，Python
   输运输入）、epsform_report.txt（日志）。
   输入：CHI3_AMPRT/05_reduce_<tag>/co2eps_table.tsv、02_export_<tag>/
   u_map.tsv、CDE_DIRECT/co2_table.tsv、PAPER_CDE（cde.m，只读对表源）。
   旋钮：B2T_MLCHI3_TAG（缺省 mlchi3）、B2T_MLCHI3_DELTA（缺省 7，须精确
   有理数）、B2T_OVERWRITE=1 才允许覆盖已有 residues_eps.m。
   退出码：0 全部通过；1 输入缺失/拒绝执行；2 检验失败。UTF-8（经 ASCII
   runner 调用）。 *)


(* ::Chapter:: *)
(*路径、旋钮与运行基建*)


(* ::Section::Closed:: *)
(*路径与输入读取*)

(* 任务根＝本脚本上溯 4 级（01-bubble/test/check_massless_bubble/）。 *)
Get[FileNameJoin[{Nest[DirectoryName, AbsoluteFileName[$InputFileName], 5],
    "common", "paths.wl"}]];
$HistoryLength = 0;

mlchiTag = Environment["B2T_MLCHI3_TAG"];
If[! StringQ[mlchiTag] || StringLength[mlchiTag] == 0, mlchiTag = "mlchi3"];
deltaEnv = Environment["B2T_MLCHI3_DELTA"];
dlv = If[StringQ[deltaEnv] && StringLength[deltaEnv] > 0,
   ToExpression[deltaEnv], 7];
If[! (IntegerQ[dlv] || Head[dlv] === Rational),
  Print["[mlchi-epsform] B2T_MLCHI3_DELTA 须为精确有理数：", deltaEnv]; Exit[1]];

epsTabPath = FileNameJoin[{P["CHI3_AMPRT"],
    "05_reduce_" <> mlchiTag, "co2eps_table.tsv"}];
umapPath = FileNameJoin[{P["CHI3_AMPRT"], "02_export_" <> mlchiTag, "u_map.tsv"}];
directTabPath = FileNameJoin[{P["CDE_DIRECT"], "co2_table.tsv"}];
paperPath = P["PAPER_CDE"];
outDir = FileNameJoin[{P["CHI3_AMPRT"], "05_epsform_" <> mlchiTag}];
residPath = FileNameJoin[{outDir, "residues_eps.m"}];
tsvPath = FileNameJoin[{outDir, "residues_eps.tsv"}];
reportPath = FileNameJoin[{outDir, "epsform_report.txt"}];
Scan[
  If[! FileExistsQ[#],
    Print["[mlchi-epsform] 失败：缺 ", #, "（先跑 05_dv2eps／05_reduce／02_export）"];
    Exit[1]] &,
  {epsTabPath, umapPath, directTabPath, paperPath}];
If[FileExistsQ[residPath] && Environment["B2T_OVERWRITE"] =!= "1",
  Print["[mlchi-epsform] 拒绝执行：residues_eps.m 已存在（B2T_OVERWRITE=1 覆盖）"];
  Exit[1]];
If[! DirectoryQ[outDir], CreateDirectory[outDir, CreateIntermediateDirectories -> True]];


(* ::Section::Closed:: *)
(*日志、写盘工具与通用判定*)

writeBytes[path_, bytes_] := Module[{str = OpenWrite[path, BinaryFormat -> True]},
   BinaryWrite[str, bytes]; Close[str]; Null];
writeText[path_, s_] := writeBytes[path, Select[ToCharacterCode[s, "UTF8"], # != 13 &]];
logLines = {};
log[x___] := (logLines = Append[logLines, StringRiffle[{x}, " "]]; Print[x];);
hard[msg_] := (log["FATAL ", msg];
   writeText[reportPath, StringRiffle[logLines, "\n"]]; Exit[2]);
conj[expr_] := expr /. Complex[re_, im_] :> Complex[re, -im];
realQ[expr_] := TrueQ[Together[expr - conj[expr]] === 0];
rePart[expr_] := Together[(expr + conj[expr])/2];
imPart[expr_] := Together[(expr - conj[expr])/(2 I)];
zeroQ[x_] := TrueQ[Together[x] === 0];
matrixZeroQ[m_] := And @@ (zeroQ /@ Flatten[m]);

nM = 17;
uCanon = {"u1", "u2", "u3", "u4", "u5", "u6", "u7", "u8", "u9", "u10",
   "v4", "v5", "v6", "v7", "v8", "v9", "v10"};
idxU = AssociationThread[uCanon -> Range[nM]];
vars = {"ss11", "P1", "P2"};
sym = AssociationThread[vars -> {ss11, P1, P2}];
log["[0] tag=", mlchiTag, " delta=", ToString[dlv]];


(* ::Chapter:: *)
(*Ξ(ep) 组装与 [c1] 直接路线对表*)


(* ::Section::Closed:: *)
(*u_map 行序与 phU*)

umRows = Rest[Import[umapPath, "TSV"]];
If[Length[umRows] =!= nM, hard["u_map 行数 " <> ToString[Length[umRows]]]];
If[umRows[[All, 1]] =!= uCanon, hard["u_map 行序与规范序不符"]];
phU = ToExpression /@ umRows[[All, 2]];
log["[1] phU = ", InputForm[phU]];


(* ::Section::Closed:: *)
(*co2eps/co2 两表通用解析器：Ξ^v（17x17，Together 后）*)

(* 列＝uName（行 i）、var（dsc3/ip1/ip2）、half（须 0）、j（列）、coeff；
   仅虚半为 0 的实行；缺行＝零元。 *)
readXi[tabPath_, tag_] := Module[{rows, xi, nRows = 0},
   rows = Rest[Import[tabPath, "TSV"]];
   If[rows === {}, hard[tag <> " 表为空"]];
   xi = AssociationThread[{"dsc3", "ip1", "ip2"} ->
      Table[ConstantArray[0, {nM, nM}], 3]];
   Scan[
    With[{r = #},
     If[Length[r] =!= 5, hard[tag <> " 列数 " <> ToString[Length[r]]]];
     With[{i = Lookup[idxU, r[[1]]], v = r[[2]], h = ToExpression[r[[3]]],
        j = ToExpression[r[[4]]], cf = ToExpression[r[[5]]]},
      If[MissingQ[i] || i === Null, hard[tag <> " 未知 uName: " <> r[[1]]]];
      If[! KeyMemberQ[xi, v], hard[tag <> " 未知变量: " <> ToString[v]]];
      If[h =!= 0, hard[tag <> " 出现虚半行（half=" <> ToString[h] <> "）"]];
      xi[v] = ReplacePart[xi[v], {i, j} -> Together[cf]]; nRows++]] &,
    rows];
   {xi, nRows}];

{xiBE, nRowsEps} = readXi[epsTabPath, "co2eps_table"];
nZeroCells = Count[Flatten[xiBE /@ Keys[xiBE]], 0];
log["[1] co2eps_table ", ToString[nRowsEps], " 行；Ξ 零元 ",
 ToString[nZeroCells], "/", ToString[3 nM nM]];


(* ::Section::Closed:: *)
(*[c1] ep=1/13 处逐元恒等于直接路线 co2_table*)

{xiOLD, nRowsOld} = readXi[directTabPath, "co2_table(direct)"];
chkC1 = AssociationThread[{"dsc3", "ip1", "ip2"} ->
   Table[matrixZeroQ[(xiBE[v] /. ep -> 1/13) - xiOLD[v]],
    {v, {"dsc3", "ip1", "ip2"}}]];
log["[c1] ep=1/13 处与直接路线 co2_table（", ToString[nRowsOld],
 " 行）逐元恒等: ", InputForm[chkC1]];
If[! And @@ Values[chkC1], hard["[c1] 直接路线对表失败"]];


(* ::Chapter:: *)
(*native 转换与 [c2] ε-form*)


(* ::Section::Closed:: *)
(*链规则 native 化：Ω^ss11/P1/P2（ep 满）与 Ω̂＝Ω/ep*)

(* Ω^ss11=Ξ^dsc3、Ω^P1=I Ξ^ip1、Ω^P2=I Ξ^ip2（∂/∂ip=-I ∂/∂P 链规则）；
   变量代换 dsc3->ss11、ip1->I P1、ip2->I P2。 *)
toNative = {dsc3 -> ss11, ip1 -> I P1, ip2 -> I P2};
omega = <|"ss11" -> Together[xiBE["dsc3"] /. toNative],
   "P1" -> Together[I*xiBE["ip1"] /. toNative],
   "P2" -> Together[I*xiBE["ip2"] /. toNative]|>;
Do[If[matrixZeroQ[omega[v]], log["[2] 注意：Ω^", v, " 全零"]], {v, vars}];
hatOf[m_] := Map[Together[Cancel[#/ep]] &, m, {2}];
omegaHat = <|"ss11" -> hatOf[omega["ss11"]],
   "P1" -> hatOf[omega["P1"]], "P2" -> hatOf[omega["P2"]]|>;


(* ::Section::Closed:: *)
(*[c2] Ω̂ 全元 ep-free*)

chkC2 = FreeQ[Flatten[Values[omegaHat]], ep];
log["[c2] ε-form：Ω/ep 完全 ep-free: ", chkC2];
If[! chkC2, hard["[c2] ε-form 失败（Ω/ep 残留 ep）"]];


(* ::Chapter:: *)
(*[c3] 结构检查与 8 字母留数提取*)


(* ::Section::Closed:: *)
(*u 子空间不变、v 行不取 u 顶、Euler*)

chkUinv = AssociationThread[vars ->
   Table[matrixZeroQ[omegaHat[v][[1 ;; 10, 11 ;; 17]]], {v, vars}]];
log["[c3] u-subspace invariance (rows u, cols v): ", InputForm[chkUinv]];
If[! And @@ Values[chkUinv], hard["[c3] u 子空间不变性破坏"]];
chkVnoUtop = AssociationThread[vars ->
   Table[matrixZeroQ[omegaHat[v][[11 ;; 17, 4 ;; 10]]], {v, vars}]];
log["[c3] v rows do not source u-top: ", InputForm[chkVnoUtop]];
If[! And @@ Values[chkVnoUtop], hard["[c3] v 行取到 u 顶"]];
eulerM = Together[ss11*omegaHat["ss11"] + P1*omegaHat["P1"] + P2*omegaHat["P2"]];
chkEuler = matrixZeroQ[eulerM + 2 (1 + dlv) IdentityMatrix[nM]];
log["[c3] Euler = -2(1+delta) Id: ", chkEuler];
If[! chkEuler, hard["[c3] Euler 关系失败"]];


(* ::Section::Closed:: *)
(*8 字母留数（Limit）与常数性、逐字母 u 块闭合*)

(* 8 字母 native：ss11±P1、ss11±P2、P1+P2（backend 帧因式分解后的形，
   直接路线残差分母 (P1^2-ss11^2)(P2^2-ss11^2) 实证）；留数＝极点处
   (vv-root)*Ω̂^v 的极限，字母均为 vv-root 线性形。 *)
letters = {ss11, P1, P2, ss11 + P1, ss11 - P1, ss11 + P2, ss11 - P2, P1 + P2};
letterKeys = {"ss11", "P1", "P2", "ss11+P1", "ss11-P1",
   "ss11+P2", "ss11-P2", "P1+P2"};
resSpec = {{"ss11", ss11, 0}, {"P1", P1, 0}, {"P2", P2, 0},
   {"ss11", ss11, -P1}, {"ss11", ss11, P1},
   {"ss11", ss11, -P2}, {"ss11", ss11, P2},
   {"P1", P1, -P2}};
residues = Table[
   With[{vname = s[[1]], vv = s[[2]], root = s[[3]]},
    Map[If[zeroQ[#], 0, Together[Limit[(vv - root)*#, vv -> root]]] &,
      omegaHat[vname], {2}]],
   {s, resSpec}];
chkConst = And @@ (FreeQ[#, ss11 | P1 | P2 | ep] & /@ Flatten[residues]);
log["[c3] residues constant (FreeQ kinematics|ep): ", chkConst];
If[! chkConst, hard["[c3] 留数非常数"]];
chkLetterU = And @@ Table[matrixZeroQ[residues[[a]][[1 ;; 10, 11 ;; 17]]], {a, 8}];
log["[c3] per-letter u-block closure (rows u, cols v): ", chkLetterU];
If[! chkLetterU, hard["[c3] 单字母 u 块不闭合（输运前提破坏）"]];


(* ::Section::Closed:: *)
(*dlog 重构：Ω̂^v = Σ_a R̂_a ∂_v log L_a*)

chkDlog = Association[];
Do[
  recon = Sum[residues[[a]]*D[Log[letters[[a]]], sym[v]], {a, 8}];
  chkDlog[v] = matrixZeroQ[Together[omegaHat[v] - recon]];
  log["[c3] dlog reconstruction ", v, ": ", chkDlog[v]], {v, vars}];
log["[c3] dlog reconstruction: ", InputForm[chkDlog]];
If[! And @@ Values[chkDlog], hard["[c3] dlog 重构失败"]];


(* ::Chapter:: *)
(*[c4] 论文对表：cde.m（ep 符号）与留数映射印刷件*)


(* ::Section::Closed:: *)
(*cde.m 三尺度矩阵拉回（ep 符号、delta=δ、eta=δε）与 17x17 期望*)

paper = Get[paperPath];
paperA = paper["UnscaledThreeScaleMatrices"];
pull = {k1 -> -P1, k2 -> -P2, K -> ss11, delta -> dlv, eta -> dlv*ep};
pullSwap = {k1 -> -P2, k2 -> -P1, K -> ss11, delta -> dlv, eta -> dlv*ep};
(* mkExpected：u 块＝论文矩阵（k1/k2 链规则取负），v 行＝σ 像（k1<->k2）
   只源接触列 1..3；ArrayFlatten 平列表 {a,b} 有块行歧义，用 Join[.,.,2]。 *)
mkExpected[vname_] := Module[{au, av},
   au = <|"ss11" -> Together[paperA[K] /. pull],
      "P1" -> Together[-paperA[k1] /. pull],
      "P2" -> Together[-paperA[k2] /. pull]|>;
   av = <|"ss11" -> Together[paperA[K] /. pullSwap],
      "P1" -> Together[-paperA[k2] /. pullSwap],
      "P2" -> Together[-paperA[k1] /. pullSwap]|>;
   ArrayFlatten[{{au[vname], ConstantArray[0, {10, 7}]},
      {Join[av[vname][[4 ;; 10, 1 ;; 3]], ConstantArray[0, {7, 7}], 2],
       av[vname][[4 ;; 10, 4 ;; 10]]}}]];
phaseM = Table[I^(phU[[j]] - phU[[i]]), {i, nM}, {j, nM}];
chkPaperExact = AssociationThread[vars ->
   Table[matrixZeroQ[omega[v] - mkExpected[v]*phaseM], {v, vars}]];
log["[c4] full 17x17 equals phase-adjusted paper expectation (ep symbolic): ",
 InputForm[chkPaperExact]];
If[! And @@ Values[chkPaperExact], hard["[c4] cde.m 对表失败（ep 符号）"]];


(* ::Section::Closed:: *)
(*f 帧共轭与 xy 7 字母留数（u 块）*)

(* U^B_i = I^(-phU_i) f_i → R̂^f = D R̂^B D^(-1)，(R̂^f)_{ij} =
   I^{phU_i-phU_j} (R̂^B)_{ij}；与 expected=paper*phaseM 同一约定。 *)
resF = Table[
   Table[I^(phU[[i]] - phU[[j]]) residues[[a]][[i, j]], {i, nM}, {j, nM}],
   {a, 8}];
resFA = AssociationThread[letterKeys -> resF];
resFU[k_] := resFA[k][[1 ;; 10, 1 ;; 10]];
(* pp-xy 留数映射（manuscript ）：R_x、R_y 含 4 项，其余直取单字母。
   native 对应 p±E1=ss11∓P1、E1+E2=P1+P2、p±E2=ss11∓P2（字母差常数符号
   不影响 dlog）。 *)
RyChk = -(resFU["P2"] + resFU["ss11+P2"] + resFU["ss11-P2"] + resFU["P1+P2"]);
xyRes = <|"x" -> -(resFU["P1"] + resFU["ss11+P1"] + resFU["ss11-P1"] + resFU["P1+P2"]),
   "y" -> RyChk,
   "1-x" -> resFU["ss11+P1"], "1+x" -> resFU["ss11-P1"],
   "1-y" -> resFU["ss11+P2"], "1+y" -> resFU["ss11-P2"],
   "x+y" -> resFU["P1+P2"]|>;
chkXYReal = And @@ (matrixZeroQ[Map[imPart, xyRes[#], {2}]] & /@ Keys[xyRes]);
log["[c4] xy 7 letter f-frame u-block residues real: ", chkXYReal];
If[! chkXYReal, hard["[c4] xy 留数 f 帧非实（相位记账异常）"]];


(* ::Section::Closed:: *)
(*R̃_u/R̃_v 对表论文 3512/3527 行印刷矩阵（δ 符号转录）*)

(* pp-uv 留数映射（manuscript ）：R̃_u=R_x、R̃_v=R_x+R_y+R_{x+y}；
   论文印刷件按 δ 符号转录（04_boundary.py 同源转录）。 *)
rtuHalf = {{4 dl, 0, 0, 0, 0, 0, 0, 0, 0, 0},
   {0, 4 dl, 0, 0, 0, 0, 0, 0, 0, 0},
   {0, 0, 4 dl, 0, 0, 0, 0, 0, 0, 0},
   {dl, 0, 0, 2 dl, 0, 0, 0, 0, 0, 0},
   {0, 0, 0, 0, 4 (dl + 1), 0, 0, 0, 0, 0},
   {0, 0, 0, 0, 2 dl, 2 dl, 0, 0, 0, 0},
   {0, 0, 0, 0, 0, 0, 4 (dl + 2), 0, 0, 0},
   {0, 0, 0, 0, 0, 0, -2 dl, 2 dl, 0, 0},
   {0, -dl, 0, 0, 4 dl, 0, 0, 0, 2 dl, 0},
   {0, 0, -dl, 0, 0, 0, -4 dl, 0, 0, 2 dl}};
RTU = rtuHalf/2;
RTV = {{2 dl, 0, 0, 0, 0, 0, 0, 0, 0, 0},
   {0, 2 dl, 0, 0, 0, 0, 0, 0, 0, 0},
   {0, 0, 2 dl, 0, 0, 0, 0, 0, 0, 0},
   {0, 0, 0, 2 dl, 0, 0, 0, 0, 0, 0},
   {0, 0, 0, 0, 2 (dl + 1), 0, 0, 0, 0, 0},
   {0, 0, 0, 0, 0, 2 (dl + 1), 0, 0, 0, 0},
   {0, 0, 0, 0, 0, 0, 2 (dl + 2), 0, 0, 0},
   {0, 0, 0, 0, 0, 0, 0, 2 (dl + 2), 0, 0},
   {0, 0, 0, 0, 2 dl, -2 dl, 0, 0, 2 dl, 0},
   {0, 0, 0, 0, 0, 0, -2 dl, -2 dl, 0, 2 dl}};
RtuChk = xyRes["x"];
RtvChk = xyRes["x"] + xyRes["y"] + xyRes["x+y"];
chkRTU = matrixZeroQ[Together[RtuChk - (RTU /. dl -> dlv)]];
chkRTV = matrixZeroQ[Together[RtvChk - (RTV /. dl -> dlv)]];
log["[c4] R~_u = R_x matches paper (3512): ", chkRTU];
log["[c4] R~_v = R_x+R_y+R_{x+y} matches paper (3527): ", chkRTV];
If[! chkRTU, hard["[c4] R~_u 留数映射对表失败"]];
If[! chkRTV, hard["[c4] R~_v 留数映射对表失败"]];
(* Euler 交叉式：Σ_a R̂_a = -2(1+delta) Id → -Σ_{a≠ss11} R̂_a =
   R̂_{ss11}+2(1+delta) Id，左端即 R̃_v。 *)
chkEulerCross = matrixZeroQ[
   Together[resFU["ss11"] + 2 (1 + dlv) IdentityMatrix[10] - RtvChk]];
log["[c4] Euler cross form R~_ss11+2(1+delta)Id = R~_v: ", chkEulerCross];
If[! chkEulerCross, hard["[c4] Euler 交叉式失败"]];
chkComm = matrixZeroQ[Together[RtuChk.RtvChk - RtvChk.RtuChk]];
log["[c4] [R~_u, R~_v] = 0 (corner indicial 前提): ", chkComm];


(* ::Chapter:: *)
(*[c5] 平坦性（ε 缩放前连接）*)


(* ::Section::Closed:: *)
(*曲率＝0*)

reconA = AssociationThread[vars -> Table[
    Together[Sum[residues[[a]]*D[Log[letters[[a]]], sym[v]], {a, 8}]], {v, vars}]];
curv[u_, v_] := Together[D[reconA[u], sym[v]] - D[reconA[v], sym[u]]
    + reconA[u].reconA[v] - reconA[v].reconA[u]];
chkFlat = {matrixZeroQ[curv["ss11", "P1"]], matrixZeroQ[curv["ss11", "P2"]]};
log["[c5] flatness (ss11,P1),(ss11,P2): ", chkFlat];
If[! And @@ chkFlat, hard["[c5] 平坦性失败"]];


(* ::Chapter:: *)
(*导出与裁定*)


(* ::Section::Closed:: *)
(*residues_eps.m / residues_eps.tsv / 报告*)

result = <|
   "RowLabels" -> uCanon,
   "PhU" -> phU,
   "Delta" -> dlv,
   "Letters" -> letters,
   "ResiduesBackend" -> AssociationThread[letterKeys -> residues],
   "ResiduesF" -> resFA,
   "ResiduesXYu" -> xyRes,
   "Checks" -> <|"CrossDirect" -> chkC1, "EpFree" -> chkC2,
      "UInvariant" -> chkUinv, "VNoUTop" -> chkVnoUtop,
      "LetterUBlock" -> chkLetterU, "Euler" -> chkEuler,
      "ConstantResidues" -> chkConst, "Dlog" -> chkDlog,
      "PaperExact" -> chkPaperExact, "RTU" -> chkRTU, "RTV" -> chkRTV,
      "EulerCrossRv" -> chkEulerCross, "XYReal" -> chkXYReal,
      "Commutator" -> chkComm, "Flatness" -> chkFlat|>,
   "Provenance" -> <|
      "Co2EpsTable" -> epsTabPath,
      "Co2EpsSHA256" -> FileHash[epsTabPath, "SHA256"],
      "UMap" -> umapPath,
      "UMapSHA256" -> FileHash[umapPath, "SHA256"],
      "Co2Direct" -> directTabPath,
      "Co2DirectSHA256" -> FileHash[directTabPath, "SHA256"],
      "PaperCDE" -> paperPath,
      "PaperCDESHA256" -> FileHash[paperPath, "SHA256"]|>|>;
Put[result, residPath];

(* tsv：xy 7 字母 u 块 f 帧留数全 100 元（含零），re/im 分列精确有理串；
   Python 输运侧按字母名组 10x10 矩阵，虚部按实性检查恒为 0。 *)
tsvLines = Prepend[
   Flatten[Table[
     With[{e = Together[xyRes[k][[i, j]]]},
      StringRiffle[{k, ToString[i], ToString[j],
        ToString[InputForm[rePart[e]]], ToString[InputForm[imPart[e]]]}, "\t"]],
    {k, Keys[xyRes]}, {i, 10}, {j, 10}]],
   "letter\ti\tj\tre\tim"];
writeText[tsvPath, StringRiffle[tsvLines, "\n"] <> "\n"];

log["VERDICT [c1]-[c5] 全部通过；导出 residues_eps.m/.tsv"];
writeText[reportPath, StringRiffle[logLines, "\n"]];
Exit[0]
