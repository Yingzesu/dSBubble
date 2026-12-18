(* ::Package:: *)
(* 09_bubble2theta_dia_scale_degrees.wl —— sym 线（E1==E2 对角折入）双 theta 无质量
   bubble：认证主积分基的标度次数（Euler 齐次次数），供步骤 2.5 的 scaling relation
   检查用。generic 线的对应脚本＝generic/02_numeric_de/0211_scale_degrees.wl。
   机制：直接用 dSIBP 包内部的通用 loop topology 次数公式
   dsLoopTopologyDegree[int, variables, weights, context]
   ＝ loopCount·dim − Σa_phys − Σb_phys − vertexCount ＋ 2Σisp ＋ prefactorDegree，
   其中 a_phys＝a＋顶点幂次零点 α、b_phys＝线幂次零点补齐后的 b、prefactorDegree 是
   sector 前置因子在 (ss11,E1,E2) 上的 Euler 次数（权重 {1,1,1}）。不自造次数公式。
   宿主 caseInput 与 07_bubble2theta_dia_de_export.wl 逐字一致（conv_vertex 折入、
   parityConstraints {}）；幂次零点只代入探针有理数（dim/α/β），运动学 ss11、E1、E2
   保持符号（次数本身是常数）。
   输入：reduction/bubble/symbubble/masters_t3.tsv（jkey 列＝主积分指标表示，唯一真源）。
   输出：SYM_DEG_OUT（缺省 reduction/bubble/symbubble/scale_degrees.tsv）：
   idx、jkey、degreeSymbolic、degreeNumeric。退出码 0 成功；1 初始化/解析失败；
   2 次数计算失败（含 dsLoopTopologyDegree 不可见）。
   UTF-8（经 run_09_degrees.wl ASCII runner 调用）。 *)


(* ::Chapter:: *)
(*路径配置与主积分基读入*)

(* 任务根＝本脚本上溯 4 级（01-bubble/code/sym/）；接统一路径配置。 *)
Get[FileNameJoin[{DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]], "common", "paths.wl"}]];
projectRoot = P["PROJECT_ROOT"];
packageDir = P["PACKAGE_DIR"];
$HistoryLength = 0;

If[! MemberQ[$Path, packageDir], PrependTo[$Path, packageDir]];
Needs["dSIBP`"];

mastersPath = FileNameJoin[{projectRoot, "reduction", "bubble", "symbubble", "masters_t3.tsv"}];
If[! FileExistsQ[mastersPath],
  Print["[09deg] 失败：找不到主积分表 ", mastersPath]; Exit[1]];
masterRows = Rest[Import[mastersPath, "TSV"]];
masterRows = SortBy[Select[masterRows, Length[#] >= 4 && StringQ[#[[1]]] &],
   ToExpression[#[[2]]] &];
masterKeys = masterRows[[All, 1]];
masterInts = ToExpression /@ masterKeys;
If[Length[masterInts] == 0 || ! (And @@ (Head[#] === J & /@ masterInts)),
  Print["[09deg] 失败：主积分表解析异常（", Length[masterInts], " 行）"]; Exit[1]];
Print["[09deg] 主积分基 ", Length[masterInts], " 个（", mastersPath, "）"];


(* ::Chapter:: *)
(*case 输入与初始化（与 07 同宿主）*)

masslessLine[lineId_Integer, mom_] :=
  <|"id" -> lineId, "endpoints" -> {v1, v2}, "momentum" -> mom,
    "massType" -> "massless"|>;

Get[FileNameJoin[{projectRoot, "01-bubble", "test", "singletheta_st_conv_vertex.wl"}]];

caseInput = <|
   "name" -> "bubble2thetaTwoE",
   "vertices" -> {
     <|"id" -> v1, "vertexType" -> "+", "externalLegEnergy" -> E1|>,
     <|"id" -> v2, "vertexType" -> "+", "externalLegEnergy" -> E2|>},
   "lines" -> {masslessLine[1, q], masslessLine[2, q - k]},
   "loopMomenta" -> {q},
   "loopExternalMomenta" -> {k},
   "independentExternalMomenta" -> {},
   "ibpMode" -> "full",
   "ispData" -> {},
   "zeroPointRules" -> {a0[v1] -> alpha1, a0[v2] -> alpha2,
     b0[1] -> beta1, b0[2] -> beta2},
   "symmetryRules" -> singlethetaStVertexRules,
   "parityConstraints" -> {}
   |>;

(* 幂次零点＝步骤 1 认证同点（对称 alpha、beta=0）。 *)
probeRules = {dim -> 37/13, alpha1 -> 7/13, alpha2 -> 7/13, beta1 -> 0, beta2 -> 0};

context = DSInit[caseInput, WriteInitializationFiles -> False,
   GenerateDerivativeMetadata -> False];
If[Lookup[context, "status", "missing"] =!= "initialized",
  Print["[09deg] DSInit 失败: ", Lookup[context, "status", "missing"]]; Exit[1]];


(* ::Chapter:: *)
(*逐主积分求 Euler 次数*)

(* 变量与权重：{ss11, E1, E2}、权重全 1（Euler 算符 ss11∂_ss11＋E1∂_E1＋E2∂_E2）。
   次数公式是包内私有符号（Kernel/dSIBP.wl 的 Begin["`Private`"] 段），须全名引用。 *)
scaleVars = {ss11, E1, E2};
scaleWeights = {1, 1, 1};
loopDegree = dSIBP`Private`dsLoopTopologyDegree;

If[! ValueQ[loopDegree],
  Print["[09deg] 失败：包内 dSIBP`Private`dsLoopTopologyDegree 不可见（包结构变动？）"];
  Exit[2]];

degreeRows = {};
Do[
  deg = Quiet@Check[
     loopDegree[masterInts[[i]], scaleVars, scaleWeights, context], $Failed];
  If[deg === $Failed,
    Print["[09deg] 失败：第 ", i, " 个主积分次数计算失败：", masterKeys[[i]]]; Exit[2]];
  degSym = Together[deg];
  degNum = Together[degSym /. probeRules];
  If[! NumericQ[degNum],
    Print["[09deg] 失败：第 ", i, " 个次数代入幂次零点后仍非数值：",
      InputForm[degNum]]; Exit[2]];
  AppendTo[degreeRows, {ToString[i], masterKeys[[i]],
    ToString[InputForm[degSym]], ToString[InputForm[degNum]]}];
  , {i, Length[masterInts]}];


(* ::Chapter:: *)
(*落盘*)

outPath = Environment["SYM_DEG_OUT"];
If[! StringQ[outPath] || StringLength[outPath] == 0,
  outPath = FileNameJoin[{projectRoot, "reduction", "bubble", "symbubble",
     "scale_degrees.tsv"}]];
Export[outPath, StringRiffle[#, "\t"] & /@ degreeRows, "Table"];
Print["[09deg] 次数表 ", Length[degreeRows], " 行 -> ", outPath];
Print["[09deg] 次数（数值）: ", StringRiffle[degreeRows[[All, 4]], ", "]];
Exit[0]
