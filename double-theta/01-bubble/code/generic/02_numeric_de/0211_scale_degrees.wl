(* ::Package:: *)
(* 0211_scale_degrees.wl —— general（E1≠E2）双 theta 无质量 bubble：认证主积分基的
   标度次数（Euler 齐次次数）计算，供步骤 2.5 的 scaling relation 检查用。
   机制：直接用 dSIBP 包内部的通用 loop topology 次数公式
   dsLoopTopologyDegree[int, variables, weights, context]
   ＝ loopCount·dim − Σa_phys − Σb_phys − vertexCount ＋ 2Σisp ＋ prefactorDegree，
   其中 a_phys＝a＋顶点幂次零点 α、b_phys＝线幂次零点补齐后的 b、prefactorDegree 是
   sector 前置因子在 (ss11,P1,P2) 上的 Euler 次数（权重 {1,1,1}，与对角线 DE 旧证书
   ss11·Ω^ss11＋E1·Ω^E1＋E2·Ω^E2＝deg·Id 同口径）。不自造次数公式。
   宿主 caseInput 与 0200_de_export.wl 同口径（general 谱系；B2T_SYM=linesym
   缺省＝线交换 symmetryRules＋对称幂次零点探针，none＝退役无对称宿主）；
   幂次零点只代入探针有理数（dim/α/β），运动学 ss11、P1、P2 保持符号（次数本身是常数）。
   输入：B2T_MASTERS_TSV（缺省 reduction/bubble/generic/masters_t3.tsv）的 jkey 列
   ＝主积分指标表示，唯一真源；步骤 3 换 dlog_basis.tsv 同格式即可。
   旋钮：B2T_PROBE_DIM 只替换探针 dim（缺省 37/13），须与 DE 导出的 dim 同口径；
   B2T_PROBE_PHYS 沿物理轨迹取整点；B2T_PROBE 五参数直给（优先级最高）——
   均与 0200 同名旋钮同口径。
   输出：B2T_DEG_OUT（缺省 reduction/bubble/generic/scale_degrees.tsv）：
   idx、jkey、degreeSymbolic、degreeNumeric。退出码 0 成功；1 初始化/解析失败；
   2 次数计算失败（含 dsLoopTopologyDegree 不可见）。 *)


(* ::Chapter:: *)
(*路径配置与主积分基读入*)

(* 任务根＝本脚本上溯 4 级（01-bubble/code/generic/02_numeric_de/）；接统一路径配置。 *)
Get[FileNameJoin[{DirectoryName[DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]]], "common", "paths.wl"}]];
projectRoot = P["PROJECT_ROOT"];
packageDir = P["PACKAGE_DIR"];
$HistoryLength = 0;

If[! MemberQ[$Path, packageDir], PrependTo[$Path, packageDir]];
Needs["dSIBP`"];

(* B2T_SYM=linesym（缺省）／none，与 0200/0201 同口径；次数公式虽不依赖规则，
   宿主保持一致以防口径漂移。 *)
symMode = Environment["B2T_SYM"];
If[! StringQ[symMode] || symMode === "", symMode = "linesym"];
If[! MemberQ[{"linesym", "none"}, symMode],
  Print["[02deg] B2T_SYM 只支持 linesym/none，当前: ", symMode]; Exit[1]];
lineSymQ = symMode === "linesym";
If[lineSymQ,
  Get[P["RULE_LINE_SYM"]];
  symmetryRulesValue = bubble2thetaLineSymRules,
  symmetryRulesValue = {}];
Print["[02deg] B2T_SYM=", symMode];

mastersPath = FileNameJoin[{projectRoot, "reduction", "bubble", "generic", "masters_t3.tsv"}];
mastersEnv = Environment["B2T_MASTERS_TSV"];
If[StringQ[mastersEnv] && StringLength[mastersEnv] > 0,
  mastersPath = If[FileExistsQ[mastersEnv], mastersEnv,
    FileNameJoin[{projectRoot, mastersEnv}]]];
If[! FileExistsQ[mastersPath],
  Print["[02deg] 失败：找不到主积分表 ", mastersPath]; Exit[1]];
masterRows = Rest[Import[mastersPath, "TSV"]];
masterRows = SortBy[Select[masterRows, Length[#] >= 4 && StringQ[#[[1]]] &],
   ToExpression[#[[2]]] &];
masterKeys = masterRows[[All, 1]];
masterInts = ToExpression /@ masterKeys;
If[Length[masterInts] == 0 || ! (And @@ (Head[#] === J & /@ masterInts)),
  Print["[02deg] 失败：主积分表解析异常（", Length[masterInts], " 行）"]; Exit[1]];
Print["[02deg] 主积分基 ", Length[masterInts], " 个（", mastersPath, "）"];


(* ::Chapter:: *)
(*case 输入与初始化（与 0200 同宿主）*)

masslessLine[lineId_Integer, mom_] :=
  <|"id" -> lineId, "endpoints" -> {v1, v2}, "momentum" -> mom,
    "massType" -> "massless"|>;

caseInput = <|
   "name" -> "bubble2thetaMassless",
   "vertices" -> {
     <|"id" -> v1, "vertexType" -> "+", "externalLegEnergy" -> P1|>,
     <|"id" -> v2, "vertexType" -> "+", "externalLegEnergy" -> P2|>},
   "lines" -> {masslessLine[1, q], masslessLine[2, q - k]},
   "loopMomenta" -> {q},
   "loopExternalMomenta" -> {k},
   "independentExternalMomenta" -> {},
   "ibpMode" -> "full",
   "ispData" -> {},
   "zeroPointRules" -> {a0[v1] -> alpha1, a0[v2] -> alpha2,
     b0[1] -> beta1, b0[2] -> beta2},
   "symmetryRules" -> symmetryRulesValue,
   "parityConstraints" -> {}
   |>;

(* 幂次零点＝步骤 1 认证同点（linesym＝对称幂次零点；none＝非对称 alpha/beta，
   退役对照）。次数本身含 dim，换探针时必须同口径重算。B2T_PROBE_DIM 只换 dim；
   B2T_PROBE_PHYS="<delta>,<eps>" 沿物理轨迹取整点（dim=3-2eps、
   alpha_i=delta*eps、beta_i=0），与 0200 同口径——ε 标度检验两点必须同 delta，
   理由见 0200_de_export.wl 的探针注释。 *)
probeDimEnv = Environment["B2T_PROBE_DIM"];
probeDim = If[StringQ[probeDimEnv] && StringLength[probeDimEnv] > 0,
   ToExpression[probeDimEnv], 37/13];
If[! (NumberQ[probeDim] && Im[probeDim] === 0),
  Print["[02deg] B2T_PROBE_DIM 须为实数：", probeDimEnv]; Exit[1]];
{probeA1, probeA2, probeB1, probeB2} =
   If[lineSymQ, {7/13, 7/13, 0, 0}, {7/13, 11/17, 5/19, 9/23}];
physEnv = Environment["B2T_PROBE_PHYS"];
If[StringQ[physEnv] && StringLength[physEnv] > 0,
  physParts = ToExpression /@ StringSplit[physEnv, ","];
  If[! (Length[physParts] === 2 && (And @@ (NumberQ /@ physParts))),
   Print["[02deg] B2T_PROBE_PHYS 须为 <delta>,<eps>：", physEnv]; Exit[1]];
  probeEps = physParts[[2]];
  probeDim = 3 - 2 probeEps;
  probeA1 = probeA2 = physParts[[1]]*probeEps;
  probeB1 = probeB2 = 0;
  Print["[02deg] 物理轨迹探针 delta=", physParts[[1]], " eps=", probeEps,
   " -> dim=", probeDim, " alpha=", probeA1, " beta=0"]];
(* B2T_PROBE="<dim>,<alpha1>,<alpha2>,<beta1>,<beta2>" 五参数直给，优先级最高，
   与 0200 同名旋钮同口径。 *)
rawEnv = Environment["B2T_PROBE"];
If[StringQ[rawEnv] && StringLength[rawEnv] > 0,
  rawParts = ToExpression /@ StringSplit[rawEnv, ","];
  If[! (Length[rawParts] === 5 && (And @@ (NumberQ /@ rawParts))),
   Print["[02deg] B2T_PROBE 须为 dim,alpha1,alpha2,beta1,beta2：", rawEnv]; Exit[1]];
  {probeDim, probeA1, probeA2, probeB1, probeB2} = rawParts;
  Print["[02deg] 原始探针 dim=", probeDim, " alpha=", {probeA1, probeA2},
   " beta=", {probeB1, probeB2}]];
(* linesym 规则只在对称幂次零点下成立（同 0200 的校验）。 *)
If[lineSymQ && ! TrueQ[probeA1 === probeA2 && probeB1 === 0 && probeB2 === 0],
  Print["[02deg] linesym 探针须 alpha1=alpha2、beta1=beta2=0，当前: ",
    {probeA1, probeA2, probeB1, probeB2}]; Exit[1]];
probeRules = {dim -> probeDim, alpha1 -> probeA1, alpha2 -> probeA2,
   beta1 -> probeB1, beta2 -> probeB2};

context = DSInit[caseInput, WriteInitializationFiles -> False,
   GenerateDerivativeMetadata -> False];
If[Lookup[context, "status", "missing"] =!= "initialized",
  Print["[02deg] DSInit 失败: ", Lookup[context, "status", "missing"]]; Exit[1]];


(* ::Chapter:: *)
(*逐主积分求 Euler 次数*)

(* 变量与权重：{ss11, P1, P2}、权重全 1（Euler 算符 ss11∂_ss11＋P1∂_P1＋P2∂_P2）。
   次数公式是包内私有符号（Kernel/dSIBP.wl 的 Begin["`Private`"] 段），须全名引用。 *)
scaleVars = {ss11, P1, P2};
scaleWeights = {1, 1, 1};
loopDegree = dSIBP`Private`dsLoopTopologyDegree;

If[! ValueQ[loopDegree],
  Print["[02deg] 失败：包内 dSIBP`Private`dsLoopTopologyDegree 不可见（包结构变动？）"];
  Exit[2]];

degreeRows = {};
Do[
  deg = Quiet@Check[
     loopDegree[masterInts[[i]], scaleVars, scaleWeights, context], $Failed];
  If[deg === $Failed,
    Print["[02deg] 失败：第 ", i, " 个主积分次数计算失败：", masterKeys[[i]]]; Exit[2]];
  degSym = Together[deg];
  degNum = Together[degSym /. probeRules];
  If[! NumericQ[degNum],
    Print["[02deg] 失败：第 ", i, " 个次数代入幂次零点后仍非数值：",
      InputForm[degNum]]; Exit[2]];
  AppendTo[degreeRows, {ToString[i], masterKeys[[i]],
    ToString[InputForm[degSym]], ToString[InputForm[degNum]]}];
  , {i, Length[masterInts]}];


(* ::Chapter:: *)
(*落盘*)

outPath = Environment["B2T_DEG_OUT"];
If[! StringQ[outPath] || StringLength[outPath] == 0,
  outPath = FileNameJoin[{projectRoot, "reduction", "bubble", "generic",
     "scale_degrees.tsv"}]];
Export[outPath, StringRiffle[#, "\t"] & /@ degreeRows, "Table"];
Print["[02deg] 次数表 ", Length[degreeRows], " 行 -> ", outPath];
Print["[02deg] 次数（数值）: ",
  StringRiffle[degreeRows[[All, 4]], ", "]];
Exit[0]
