(* ::Package:: *)
(* 07_bubble2theta_dia_de_export.wl —— sym 线（E1==E2 对角折入双 theta bubble）
   步骤 2 的 formal DE 导出：把认证出的 14 主积分强制为 userMI 基，并对三个
   运动学变量 {ss11, E1, E2} 展开求导像，导出可直接喂 ratracer 的 formal 系统。
   generic 线（E1≠E2 全宇称）的对应脚本＝generic/02_numeric_de/0200_de_export.wl。

   宿主与 04_bubble2theta_dia_autofree_export.wl 完全一致（conv_vertex 顶点交换
   规范化、parityConstraints {}、两顶点外能 E1/E2、调节子点 eps=1/13、delta=7
   → dim=37/13、alpha1=alpha2=7/13、beta1=beta2=0），故认证基的 J 键必在积分表内。
   导出系统只在 E1==E2 切片有效：backend 变量＝{ie1, ie2, dsc3}
   （E1->-I*ie1、E2->-I*ie2、ss11->dsc3），约化点必须取 ie1==ie2＝3/5、dsc3=17/7。

   基来源（唯一真源，不在脚本内硬抄）：
   reduction/bubble/symbubble/masters_t3.tsv 的 jkey 列，14 行。
   认证结论：M_sym＝a[0,5]×b[-3,7]、Δ_sym＝(0,0,2,3)、盒外列 0、证零 36。

   包络（SYM_STAGE_SPEC＝"<suffix>,<aMin>,<aMax>,<bMin>,<bMax>"）：缺省直接取
   E_DE＝C_DE⊕Δ_sym＝a[0,5]×b[-6,9]（Δ_sym 的 a 侧为 0，masters 盒 a[0,5]
   即 C_DE 的 a 侧；b 侧下扩 3、上扩 2）。脚本仍从求导像实测 C_DE 并打印
   C_DE⊕Δ_sym 供核对：若实测 C_DE 比假定小，正式段按打印值收窄重跑一次。
   求导像出包络时 DSUserMI 报 missingDerivativeIntegrals 并以退出码 2 终止；
   按管线步骤 2.1 口径外扩一轮 Δ 重跑，不得中途改 target。

   种子过滤器：SYM_SEEDCUT＝"Ex1,Ex2,Ex3,Ex4"（A＝Automatic），缺省
   {10,4,10,4}——DE 系统要的是关系饱和（Ex1/Ex3 是真旋钮、Ex2/Ex4 实测惰性；
   用户裁定 Ex1/Ex3 不取 14）。SYM_UNCUT=1 全关过滤器。
   输出目录已存在时须 SYM_OVERWRITE=1。
   输出：01-bubble/tmp_results/07_de_<suffix>/（userSystem/ibp.kira、
   dsibp-export-manifest.wl 由 DSKiraExport 落盘；integral_map.tsv、
   usermi_map.tsv、de_targets.tsv、cde_box.tsv、ratracer_set.txt、summary.txt
   本脚本落盘）。消费方＝09_bubble2theta_dia_de_matrix.py。
   退出码：0 成功；1 初始化/输入失败；2 生成、求导像闭包或导出失败。
   UTF-8（经 run_07_de.wl ASCII runner 调用）。 *)


(* ::Chapter:: *)
(*路径配置与 stage 解析*)

(* 任务根＝本脚本上溯 4 级（01-bubble/code/sym/）；接统一路径配置。 *)
Get[FileNameJoin[{DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]], "common", "paths.wl"}]];
projectRoot = P["PROJECT_ROOT"];
packageDir  = P["PACKAGE_DIR"];
(* 大系统内存纪律：不保留 In/Out 历史。 *)
$HistoryLength = 0;
scriptStart = AbsoluteTime[];

stageSpec = Environment["SYM_STAGE_SPEC"];
stageSuffix = "de"; aRange = {0, 5}; bRange = {-6, 9};
If[StringQ[stageSpec] && StringLength[stageSpec] > 0,
  specParts = StringSplit[stageSpec, ","];
  If[Length[specParts] =!= 5,
    Print["[07de] SYM_STAGE_SPEC 格式错误（须 suffix,aMin,aMax,bMin,bMax）: ", stageSpec];
    Exit[1]];
  stageSuffix = specParts[[1]];
  aRange = ToExpression /@ specParts[[{2, 3}]];
  bRange = ToExpression /@ specParts[[{4, 5}]]];
outDir = FileNameJoin[{projectRoot, "01-bubble", "tmp_results", "07_de_" <> stageSuffix}];
Print["[07de] stage=", stageSuffix, "  aRange=", aRange, "  bRange=", bRange];

(* 防误删护栏：stage 目录已存在则拒绝，显式 SYM_OVERWRITE=1 才清空重建。 *)
If[DirectoryQ[outDir] && Environment["SYM_OVERWRITE"] =!= "1",
  Print["[07de] 拒绝执行：输出目录已存在：", outDir, "（确认废弃可设 SYM_OVERWRITE=1）"];
  Exit[1]];

If[! MemberQ[$Path, packageDir], PrependTo[$Path, packageDir]];
Needs["dSIBP`"];

If[DirectoryQ[outDir], DeleteDirectory[outDir, DeleteContents -> True]];
CreateDirectory[outDir, CreateIntermediateDirectories -> True];

(* 幂次差 Δ_sym＝(Δa⁺, Δa⁻, Δb⁺, Δb⁻)＝(0,0,2,3)（步骤 1.4 落盘值，
   reduction/bubble/symbubble/envelope_delta.tsv），用于 E_DE＝C_DE⊕Δ_sym。 *)
deltaSym = {0, 0, 2, 3};


(* ::Chapter:: *)
(*主积分基读入*)

(* masters_t3.tsv：表头 jkey/flat/bname/sector/parity/sumpow/inT3box/stability，
   jkey 列即 J[...] 的 InputForm。按 flat 升序读入，保持认证时的次序。 *)
mastersPath = FileNameJoin[{projectRoot, "reduction", "bubble", "symbubble", "masters_t3.tsv"}];
If[! FileExistsQ[mastersPath],
  Print["[07de] 失败：找不到主积分表 ", mastersPath]; Exit[1]];
masterRows = Rest[Import[mastersPath, "TSV"]];
masterRows = Select[masterRows, Length[#] >= 4 && StringQ[#[[1]]] &];
masterRows = SortBy[masterRows, ToExpression[#[[2]]] &];
userExpressions = ToExpression[#[[1]]] & /@ masterRows;
masterFlats = ToExpression[#[[2]]] & /@ masterRows;
If[Length[userExpressions] =!= 14 || ! (And @@ (Head[#] === J & /@ userExpressions)),
  Print["[07de] 失败：主积分表解析异常（", Length[userExpressions], " 行）"]; Exit[1]];
userNames = "stM" <> ToString[#] & /@ Range[Length[userExpressions]];
Print["[07de] 强制主积分基：", Length[userExpressions], " 个（flat ",
  masterFlats[[1]], "..", masterFlats[[Last[masterFlats]]], "）"];


(* ::Chapter:: *)
(*case 输入：dia 宿主（顶点交换折入）*)

masslessLine[lineId_Integer, mom_] :=
  <|"id" -> lineId, "endpoints" -> {v1, v2}, "momentum" -> mom,
    "massType" -> "massless"|>;

(* 顶点折入规则（04 同款）：theta 折层由 026 包内置，本文件贡献顶点交换
   规范化（a 升序＋符号 (-1)^(n1+n2)、a1==a2 奇消零）。 *)
Get[FileNameJoin[{projectRoot, "01-bubble", "test", "singletheta_st_conv_vertex.wl"}]];
symmetryRulesValue = singlethetaStVertexRules;
Print["[07de] conv_vertex 规则载入：", Length[symmetryRulesValue], " 条（E1==E2 切片专用）"];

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
   "symmetryRules" -> symmetryRulesValue,
   "parityConstraints" -> {}
   |>;

(* 调节子点＝步骤 1 认证同点（对称 alpha、beta=0：单幂 q^-b 约定，元组与论文
   对应必需）。E1/E2/ss11 不在此代入：backend 变量承载，数值化在 ratracer 端 set。 *)
epsVal = 1/13; deltaVal = 7;
probeRules = {dim -> 3 - 2 epsVal, alpha1 -> deltaVal epsVal,
   alpha2 -> deltaVal epsVal, beta1 -> 0, beta2 -> 0};
ratracerPoint = <|"ie1" -> "3/5", "ie2" -> "3/5", "dsc3" -> "17/7"|>;
Print["[07de] regulator point: eps=", epsVal, " delta=", deltaVal,
  " -> dim=", 3 - 2 epsVal, " alpha=", deltaVal epsVal, " beta=0"];

(* 种子过滤器旋钮（与 04 同口径）。 *)
uncutQ = Environment["SYM_UNCUT"] === "1";
seedCutSpec = {10, 4, 10, 4};
seedCutEnv = Environment["SYM_SEEDCUT"];
If[StringQ[seedCutEnv] && StringLength[seedCutEnv] > 0,
  cutParts = StringTrim /@ StringSplit[seedCutEnv, ","];
  If[Length[cutParts] =!= 4,
    Print["[07de] SYM_SEEDCUT 格式错误（须 Ex1,Ex2,Ex3,Ex4；A＝Automatic）: ", seedCutEnv];
    Exit[1]];
  seedCutSpec = If[# === "A", Automatic, ToExpression[#]] & /@ cutParts];
Print["[07de] seed filters: ", If[uncutQ, "None (uncut)",
   "SeedEnvelopeCut -> " <> ToString[seedCutSpec, InputForm]]];


(* ::Chapter:: *)
(*初始化、撒点与数值线性系统*)

context = DSInit[caseInput, WriteInitializationFiles -> False,
   GenerateDerivativeMetadata -> False];
If[Lookup[context, "status", "missing"] =!= "initialized",
  Print["[07de] DSInit 失败: ", Lookup[context, "status", "missing"]]; Exit[1]];

seedData = DSSeeds[context];
allSeeds = DSAllSeeds[seedData];
If[Lookup[seedData, "status", "missing"] =!= "generated",
  Print["[07de] DSSeeds 失败: ", Lookup[seedData, "status", "missing"]]; Exit[1]];
templateCount = Length[allSeeds];
Print["[07de] 模板数: ", templateCount];

generatedIBP = If[uncutQ,
   DSGenerateIBP[allSeeds,
     {a[v1], aRange[[1]], aRange[[2]]}, {a[v2], aRange[[1]], aRange[[2]]},
     {b[1], bRange[[1]], bRange[[2]]}, {b[2], bRange[[1]], bRange[[2]]},
     SeedEnvelopeCut -> None, TotalPowerLimit -> None],
   DSGenerateIBP[allSeeds,
     {a[v1], aRange[[1]], aRange[[2]]}, {a[v2], aRange[[1]], aRange[[2]]},
     {b[1], bRange[[1]], bRange[[2]]}, {b[2], bRange[[1]], bRange[[2]]},
     SeedEnvelopeCut -> seedCutSpec]];
If[Lookup[generatedIBP, "status", "missing"] =!= "generated",
  Print["[07de] DSGenerateIBP 失败: ", Lookup[generatedIBP, "status", "missing"]];
  Exit[2]];
ClearAll[seedData, allSeeds];

linearData = DSLinear[generatedIBP, context,
   LinearSystemMode -> "numeric", CoefficientRules -> probeRules,
   KiraOrdering -> Automatic];
If[Lookup[linearData, "status", "missing"] =!= "generated",
  Print["[07de] DSLinear 失败: ", Lookup[linearData, "status", "missing"]]; Exit[2]];
completeSystemQ = TrueQ[Lookup[linearData, "completeSystemQ", False]];
Print["[07de] linear: ", Lookup[linearData, "integralCount", "?"], " integrals, ",
  Lookup[linearData, "equationCount", "?"], " equations;  completeSystemQ=",
  completeSystemQ];
If[! completeSystemQ,
  Print["[07de] 警告：系统不完整（包络内有分组撒点为空），导出不可用于 DE"]];


(* ::Section::Closed:: *)
(*认证基在场核对*)

(* 14 个 J 键必须都在撒点包络生成的积分表里，否则 DSUserMI 会静默换基。 *)
integralIdRules = Association[Lookup[linearData, "integralRules", {}]];
missingMasters = Select[userExpressions, ! KeyExistsQ[integralIdRules, #] &];
If[missingMasters =!= {},
  Print["[07de] 失败：", Length[missingMasters], " 个主积分不在积分表（包络不够？）：",
    InputForm[Take[missingMasters, UpTo[6]]]];
  Exit[2]];
Print["[07de] 14 主积分全部在积分表内"];


(* ::Chapter:: *)
(*强制主积分与求导像闭包*)

(* scalingDegrees 交包自动算（一般 loop topology 次数）；对角线的常数次数
   -2 eps (1+delta) 只对旧 7 基的齐次假设成立，新 14 基一律走包内公式。 *)
linearWithUserMI = DSUserMI[linearData, userExpressions,
   <|"names" -> userNames,
     "activeIndices" -> Range[Length[userExpressions]],
     "derivativeVariables" -> {ss11, E1, E2}|>];
If[KeyExistsQ[linearWithUserMI, "reason"],
  Print["[07de] DSUserMI 失败: ", Lookup[linearWithUserMI, "reason", "?"],
    "  missing（up to 12）: ",
    InputForm[Take[Lookup[linearWithUserMI, "missingDerivativeIntegrals", {}], UpTo[12]]]];
  Print["[07de] 求导像出包络——按 E_DE＝C_DE⊕Δ_sym 外扩一轮重跑"];
  Exit[2]];
userMIData = DSUserMI[linearWithUserMI];
Print["[07de] userMIData keys: ", Sort[Keys[userMIData]]];


(* ::Chapter:: *)
(*formal 导出*)

formalPlan = DSKiraPlan[linearWithUserMI,
   <|"stage" -> "formal",
     "activeBasis" -> Automatic,
     "numericStage" -> "postDerivative",
     "coefficientRules" -> probeRules,
     "outputDirectory" -> outDir,
     "jobOptions" -> <|"RunInitiate" -> False, "RunFirefly" -> False,
       "WriteKira2MathJob" -> False, "WriteRunScript" -> False|>|>];
formalExport = DSKiraExport[formalPlan];
If[Lookup[formalExport, "status", "missing"] =!= "ready",
  Print["[07de] DSKiraExport 失败: ", Lookup[formalExport, "status", "missing"],
    "  原因: ", Lookup[formalExport, "reason", None]];
  Exit[2]];
Print["[07de] formal export ready: ", Lookup[formalExport, "equationCount", "?"],
  " equations"];

(* backend 变量硬门禁：多一个符号变量就会让数值约化残留符号、DE 装配失败。 *)
backendVars = Lookup[formalExport, "backendCoefficientVariables", {}];
Print["[07de] backend 变量: ", backendVars];
If[Sort[backendVars] =!= Sort[{"ie1", "ie2", "dsc3"}],
  Print["[07de] 失败：backend 变量超出预期 {ie1,ie2,dsc3}：", backendVars];
  Exit[2]];
Export[FileNameJoin[{outDir, "ratracer_set.txt"}],
  StringRiffle[("set " <> # <> " " <> Lookup[ratracerPoint, #, "MISSING"]) & /@
    backendVars, " "], "Text"];


(* ::Chapter:: *)
(*辅助映射、求导像清单与 C_DE 核对*)

(* id 编码＝三个 1..99 指标（base-99，ratracer 族值上限 99 实测；0001/0101/04
   同款）。DSUserMI 移号后 userMI 占 1..14，原积分后移。 *)
digitBase = 99;
idDigits[id_Integer] := Module[{r = id - 1, d1, d2, d3},
   d1 = Mod[r, digitBase] + 1; r = Quotient[r, digitBase];
   d2 = Mod[r, digitBase] + 1; r = Quotient[r, digitBase];
   d3 = r + 1;
   {d1, d2, d3}];
idName[id_Integer] := "B[" <> StringRiffle[ToString /@ idDigits[id], ","] <> "]";
If[Lookup[linearWithUserMI, "integralCount", 0] > digitBase^3,
  Print["[07de] 失败：积分数超过三指标 base-99 编码容量。"]; Exit[2]];

(* sector 分类按 pack 形状（026 内置 theta fold 已按镜像轨道合并 subsector，
   两 pack 均 1 槽，e1/e2 分离形不再出现）。 *)
sectorOfClass[J[_, {{_, _, _}, {_, _, _}}, {}]] = "top";
sectorOfClass[J[_, {{_}, {_, _, _}}, {}]] = "e1";
sectorOfClass[J[_, {{_, _, _}, {_}}, {}]] = "e2";
sectorOfClass[J[_, {{_}, {_}}, {}]] = "subsector";
sectorOfClass[_] = "unknown";

shiftedRules = Lookup[linearWithUserMI, "integralRules", {}];
mapRows = ({ToString[Last[#]], idName[Last[#]], sectorOfClass[First[#]],
     ToString[InputForm[First[#]]]} &) /@ shiftedRules;
mapRows = SortBy[mapRows, ToExpression[First[#]] &];
Export[FileNameJoin[{outDir, "integral_map.tsv"}],
  StringRiffle[#, "\t"] & /@ mapRows, "Table"];
If[MemberQ[mapRows[[All, 3]], "unknown"],
  Print["[07de] 警告：存在未分类 pack 形状的积分，请检查 integral_map.tsv。"]];

(* userMI 成员映射：name、masterId、masterBname、masterFlat，随后逐成员
   coeff、Bname、J。 *)
activeData = Lookup[linearWithUserMI, "activeBasis", <||>];
umExprs = Lookup[activeData, "expressions", {}];
umIds = Lookup[activeData, "ids", {}];
jToId = If[AssociationQ[shiftedRules], shiftedRules, Association[shiftedRules]];
umRows = {};
Do[
  cells = {};
  Do[
    jt = First@Cases[{t}, J[___], Infinity, 1];
    c = FullSimplify[t/jt];
    id = Lookup[jToId, jt, Missing["noId"]];
    If[MissingQ[id],
      Print["[07de] FAIL member not in integral list: ", InputForm[jt]]; Exit[2]];
    cells = Join[cells, {ToString[InputForm[c]], idName[id],
      ToString[InputForm[jt]]}];
    , {t, If[Head[umExprs[[mi]]] === Plus, List @@ Expand[umExprs[[mi]]], {Expand[umExprs[[mi]]]}]}];
  umRows = Join[umRows, {Join[{userNames[[mi]], ToString[umIds[[mi]]],
     idName[umIds[[mi]]], ToString[masterFlats[[mi]]]}, cells]}];
  , {mi, Length[umIds]}];
Export[FileNameJoin[{outDir, "usermi_map.tsv"}],
  StringRiffle[#, "\t"] & /@ umRows, "Table"];

(* 求导像清单 de_targets.tsv：id、B 名、sector、J 键、isMaster（1＝该 J 键就是
   认证主积分）。求导像带的是位移后的 J id（≥15），故不能用 id 判主积分，
   必须比 J 键本身。 *)
derivInts = Lookup[activeData, "derivativeTargetIntegrals", {}];
derivIds = Lookup[activeData, "derivativeTargetIDs", {}];
masterQ[int_] := MemberQ[userExpressions, int];
nMasterHits = Count[derivInts, _?masterQ];
dtRows = Table[
   {ToString[derivIds[[i]]], idName[derivIds[[i]]], sectorOfClass[derivInts[[i]]],
     ToString[InputForm[derivInts[[i]]]],
     ToString[Boole[masterQ[derivInts[[i]]]]]},
   {i, Length[derivIds]}];
dtRows = SortBy[dtRows, ToExpression[First[#]] &];
Export[FileNameJoin[{outDir, "de_targets.tsv"}],
  StringRiffle[#, "\t"] & /@ dtRows, "Table"];
Print["[07de] 求导像 target ", Length[derivIds], " 个（其中恰为主积分 ",
  nMasterHits, " 个）；见 de_targets.tsv"];


(* ::Section::Closed:: *)
(*C_DE 最小盒与 E_DE 核对*)

(* C_DE＝「主积分∪求导像」全体指标表示成员的最小指标盒（管线步骤 2.1）；
   E_DE＝C_DE⊕Δ_sym。top 形 J[{a1,a2},{{b1,n11,n12},{b2,n21,n22}},{}] 取
   a1,a2 与 b1,b2；subsector 形 J[{n},{{bS1},{bS2}},{}] 的两 pack 单槽按 b 计。 *)
indexBox[ints_List] := Module[{av, bv},
   av = Flatten[Cases[ints, J[a_List, _, {}] :> a, {1}]];
   bv = Flatten[Cases[ints, J[_, packs_, {}] :> First /@ packs, {1}]];
   {Min[av], Max[av], Min[bv], Max[bv]}];

cDE = indexBox[Join[userExpressions, derivInts]];
eDE = {cDE[[1]] - deltaSym[[2]], cDE[[2]] + deltaSym[[1]],
   cDE[[3]] - deltaSym[[4]], cDE[[4]] + deltaSym[[3]]};
Print["[07de] C_DE＝a[", cDE[[1]], ",", cDE[[2]], "]×b[", cDE[[3]], ",", cDE[[4]],
  "]  →  E_DE＝C_DE⊕Δ_sym＝a[", eDE[[1]], ",", eDE[[2]], "]×b[", eDE[[3]], ",",
  eDE[[4]], "]"];
Print["[07de] 本段实际包络＝a[", aRange[[1]], ",", aRange[[2]], "]×b[", bRange[[1]],
  ",", bRange[[2]], "]；若与 E_DE 不同，按下一行命令重跑正式段"];
Print["[07de] 下一段命令：SYM_STAGE_SPEC=\"de,", eDE[[1]], ",", eDE[[2]], ",",
  eDE[[3]], ",", eDE[[4]], "\""];
Export[FileNameJoin[{outDir, "cde_box.tsv"}],
  {"stage\t" <> stageSuffix,
   "envelope\ta[" <> ToString[aRange[[1]]] <> "," <> ToString[aRange[[2]]] <>
    "]xb[" <> ToString[bRange[[1]]] <> "," <> ToString[bRange[[2]]] <> "]",
   "C_DE\ta[" <> ToString[cDE[[1]]] <> "," <> ToString[cDE[[2]]] <> "]xb[" <>
    ToString[cDE[[3]]] <> "," <> ToString[cDE[[4]]] <> "]",
   "deltaSym\t" <> StringRiffle[ToString /@ deltaSym, ","],
   "E_DE\ta[" <> ToString[eDE[[1]]] <> "," <> ToString[eDE[[2]]] <> "]xb[" <>
    ToString[eDE[[3]]] <> "," <> ToString[eDE[[4]]] <> "]"}, "Table"];


(* ::Chapter:: *)
(*运行摘要*)

summary = <|
   "caseName" -> "bubble2thetaTwoE",
   "kinematics" -> "diagonal: E1 == E2 slice (vertex-canon rules; reduce at ie1==ie2)",
   "basisMode" -> "formal 14-master forced basis (reduction/bubble/symbubble/masters_t3.tsv)",
   "stageSuffix" -> stageSuffix,
   "envelope" -> {aRange, bRange},
   "seedFilters" -> If[uncutQ, "None (SYM_UNCUT=1)",
     "SeedEnvelopeCut -> " <> ToString[seedCutSpec, InputForm]],
   "completeSystemQ" -> completeSystemQ,
   "templateCount" -> templateCount,
   "integralCount" -> Lookup[linearWithUserMI, "integralCount", "missing"],
   "equationCount" -> Lookup[linearWithUserMI, "equationCount", "missing"],
   "formalEquationCount" -> Lookup[formalExport, "equationCount", "missing"],
   "userMICount" -> Length[umIds],
   "masterIds" -> umIds,
   "derivativeVariables" -> {ss11, E1, E2},
   "derivativeTargetCount" -> Length[derivIds],
   "derivativeTargetsThatAreMasters" -> nMasterHits,
   "targetCount" -> Length[Lookup[activeData, "targetIntegralIDs", {}]],
   "cDEBox" -> cDE,
   "deltaSym" -> deltaSym,
   "eDEBox" -> eDE,
   "probeRules" -> probeRules,
   "ratracerPoint" -> ratracerPoint,
   "backendVariables" -> backendVars,
   "hostRules" -> "singletheta_st_conv_vertex.wl (vertex canon; 026 built-in theta fold)",
   "phaseConvention" -> "J[id] == I^phase[id] * Kira[id]; E1 == -I*ie1, E2 == -I*ie2",
   "wallSeconds" -> Round[AbsoluteTime[] - scriptStart]
   |>;
Export[FileNameJoin[{outDir, "summary.txt"}], ToString[InputForm[summary]], "Text"];
Print["[07de] 摘要: ", summary];
Print["[07de] DONE"];
Exit[If[completeSystemQ, 0, 2]]
