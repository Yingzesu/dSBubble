(* ::Package:: *)
(* 04_bubble2theta_dia_autofree_export.wl —— sym 线（E1==E2 对角折入 bubble）
   主积分认证的导出步骤（不钉基；2026-10-31 起配 05 的 target 前置族序）。

   用途：为 sym 线步骤 1「纯数值单点认证定主积分个数」准备全部输入——
   dia 宿主去掉全部 userMI/钉定/master-equations 强制，认证阶段不预设任何
   主积分；消元优先级由 05 在喂给 RR 前设置（优先族 T 装全部 target、先
   define-family，族内按指标和升序），本脚本只管导出系统本身。
   管线：DSInit -> DSSeeds/DSAllSeeds -> DSGenerateIBP(包络)
        -> DSLinear(数值探针规则) -> DSKiraPlan(preReduction)/DSKiraExport
        -> ibp.kira 转 B[id] 方程 probe.eqns + integral_map.tsv + ratracer_set。
   宿主（照旧＝singletheta_st_01_export.wl 的 ST1_VERTEX_CANON=1 模式）：
        bubble2thetaTwoE、两顶点外能 E1/E2（backend ie1/ie2）、|k|=ss11
        （backend dsc3）、masslessFull "++" 双 theta 传播子 q、q-k；
        symmetryRules = singletheta_st_conv_vertex.wl（026 起 theta 跨线折叠
        已由包内置，该文件贡献顶点交换规范化：a 升序＋符号 (-1)^(n1+n2)、
        a1==a2 奇消零）；parityConstraints {}（ST1_PARITY 宿主禁跑，红线）。
        导出系统只在 E1==E2 切片有效（认证点取 ie1==ie2）。
   探针（同一 regulator 点）：eps=1/13 -> dim=37/13，alpha1=alpha2=7/13，
        beta1=beta2=0。
   认证数值点（同一 pt1，对角）：ie1=ie2=3/5、dsc3=17/7
        （basis conventions §16 链 pt1，与 dia DE 同点）。
   包络：SYM_STAGE_SPEC="<suffix>,<aMin>,<aMax>,<bMin>,<bMax>"（负数合法）；
        缺省基准 a∈[-4,5]、b∈[-7,10]（scv 认证尺度，裁定沿用），suffix=sym。
   026 生成过滤器：SYM_SEEDCUT="Ex1,Ex2,Ex3,Ex4"（A＝Automatic）显式给
        SeedEnvelopeCut；缺省＝包默认 Automatic={N+3,4,4,4}。截断规则见包源码
        GenerateIBP.wl:716（C₊≥C₋ 时 T≤Ex1 且 C₋≤Ex2；C₋>C₊ 时 T≤Ex3 且
        C₊≤Ex4），故 **Ex1/Ex3 是关系量的真旋钮、Ex2/Ex4 实测惰性**（4≡6≡8≡10
        四项数字逐字相同）。用户 2026-10-31 裁定：Ex2/Ex4 取 4，Ex1/Ex3 不取 14
        （跑不动）；做过滤器饱和对照时把 Ex1/Ex3 显式抬到 10。SYM_UNCUT=1 时
        两者全关。TotalPowerLimit 不设覆盖。实际取值落 summary 的 seedFilters。
   覆盖保护：stage 目录已存在时报错退出，须 SYM_OVERWRITE=1 才允许覆盖。
   输出：01-bubble/tmp_results/01_numeric_<suffix>/（probe.eqns、integral_map.tsv、
   ratracer_set.txt、summary.txt）。消费方＝05_bubble2theta_dia_boxcert.py。
   退出码：0 成功；1 初始化失败；2 生成/导出失败。UTF-8（经 run_04_autofree.wl
   ASCII runner 调用）。 *)


(* ::Chapter:: *)
(*路径配置与包加载*)

(* 任务根＝本脚本上溯 4 级（01-bubble/code/sym/）；接统一路径配置。 *)
Get[FileNameJoin[{DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]], "common", "paths.wl"}]];
projectRoot = P["PROJECT_ROOT"];
packageDir  = P["PACKAGE_DIR"];
(* 大系统内存纪律：不保留 In/Out 历史（geew4 先例）。 *)
$HistoryLength = 0;
scriptStart = AbsoluteTime[];

stageSpec = Environment["SYM_STAGE_SPEC"];
stageSuffix = "sym"; aRange = {-4, 5}; bRange = {-7, 10};
If[StringQ[stageSpec] && StringLength[stageSpec] > 0,
  specParts = StringSplit[stageSpec, ","];
  If[Length[specParts] =!= 5,
    Print["[04] SYM_STAGE_SPEC 格式错误（须 suffix,aMin,aMax,bMin,bMax）: ", stageSpec];
    Exit[1]];
  stageSuffix = specParts[[1]];
  aRange = ToExpression /@ specParts[[{2, 3}]];
  bRange = ToExpression /@ specParts[[{4, 5}]]];
outDir = FileNameJoin[{projectRoot, "01-bubble", "tmp_results", "01_numeric_" <> stageSuffix}];
kiraExportDir = FileNameJoin[{outDir, "kira_export"}];
Print["[04] stage=", stageSuffix, "  aRange=", aRange, "  bRange=", bRange];

(* 红线：ST1_PARITY 宿主（ee/oo）在 026 包下禁跑（折层跨宇称块）。 *)
If[MemberQ[{"ee", "oo"}, Environment["ST1_PARITY"]],
  Print["[04] refuse: ST1_PARITY 宿主禁跑（026 裁定红线）"]; Exit[1]];

(* 防误删护栏：stage 目录已存在则拒绝，显式 SYM_OVERWRITE=1 才清空重建。 *)
If[DirectoryQ[outDir] && Environment["SYM_OVERWRITE"] =!= "1",
  Print["[04] 拒绝执行：输出目录已存在：", outDir, "（确认废弃可设 SYM_OVERWRITE=1）"];
  Exit[1]
  ];

If[! MemberQ[$Path, packageDir], PrependTo[$Path, packageDir]];
Needs["dSIBP`"];

If[DirectoryQ[outDir], DeleteDirectory[outDir, DeleteContents -> True]];
CreateDirectory[kiraExportDir, CreateIntermediateDirectories -> True];


(* ::Chapter:: *)
(*case 输入：dia 宿主（顶点折入规则）*)

masslessLine[lineId_Integer, mom_] :=
  <|"id" -> lineId, "endpoints" -> {v1, v2}, "momentum" -> mom,
    "massType" -> "massless"|>;

(* 顶点折入规则（含休眠 idempotent theta 折层分支；026 头注见该文件）。 *)
Get[FileNameJoin[{projectRoot, "01-bubble", "test", "singletheta_st_conv_vertex.wl"}]];
symmetryRulesValue = singlethetaStVertexRules;
Print["[04] conv_vertex 规则载入：", Length[symmetryRulesValue], " 条（E1==E2 切片专用）"];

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


(* ::Chapter:: *)
(*初始化与种子模板*)

context = DSInit[caseInput, WriteInitializationFiles -> False,
   GenerateDerivativeMetadata -> False];
If[Lookup[context, "status", "missing"] =!= "initialized",
  Print["[04] DSInit 失败: ", Lookup[context, "status", "missing"]]; Exit[1]];

seedData = DSSeeds[context];
allSeeds = DSAllSeeds[seedData];
If[Lookup[seedData, "status", "missing"] =!= "generated",
  Print["[04] DSSeeds 失败: ", Lookup[seedData, "status", "missing"]]; Exit[1]];
templateCount = Length[allSeeds];
Print["[04] 模板数: ", templateCount];


(* ::Chapter:: *)
(*撒点与数值线性系统*)

(* SYM_UNCUT=1：显式关掉 026 生成过滤器（SeedEnvelopeCut/TotalPowerLimit -> None，
   README 口径"复现未裁关系系统"）。历史动机（2026-10-30，旧纪元）：当时 sym 基准
   有一批接触扇区低幂 target 既约化不掉、又不成列，被旧驱动误判为"闭包破坏"，
   首查方向＝过滤器裁掉接触扇区种子，故加此旋钮。**该动机已作废**：四态判据补上
   ③证零后，新纪元（target 前置族序）这批 target 全部判为被系统证零——基准 36 个，
   全在接触扇区（b=0 或 bS=0），破坏恒 0；同一批 J 键在 gen 线是留剩主积分，故这些
   零来自 E1==E2 对角切片的额外关系。旋钮保留，用于过滤器饱和对照。 *)
uncutQ = Environment["SYM_UNCUT"] === "1";
(* SYM_SEEDCUT="Ex1,Ex2,Ex3,Ex4"（A＝Automatic）：显式给 SeedEnvelopeCut 四元。
   截断规则（包源码 GenerateIBP.wl:716）：C_+>=C_- 时要求 T<=Ex1 且 C_-<=Ex2；
   C_->C_+ 时要求 T<=Ex3 且 C_+<=Ex4。包默认 Automatic={N+3,4,4,4} 把 Ex2/Ex4
   卡在 4，实测使 +方向外扩饱和（symjp1 probe.eqns 与 syma7 逐字节相同）——
   认证阶梯外扩时须显式放大，否则"表观主积分换血"只是截断伪影。 *)
seedCutSpec = Automatic;
seedCutEnv = Environment["SYM_SEEDCUT"];
If[StringQ[seedCutEnv] && StringLength[seedCutEnv] > 0,
  cutParts = StringTrim /@ StringSplit[seedCutEnv, ","];
  If[Length[cutParts] =!= 4,
    Print["[04] SYM_SEEDCUT 格式错误（须 Ex1,Ex2,Ex3,Ex4；A＝Automatic）: ", seedCutEnv];
    Exit[1]];
  seedCutSpec = If[# === "A", Automatic, ToExpression[#]] & /@ cutParts;
  If[! (And @@ ((IntegerQ[#] || # === Automatic) & /@ seedCutSpec)),
    Print["[04] SYM_SEEDCUT 解析失败: ", seedCutEnv]; Exit[1]];
];
targetEnvelope = {
   {a[v1], aRange[[1]], aRange[[2]]}, {a[v2], aRange[[1]], aRange[[2]]},
   {b[1], bRange[[1]], bRange[[2]]}, {b[2], bRange[[1]], bRange[[2]]}
   };
generatedIBP = If[uncutQ,
   DSGenerateIBP[allSeeds, Sequence @@ targetEnvelope,
     SeedEnvelopeCut -> None, TotalPowerLimit -> None],
   DSGenerateIBP[allSeeds, Sequence @@ targetEnvelope,
     SeedEnvelopeCut -> seedCutSpec]];
If[Lookup[generatedIBP, "status", "missing"] =!= "generated",
  Print["[04] DSGenerateIBP 失败: ", Lookup[generatedIBP, "status", "missing"]];
  Exit[2]];
Print["[04] seed filters: ", If[uncutQ, "None (uncut)",
   "SeedEnvelopeCut -> " <> ToString[seedCutSpec, InputForm]]];
ClearAll[seedData, allSeeds];

epsVal = 1/13; deltaVal = 7;
dimVal = 3 - 2 epsVal;
probeRules = {dim -> dimVal, alpha1 -> deltaVal epsVal, alpha2 -> deltaVal epsVal,
   beta1 -> 0, beta2 -> 0};
Print["[04] regulator point: eps=", epsVal, " delta=", deltaVal,
  " -> dim=", dimVal, " alpha=", deltaVal epsVal, " beta=0"];

linearData = DSLinear[generatedIBP, context,
   LinearSystemMode -> "numeric", CoefficientRules -> probeRules,
   KiraOrdering -> Automatic];
If[Lookup[linearData, "status", "missing"] =!= "generated",
  Print["[04] DSLinear 失败: ", Lookup[linearData, "status", "missing"]]; Exit[2]];
Print["[04] linear: ", Lookup[linearData, "integralCount", "?"], " integrals, ",
  Lookup[linearData, "equationCount", "?"], " equations"];

completeSystemQ = TrueQ[Lookup[linearData, "completeSystemQ", False]];
If[! completeSystemQ,
  Print["[04] 警告：系统不完整（包络内有分组撒点为空），结果不可用于定主积分"]];


(* ::Chapter:: *)
(*Kira 导出与 ratracer 格式转换*)

plan = DSKiraPlan[linearData, <|
    "stage" -> "preReduction",
    "candidateIntegrals" -> Lookup[linearData, "integralList", {}],
    "outputDirectory" -> kiraExportDir,
    "jobOptions" -> <|"RunInitiate" -> False, "RunFirefly" -> False,
      "WriteKira2MathJob" -> False, "WriteRunScript" -> False|>
    |>];
export = DSKiraExport[plan];
If[Lookup[export, "status", "missing"] =!= "ready",
  Print["[04] DSKiraExport 失败: ", Lookup[export, "status", "missing"],
    "  原因: ", Lookup[export, "reason", None]];
  Exit[2]
  ];

(* ibp.kira 每行形如 301*(-7/13)。整数 ID 编码为三个 1..99 指标（base-99，
   ratracer 族值上限 99 实测；0001/0101 同款）。 *)
digitBase = 99;
idDigits[id_Integer] := Module[{r = id - 1, d1, d2, d3},
   d1 = Mod[r, digitBase] + 1; r = Quotient[r, digitBase];
   d2 = Mod[r, digitBase] + 1; r = Quotient[r, digitBase];
   d3 = r + 1;
   {d1, d2, d3}];
idName[id_Integer] := "B[" <> StringRiffle[ToString /@ idDigits[id], ","] <> "]";
If[Lookup[linearData, "integralCount", 0] > digitBase^3,
  Print["[04] 失败：积分数超过三指标 base-99 编码容量。"];
  Exit[2]
  ];

toEqnLine[line_String] := Module[
   {m = StringCases[line, RegularExpression["^([0-9]+)\\*\\((.*)\\)$"] :> {"$1", "$2"}]},
   If[m === {}, line,
    idName[ToExpression[m[[1, 1]]]] <> "*(" <> m[[1, 2]] <> ")"]
   ];
ibpText = Import[FileNameJoin[{kiraExportDir, "userSystem", "ibp.kira"}], "Text"];
eqnsText = StringRiffle[toEqnLine /@ StringSplit[ibpText, "\n"], "\n"];
Export[FileNameJoin[{outDir, "probe.eqns"}], eqnsText, "Text"];

(* backend 变量核对：E1/E2 谱系应恰 ie1/ie2/dsc3，set 值＝认证点 pt1（对角）。 *)
varMap = Lookup[export, "coefficientVariableMap", {}];
backendVars = Lookup[export, "backendCoefficientVariables", {}];
Print["[04] backend 变量: ", backendVars, "  映射: ",
  StringRiffle[(ToString[Lookup[#, "original", "?"]] <> "->" <> Lookup[#, "backend", "?"]) & /@ varMap, ", "]];
ratracerSetRules = <|"ie1" -> "3/5", "ie2" -> "3/5", "dsc3" -> "17/7"|>;
setLines = ("set " <> # <> " " <> Lookup[ratracerSetRules, #, "MISSING"]) & /@ backendVars;
If[MemberQ[setLines, _?(StringContainsQ[#, "MISSING"] &)],
  Print["[04] 失败：backend 变量超出预期 {ie1,ie2,dsc3}，需补 set 值：", backendVars];
  Exit[2]
  ];
Export[FileNameJoin[{outDir, "ratracer_set.txt"}], StringRiffle[setLines, " "], "Text"];


(* ::Chapter:: *)
(*id 与 J 指标表示映射*)

(* sector 分类按 pack 形状：{{_,_,_},{_,_,_}}=top；{{_},{_,_,_}}=e1；{{_,_,_},{_}}=e2；
   {{_},{_}}=subsector（026 内置 theta fold 已按镜像轨道合并接触扇区，两 pack 均 1 槽、
   每轨道只留一个代表元，故 e1/e2 分离形不再出现）。 *)
sectorOfClass[J[_, {{_, _, _}, {_, _, _}}, {}]] = "top";
sectorOfClass[J[_, {{_}, {_, _, _}}, {}]] = "e1";
sectorOfClass[J[_, {{_, _, _}, {_}}, {}]] = "e2";
sectorOfClass[J[_, {{_}, {_}}, {}]] = "subsector";
sectorOfClass[_] = "unknown";

mapRows = ({
     ToString[Last[#]],
     idName[Last[#]],
     sectorOfClass[First[#]],
     ToString[InputForm[First[#]]]
     } &) /@ Lookup[linearData, "integralRules", {}];
mapRows = SortBy[mapRows, ToExpression[First[#]] &];
Export[FileNameJoin[{outDir, "integral_map.tsv"}], StringRiffle[#, "\t"] & /@ mapRows, "Table"];
If[MemberQ[mapRows[[All, 2]], "unknown"],
  Print["[04] 警告：存在未分类 pack 形状的积分，请检查 integral_map.tsv。"]
  ];


(* ::Chapter:: *)
(*运行摘要与关键量留存*)

summary = <|
   "caseName" -> "bubble2thetaTwoE",
   "kinematics" -> "diagonal: E1 == E2 slice (vertex-canon rules; reduce at ie1==ie2)",
   "basisMode" -> "AUTOFREE (no userMI / no pins / no master-equations)",
   "stageSuffix" -> stageSuffix,
   "completeSystemQ" -> completeSystemQ,
   "templateCount" -> templateCount,
   "integralCount" -> Lookup[linearData, "integralCount", "missing"],
   "equationCount" -> Lookup[linearData, "equationCount", "missing"],
   "exportedEquationCount" -> Lookup[export, "equationCount", "missing"],
   "kiraBlockCount" -> Lookup[export, "kiraBlockCount", "missing"],
   "gaussianPhaseGauge" -> Lookup[Lookup[export, "gaussianPhaseGauge", <||>], "status", "missing"],
   "backendVariables" -> backendVars,
   "probeParamRules" -> probeRules,
   "ratracerSetCommands" -> setLines,
   "ratracerPoint" -> <|"ie1" -> "3/5", "ie2" -> "3/5", "dsc3" -> "17/7"|>,
   "envelope" -> {aRange, bRange},
   "hostRules" -> "singletheta_st_conv_vertex.wl (vertex canon; 026 built-in theta fold)",
   "seedFilters" -> If[uncutQ, "None (SYM_UNCUT=1)",
     "SeedEnvelopeCut -> " <> ToString[seedCutSpec, InputForm] <>
       If[StringQ[seedCutEnv] && StringLength[seedCutEnv] > 0,
         " (SYM_SEEDCUT=" <> seedCutEnv <> ")", " (package default Automatic)"] <>
       "; TotalPowerLimit -> default"],
   "parityMode" -> "none",
   "phaseConvention" -> "J[id] == I^phase[id] * Kira[id]; E1 == -I*ie1, E2 == -I*ie2",
   "wallSeconds" -> Round[AbsoluteTime[] - scriptStart]
   |>;
Export[FileNameJoin[{outDir, "summary.txt"}], ToString[InputForm[summary]], "Text"];
Print["[04] 摘要: ", summary];
Print["[04] DONE"];
Exit[If[completeSystemQ, 0, 2]]
