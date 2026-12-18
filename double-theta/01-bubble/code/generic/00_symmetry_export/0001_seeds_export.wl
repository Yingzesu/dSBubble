(* ::Package:: *)
(* 0001_seeds_export.wl —— 双 theta 无质量 bubble：dSIBP 种子生成、
   数值探针线性系统构造与 ratracer 方程导出。
   用途：为本族第一步「纯数值约化定主积分个数」准备全部输入。
   管线：DSInit -> DSSeeds/DSAllSeeds/DSMetaSeedRange -> DSGenerateIBP(参考包络)
        -> DSLinear(数值探针规则) -> DSKiraPlan(preReduction)/DSKiraExport
        -> ibp.kira 转 B[id] 方程 + id<->J 映射 + ratracer 数值点 set 文件。
   约定：两条 massless full 传播子（同分支 "+"，双 theta），外腿能量由 B2T_EGEN 选谱系：
        缺省对角线 E1=E2=P0（交叉验证会话谱系）；B2T_EGEN=1 为 general 谱系——
        两顶点外能取独立标量 P1、P2（M1-GE 主线，无对称），
        圈动量 q、外动量 k（sp[k,k]->ss11^2）；宇称块由 B2T_PARITY 选
        （ee 缺省 /oo /none，奇偶分工：构造全奇偶、约化与 CDE 选单一宇称块）；
dim/alpha/beta 固定为探针有理数，P/ss11 留符号由 backend 变量承载
        （P0 -> -I*ip0 或 P1 -> -I*ip1、P2 -> -I*ip2；ss11 -> dsc2），
        数值代入在 ratracer 内完成。
   退出码：0 成速；1 初始化失败；2 生成/导出失败。 *)


(* ::Chapter:: *)
(*路径配置与包加载*)

(* 任务根＝本脚本上溯 4 级（01-bubble/code/generic/00_symmetry_export/）；接统一路径配置。 *)
Get[FileNameJoin[{DirectoryName[DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]]], "common", "paths.wl"}]];
projectRoot = P["PROJECT_ROOT"];
packageDir  = P["PACKAGE_DIR"];
scriptStart = AbsoluteTime[];

(* 环境变量覆盖（wolframscript 的命令行参数会被 -- 与负号吞掉，故走 env）：
   B2T_STAGE_SPEC = "<suffix>,<aMin>,<aMax>,<bMin>,<bMax>"（逗号分隔，负数合法）；
   例：B2T_STAGE_SPEC="wide,-2,5,-5,7"。缺省用参考包络，输出目录无后缀。
   B2T_SEEDCUT = "<Ex1>,<Ex2>,<Ex3>,<Ex4>"（A＝Automatic）＝DSGenerateIBP 的
   SeedEnvelopeCut；B2T_UNCUT=1 则关掉过滤器（SeedEnvelopeCut/TotalPowerLimit -> None）。
   缺省吃包默认 Automatic＝{slotCount+3,4,4,4}。 *)
stageSpec = Environment["B2T_STAGE_SPEC"];
stageSuffix = ""; aRange = {-1, 4}; bRange = {-4, 6};
If[StringQ[stageSpec] && StringLength[stageSpec] > 0,
  specParts = StringSplit[stageSpec, ","];
  If[Length[specParts] =!= 5, Print["[01] B2T_STAGE_SPEC 格式错误: ", stageSpec]; Exit[1]];
  stageSuffix = specParts[[1]];
  aRange = ToExpression /@ specParts[[{2, 3}]];
  bRange = ToExpression /@ specParts[[{4, 5}]];
  ];
stageDirName = If[stageSuffix === "", "01_numeric", "01_numeric_" <> stageSuffix];
outDir = FileNameJoin[{projectRoot, "bubble", "tmp_results", stageDirName}];
kiraExportDir = FileNameJoin[{outDir, "kira_export"}];
(* 宇称模式：B2T_PARITY=ee（缺省 even-even）/oo（odd-odd）/none（关闭，诊断用——
   官方 mixed 示例即无此约束；怀疑 even-even 约束使 θ-contact 生成的关系被裁掉，
   导致主积分追逐包络边）。oo 为奇偶分工选定的第二正式子系统（构造全奇偶记录，
   约化与 CDE 选定单一宇称块执行； transported 后 e 扇区 bS 约束自动补宇称：
   ee=>bS 奇、oo=>bS 偶，整线约束同为补宇称）。 *)
parityMode = Environment["B2T_PARITY"];
If[! StringQ[parityMode], parityMode = ""];
If[parityMode === "", parityMode = "ee"];
If[! MemberQ[{"ee", "oo", "none"}, parityMode],
  Print["[01] B2T_PARITY 只支持 ee/oo/none，当前: ", parityMode]; Exit[1]];
parityRemainder = If[parityMode === "oo", 1, 0];

(* 防误删护栏：stage 目录已存在则拒绝执行（02/03 的结果也在其中），
   显式设 B2T_OVERWRITE=1 才允许清空重建，避免缺省包络误跑覆盖其它 stage。 *)
If[DirectoryQ[outDir] && Environment["B2T_OVERWRITE"] =!= "1",
  Print["[01] 拒绝执行：输出目录已存在：", outDir, "（确认废弃可设 B2T_OVERWRITE=1）"];
  Exit[1]
  ];

If[! MemberQ[$Path, packageDir], PrependTo[$Path, packageDir]];
Needs["dSIBP`"];

If[DirectoryQ[outDir], DeleteDirectory[outDir, DeleteContents -> True]];
CreateDirectory[kiraExportDir, CreateIntermediateDirectories -> True];


(* ::Chapter:: *)
(* case 输入：双 theta 无质量 bubble；B2T_CASE=mm 为 massive 控制组（ex04 复现）。
   控制组用于定位主积分追逐包络边的病因：massive-massive 同包络封闭出 19 主积分
   （ex04 实测），若经本管线复现仍追逐则管线设置有缺；若封闭则 double-massless 结构性不同。
   B2T_ZP：mm 控制组的零点写法——physical（a0=2nu+reg, b0=-2nu，ex04 风格）
   或 symbolic（alpha/beta 泛型，与 massless 主线一致）。
   B2T_BRANCH：顶点分支 "+"（缺省）或 "-"（ex04 复现用，双顶点同支）。
   B2T_SYM=ex04：加载 ref 的 ex04 family_conventions.wl（parity-zero->0、
   R2->R1、top 顶点/线交换 canonical 化）作为 symmetryRules；此模式下
   parityConstraints 置空（奇偶裁剪已含于 symmetryRules 内），探针规则也换成
   ex04 的精确取值（dim=37/11, nu=7/13, etaNu=23/17, reg=0）。
   B2T_SYM=linesym：加载 bubble2theta_line_sym.wl（线交换 canonical 化：
   top 两 pack b 排序＋接触扇区 b 排序，a 不动，sigma=+1），强制对称幂次
   零点探针 alpha1=alpha2=7/13、beta1=beta2=0（成立条件，用户裁定
   2026-10-28；值层认证 2058/2058 见该文件头），与 SYMPROBE/BSWAP/EPROBE/
   PSWAP 互斥。parity 约束照常由 B2T_PARITY 决定。
   *)
caseMode = Environment["B2T_CASE"];
If[! StringQ[caseMode], caseMode = ""];
zpMode = Environment["B2T_ZP"];
If[! StringQ[zpMode], zpMode = ""];
If[caseMode =!= "" && caseMode =!= "mm",
  Print["[01] B2T_CASE 只支持 mm，当前: ", caseMode]; Exit[1]];
If[caseMode === "mm" && zpMode =!= "physical" && zpMode =!= "symbolic",
  Print["[01] mm 控制组必须设 B2T_ZP=physical|symbolic"]; Exit[1]];
branchMode = Environment["B2T_BRANCH"];
If[! StringQ[branchMode] || branchMode === "", branchMode = "+"];
If[branchMode =!= "+" && branchMode =!= "-",
  Print["[01] B2T_BRANCH 只支持 + 或 -，当前: ", branchMode]; Exit[1]];
symMode = Environment["B2T_SYM"];
If[! StringQ[symMode], symMode = ""];
If[symMode =!= "" && ! MemberQ[{"ex04", "linesym"}, symMode],
  Print["[01] B2T_SYM 只支持 ex04/linesym，当前: ", symMode]; Exit[1]];
(* B2T_EPROBE=1：仅 beta 对称探针、不加载规则——goo 验证 stage 专用
   （在带规则的 goos 生成前，先在同一探针的无规则系统上数值验证
   e1<->e2 恒等式，含 top 负对照；验证脚本 check_esym_identity）。 *)
eProbeQ = Environment["B2T_EPROBE"] === "1";
If[eProbeQ && (symMode =!= "" || caseMode === "mm"),
  Print["[01] B2T_EPROBE 只用于 massless 主线无 symMode 配置"]; Exit[1]];
(* B2T_EGEN=1：general 双外能谱系（M1-GE 主线）——两顶点外能取独立标量 P1、P2，
   backend 变量 ip1/ip2/dsc2；缺省对角线 P0（E1=E2，ip0/dsc2）。
   general 谱系必须配 generic 非对称探针（alpha/beta 四值互异），不得开
   B2T_SYMPROBE。 *)
eGenQ = Environment["B2T_EGEN"] === "1";

massiveLineSpec[lineId_Integer, mom_] :=
  <|"id" -> lineId, "endpoints" -> {v1, v2}, "momentum" -> mom,
    "massType" -> "massive", "nu" -> nu|>;
masslessLineSpec[lineId_Integer, mom_] :=
  <|"id" -> lineId, "endpoints" -> {v1, v2}, "momentum" -> mom,
    "massType" -> "massless"|>;

(* 两顶点同分支 full 传播子（含 theta）；分支由 B2T_BRANCH 选定（缺省 "+"）。
   B2T_SYM=ex04：加载 reference 对称规则做精确复现（直接作用于 J 指标，
   massive 线无商表示问题），此模式下 parityConstraints 置空。 *)
symmetryRulesValue = {};
If[symMode === "ex04",
  Get[FileNameJoin[{projectRoot, "ref", "dSIBP-docs", "Examples",
     "04_pure_massive_bubble_closed_loop", "family_conventions.wl"}]];
  symmetryRulesValue = exampleSymmetryRules0];
If[symMode === "linesym",
  Get[P["RULE_LINE_SYM"]];
  symmetryRulesValue = bubble2thetaLineSymRules];

caseInput = <|
   "name" -> If[caseMode === "mm", "bubbleMassiveControl", "bubble2thetaMassless"],
   "vertices" -> {
     <|"id" -> v1, "vertexType" -> branchMode,
       "externalLegEnergy" -> If[eGenQ, P1, P0]|>,
     <|"id" -> v2, "vertexType" -> branchMode,
       "externalLegEnergy" -> If[eGenQ, P2, P0]|>
     },
   "lines" -> If[caseMode === "mm",
     {massiveLineSpec[1, q], massiveLineSpec[2, q - k]},
     {masslessLineSpec[1, q], masslessLineSpec[2, q - k]}],
   "loopMomenta" -> {q},
   "loopExternalMomenta" -> {k},
   "independentExternalMomenta" -> {},
   "ibpMode" -> "full",
   "ispData" -> {},
   "zeroPointRules" -> If[caseMode === "mm" && zpMode === "physical",
     {a0[v1] -> 2 nu + analyticRegulator, a0[v2] -> 2 nu + analyticRegulator,
      b0[1] -> -2 nu, b0[2] -> -2 nu},
     {a0[v1] -> alpha1, a0[v2] -> alpha2, b0[1] -> beta1, b0[2] -> beta2}],
   "symmetryRules" -> symmetryRulesValue,
   (* 宇称约束可关：B2T_PARITY=none 时不限制（诊断用——官方 mixed 示例即无此约束；
      怀疑 even-even 约束使 θ-contact 生成的关系被裁掉，导致主积分追逐包络边）。
      ex04 复现模式下置空：奇偶裁剪由 symmetryRules 承担（与 ex04 输入一致）。 *)
   "parityConstraints" -> If[symMode === "ex04" || parityMode === "none", {},
     {b[1] + n[1, 1] + n[1, 2] -> parityRemainder,
      b[2] + n[2, 1] + n[2, 2] -> parityRemainder}]
   |>;

(* 数值探针规则：dim 与零点平移固定为中等大小有理数（避开 0,±1,±1/2 与字母退化）；
   P0/ss11 不在此代入（backend 变量承载，ratracer 端 set）。
   mm 控制组补 nu 与 analyticRegulator；ex04 复现模式整组换成 ex04 的精确探针。
   B2T_SYMPROBE=1：对称探针（alpha1=alpha2、beta1=beta2）——顶点交换对称
   （a 排序、态恒等式、top 消零）在 alpha1≠alpha2 时被探针破坏，线交换在
   beta1≠beta2 时被破坏；凡含交换类 symmetryRules 的 stage 必须用对称探针
   （check_09 镜像诊断 2026-10-24 实测：不对称探针下 J[{1,0}] 与 J[{0,1}]
   无常数比例关系，Σn 奇消零在 b 偶时不成立）。 *)
symProbeQ = Environment["B2T_SYMPROBE"] === "1";
(* B2T_BSWAP=1：beta1 与 beta2 互换（alpha 不动）——线交换 q->k-q 的跨 stage
   检验专用（check_09_lswap_cross.py）：若线交换为真恒等式，则
   J_A[X] = J_B[swap(X)]（A=原探针，B=beta 互换探针），两系统 master 集
   经 swap 重合、约化向量逐分量相等。 *)
bSwapQ = Environment["B2T_BSWAP"] === "1";
If[eProbeQ && (symProbeQ || bSwapQ),
  Print["[01] B2T_EPROBE 与 B2T_SYMPROBE/B2T_BSWAP 互斥（均自带/冲突探针）"];
  Exit[1]];
probeParamRules = {dim -> 37/13, alpha1 -> 7/13, alpha2 -> 11/17, beta1 -> 5/19, beta2 -> 9/23};
If[bSwapQ,
  probeParamRules = {dim -> 37/13, alpha1 -> 7/13, alpha2 -> 11/17, beta1 -> 9/23, beta2 -> 5/19}];
If[symProbeQ,
  probeParamRules = {dim -> 37/13, alpha1 -> 7/13, alpha2 -> 7/13, beta1 -> 5/19, beta2 -> 5/19}];
(* EPROBE 探针：仅 beta 对称（beta1=beta2=5/19），alpha1!=alpha2 保持顶点真区分
   （alpha1=alpha2 是消元退化轨迹，见 numeric-stage-findings symprobe 节）。 *)
If[eProbeQ,
  probeParamRules = {dim -> 37/13, alpha1 -> 7/13, alpha2 -> 11/17, beta1 -> 5/19, beta2 -> 5/19}];
(* linesym 探针：对称幂次零点（alpha1=alpha2、beta1=beta2=0）——线交换规则
   的成立条件，整组覆盖（用户裁定 2026-10-28）。 *)
If[symMode === "linesym",
  If[symProbeQ || bSwapQ || eProbeQ,
    Print["[01] B2T_SYM=linesym 自带对称零点探针，与 B2T_SYMPROBE/B2T_BSWAP/B2T_EPROBE/B2T_PSWAP 互斥"];
    Exit[1]];
  probeParamRules = {dim -> 37/13, alpha1 -> 7/13, alpha2 -> 7/13, beta1 -> 0, beta2 -> 0}];
If[caseMode === "mm",
  If[symMode === "ex04",
    probeParamRules = {dim -> 37/11, nu -> 7/13, etaNu -> 23/17, analyticRegulator -> 0},
    probeParamRules = Join[probeParamRules, {nu -> 7/13, analyticRegulator -> 0}]]];

(* ratracer 端数值点（对角线）：ip0 = i*P0 = 23/9，dsc2 = ss11 = 17/7；
   x = dsc2/ip0 = 153/161 避开字母 x=0,±1。
   general 谱系：ip1 = i*P1 = 23/9，ip2 = i*P2 = 29/11，ss11 的 backend 名为 dsc3
   （backend 槽位随运动学标量数编号：{ip1, ip2, dsc3}，2026-10-25 gee 首跑实测），
   取值 17/7。三值互异且两两比值/和差避开 0,±1（dsc3-ip1=-62/63、dsc3-ip2=128/77、
   ip1+ip2-dsc3=1635/693 等均非退化），字母 dsc3±ip1、dsc3±ip2、ip1、ip2、dsc3
   在该点全部非零非重合。 *)
(* B2T_PSWAP=1：ip1 与 ip2 互换（23/9 <-> 29/11）——与 B2T_BSWAP（beta 互换）
   组合成"完整线交换"跨 stage 对照：假设 general 运动学下 e1<->e2 交换实为
   (beta1,beta2,P1,P2)->(beta2,beta1,P2,P1) 的重标号（对角线 P1=P2 不可见）。
   判读：geebswap（仅 beta 换）fail 而 geebpswap（beta+P 同换）pass =>
   交换需 beta+P 同换，general 固定 P1!=P2 下无族内 exchange symmetryRule。
   仅 EGEN 有意义（对角线 ip0 无第二能量可换）。 *)
pSwapQ = Environment["B2T_PSWAP"] === "1";
If[pSwapQ && (! eGenQ || symMode === "linesym"),
  Print["[01] B2T_PSWAP 仅在 B2T_EGEN=1 且非 linesym 下有意义"]; Exit[1]];
ratracerSetRules = If[eGenQ,
   If[pSwapQ, <|"ip1" -> "29/11", "ip2" -> "23/9", "dsc3" -> "17/7"|>,
    <|"ip1" -> "23/9", "ip2" -> "29/11", "dsc3" -> "17/7"|>],
   <|"ip0" -> "23/9", "dsc2" -> "17/7"|>];

(* 参考包络（与 massive bubble reference 相同的 a/b 目标范围；bS 自动继承）。 *)
targetEnvelope = {
   {a[v1], aRange[[1]], aRange[[2]]}, {a[v2], aRange[[1]], aRange[[2]]},
   {b[1], bRange[[1]], bRange[[2]]}, {b[2], bRange[[1]], bRange[[2]]}
   };
seedIndexDeclarations = {a[v1], a[v2], b[1], b[2], bS[1], bS[2]};

(* 种子过滤器旋钮（与 sym 线 04 的 SYM_SEEDCUT/SYM_UNCUT 同口径）。
   截断规则（包源码 GenerateIBP.wl:716）：C_+>=C_- 时要求 T<=Ex1 且 C_-<=Ex2；
   C_->C_+ 时要求 T<=Ex3 且 C_+<=Ex4。包默认 Automatic={slotCount+3,4,4,4} 把
   Ex1/Ex3 卡在 slotCount+3，实测会砍掉近一半关系——关系少了留剩就多，故认证
   阶梯须显式放大 Ex1/Ex3 做饱和对照，否则"表观主积分"可能只是截断伪影。
   Ex2/Ex4 实测惰性（4 与 6 逐字节相同），一般取 4。 *)
uncutQ = Environment["B2T_UNCUT"] === "1";
seedCutSpec = Automatic;
seedCutEnv = Environment["B2T_SEEDCUT"];
If[StringQ[seedCutEnv] && StringLength[seedCutEnv] > 0,
  cutParts = StringTrim /@ StringSplit[seedCutEnv, ","];
  If[Length[cutParts] =!= 4,
    Print["[01] B2T_SEEDCUT 格式错误（须 Ex1,Ex2,Ex3,Ex4；A＝Automatic）: ", seedCutEnv];
    Exit[1]];
  seedCutSpec = If[# === "A", Automatic, ToExpression[#]] & /@ cutParts;
  If[! (And @@ ((IntegerQ[#] || # === Automatic) & /@ seedCutSpec)),
    Print["[01] B2T_SEEDCUT 解析失败: ", seedCutEnv]; Exit[1]];
];


(* ::Chapter:: *)
(*初始化与种子模板*)

context = DSInit[caseInput, WriteInitializationFiles -> False, GenerateDerivativeMetadata -> False];
If[Lookup[context, "status", "missing"] =!= "initialized",
  Print["[01] DSInit 失败: ", Lookup[context, "status", "missing"]];
  Exit[1]
  ];

seedData = DSSeeds[context];
allSeeds = DSAllSeeds[seedData];
seedGroups = DSSeedGroups[seedData];
seedRangeMetadata = DSMetaSeedRange[seedGroups, seedIndexDeclarations];
If[Lookup[seedData, "status", "missing"] =!= "generated",
  Print["[01] DSSeeds 失败: ", Lookup[seedData, "status", "missing"]];
  Exit[1]
  ];
Print["[01] 模板数: ", Length[allSeeds], "  sector 数: ", Length[Lookup[context, "sectors", {}]]];


(* ::Chapter:: *)
(*撒点与数值线性系统*)

generatedIBP = If[uncutQ,
   DSGenerateIBP[allSeeds, Sequence @@ targetEnvelope,
     SeedEnvelopeCut -> None, TotalPowerLimit -> None],
   DSGenerateIBP[allSeeds, Sequence @@ targetEnvelope,
     SeedEnvelopeCut -> seedCutSpec]];
If[Lookup[generatedIBP, "status", "missing"] =!= "generated",
  Print["[01] DSGenerateIBP 失败: ", Lookup[generatedIBP, "status", "missing"]];
  Exit[2]
  ];
Print["[01] seed filters: ", If[uncutQ, "None (uncut)",
   "SeedEnvelopeCut -> " <> ToString[seedCutSpec, InputForm]]];

linearData = DSLinear[generatedIBP, context,
   LinearSystemMode -> "numeric", CoefficientRules -> probeParamRules, KiraOrdering -> Automatic];
If[Lookup[linearData, "status", "missing"] =!= "generated",
  Print["[01] DSLinear 失败: ", Lookup[linearData, "status", "missing"]];
  Exit[2]
  ];

completeSystemQ = TrueQ[Lookup[linearData, "completeSystemQ", False]];
Print["[01] completeSystemQ: ", completeSystemQ,
  "  (False 表示包络内有分组撒点为空，系统不完整，结果不可用于定主积分)"];
If[! completeSystemQ, Print["[01] 警告：系统不完整，请加宽 targetEnvelope 后重跑。"]];


(* ::Chapter:: *)
(*Kira 导出与 ratracer 格式转换*)

(* 走包自带 serializer：逐积分 I^phase 高斯相位规约 + P0->-I*ip0 实数化 +
   实有理系数门禁都在 DSKiraExport 内完成，导出后只做纯文本改名。 *)
plan = DSKiraPlan[linearData, <|
    "stage" -> "preReduction",
    "candidateIntegrals" -> Lookup[linearData, "integralList", {}],
    "outputDirectory" -> kiraExportDir,
    "jobOptions" -> <|"RunInitiate" -> False, "RunFirefly" -> False,
      "WriteKira2MathJob" -> False, "WriteRunScript" -> False|>
    |>];
export = DSKiraExport[plan];
If[Lookup[export, "status", "missing"] =!= "ready",
  Print["[01] DSKiraExport 失败: ", Lookup[export, "status", "missing"],
    "  原因: ", Lookup[export, "reason", None]];
  ki = Lookup[export, "kiraInput", Missing["noKiraInput"]];
  If[AssociationQ[ki],
   Print["[01] kiraInput 状态: ", KeyTake[ki,
     {"status", "reason", "message", "badEquationCount"}]];
   If[KeyExistsQ[ki, "badEquations"],
    Export[FileNameJoin[{projectRoot, "bubble", "tmp_results", "lsym_bad_eqns.txt"}],
      ToString[InputForm[Take[ki["badEquations"], UpTo[3]]]], "Text"];
    Print["[01] badEquations 样本已落盘 lsym_bad_eqns.txt（共 ",
      Length[ki["badEquations"]], " 条）"]]];
  Exit[2]
  ];

(* ibp.kira 每行形如 301*(-7/13)。ratracer 族索引值实际上限为 99（帮助文本写
   ±127 但实测 100 即报 integer out of range，见 01-bubble/test/idxtest.sh），
   故把整数 ID 编码为三个 1..99 的指标（base-99）：
   id-1 = ((i3-1)*99 + (i2-1))*99 + (i1-1)，容量 970299，为 02-triangle/box 留余量。 *)
digitBase = 99;
idDigits[id_Integer] := Module[{r = id - 1, d1, d2, d3},
   d1 = Mod[r, digitBase] + 1; r = Quotient[r, digitBase];
   d2 = Mod[r, digitBase] + 1; r = Quotient[r, digitBase];
   d3 = r + 1;
   {d1, d2, d3}
   ];
idName[id_Integer] := "B[" <> StringRiffle[ToString /@ idDigits[id], ","] <> "]";
If[Lookup[linearData, "integralCount", 0] > digitBase^3,
  Print["[01] 失败：积分数超过三指标 base-99 编码容量。"];
  Exit[2]
  ];

(* 逐行转换：仅改写 "<数字>*(...)" 行，空行与其余原样保留。 *)
toEqnLine[line_String] := Module[
   {m = StringCases[line, RegularExpression["^([0-9]+)\\*\\((.*)\\)$"] :> {"$1", "$2"}]},
   If[m === {}, line,
    idName[ToExpression[m[[1, 1]]]] <> "*(" <> m[[1, 2]] <> ")"]
   ];
ibpText = Import[FileNameJoin[{kiraExportDir, "userSystem", "ibp.kira"}], "Text"];
eqnsText = StringRiffle[toEqnLine /@ StringSplit[ibpText, "\n"], "\n"];
Export[FileNameJoin[{outDir, "probe.eqns"}], eqnsText, "Text"];

(* backend 变量映射核对：确认恰两个 backend 变量且与 set 值一一对应。 *)
varMap = Lookup[export, "coefficientVariableMap", {}];
backendVars = Lookup[export, "backendCoefficientVariables", {}];
Print["[01] backend 变量: ", backendVars, "  映射: ",
  StringRiffle[(ToString[Lookup[#, "original", "?"]] <> "->" <> Lookup[#, "backend", "?"]) & /@ varMap, ", "]];
setLines = ("set " <> # <> " " <> Lookup[ratracerSetRules, #, "MISSING"]) & /@ backendVars;
expectedBackend = If[eGenQ, {"ip1", "ip2", "dsc3"}, {"ip0", "dsc2"}];
If[MemberQ[setLines, _?(StringContainsQ[#,"MISSING"] &)],
  Print["[01] 失败：backend 变量超出预期 ", expectedBackend, "，需补 set 值：", backendVars];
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

(* integralRules 为 {J[...] -> id} 列表；写 TSV：id、ratracer 名、sector、J 的 InputForm。 *)
mapRows = ({
     ToString[Last[#]],
     idName[Last[#]],
     sectorOfClass[First[#]],
     ToString[InputForm[First[#]]]
     } &) /@ Lookup[linearData, "integralRules", {}];
mapRows = SortBy[mapRows, ToExpression[First[#]] &];
Export[FileNameJoin[{outDir, "integral_map.tsv"}], StringRiffle[#, "\t"] & /@ mapRows, "Table"];
If[MemberQ[mapRows[[All, 2]], "unknown"],
  Print["[01] 警告：存在未分类 pack 形状的积分，请检查 integral_map.tsv。"]
  ];


(* ::Chapter:: *)
(*运行摘要与关键量留存*)

summary = <|
   "caseName" -> Lookup[linearData, "caseName", "bubble2thetaMassless"],
   "completeSystemQ" -> completeSystemQ,
   "templateCount" -> Length[allSeeds],
   "rawEquationCount" -> Length[Lookup[generatedIBP, "equations", {}]],
   "integralCount" -> Lookup[linearData, "integralCount", "missing"],
   "equationCount" -> Lookup[linearData, "equationCount", "missing"],
   "exportedEquationCount" -> Lookup[export, "equationCount", "missing"],
   "kiraBlockCount" -> Lookup[export, "kiraBlockCount", "missing"],
   "gaussianPhaseGauge" -> Lookup[Lookup[export, "gaussianPhaseGauge", <||>], "status", "missing"],
   "backendVariables" -> backendVars,
   "probeParamRules" -> probeParamRules,
   "symmetricProbeQ" -> symProbeQ,
   "betaSwapQ" -> bSwapQ,
   "pSwapQ" -> pSwapQ,
   "eProbeQ" -> eProbeQ,
   "ratracerSetCommands" -> setLines,
   "envelope" -> targetEnvelope,
   "seedFilters" -> If[uncutQ, "None (B2T_UNCUT=1)",
     "SeedEnvelopeCut -> " <> ToString[seedCutSpec, InputForm] <>
       If[StringQ[seedCutEnv] && StringLength[seedCutEnv] > 0,
         " (B2T_SEEDCUT=" <> seedCutEnv <> ")", " (package default Automatic)"] <>
     "; TotalPowerLimit -> default"],
   "parityMode" -> parityMode,
   "caseMode" -> If[caseMode === "mm", "mm/" <> zpMode, "massless"],
   "branchMode" -> branchMode,
   "symMode" -> If[symMode === "", "none", symMode],
   "energyMode" -> If[eGenQ, "general(P1,P2)", "diagonal(P0)"],
   "phaseConvention" -> If[eGenQ,
     "J[id] == I^phase[id] * Kira[id]; P1 == -I*ip1, P2 == -I*ip2",
     "J[id] == I^phase[id] * Kira[id]; P0 == -I*ip0"],
   "wallSeconds" -> Round[AbsoluteTime[] - scriptStart]
   |>;
Export[FileNameJoin[{outDir, "summary.txt"}], ToString[InputForm[summary]], "Text"];
Print["[01] 摘要: ", summary];

Exit[If[completeSystemQ, 0, 2]]
