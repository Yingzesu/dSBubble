(* ::Package:: *)
(* 0200_de_export.wl —— generic 线（E1≠E2 全宇称双 theta bubble）步骤 2 的
   formal DE 导出：把基表给出的主积分强制为 userMI 基，并对三个运动学变量
   {ss11, P1, P2} 展开求导像，导出可直接喂 ratracer 的 formal 系统。

   宿主与 0001_seeds_export.wl 的 general 谱系一致（parityConstraints {}、
   两顶点外能独立标量 P1/P2、探针 dim=37/13）。B2T_SYM=linesym（缺省，线交换
   对称纪元 2026-11-01）：加载 bubble2theta_line_sym.wl 作 symmetryRules、探针
   ＝对称幂次零点 alpha1=alpha2=7/13、beta1=beta2=0（与 0001 的 linesym 模式
   及 reduce_lsym 认证同口径），故认证基的 J 键必在积分表内。
   B2T_SYM=none＝退役的无对称宿主（非对称探针 alpha 7/13,11/17、beta 5/19,9/23），
   仅供对照，勿用于主线。
   backend 变量＝{ip1, ip2, dsc3}（P1->-I*ip1、P2->-I*ip2、ss11->dsc3），
   数值点 pt1＝(23/9, 29/11, 17/7)（与步骤 1 认证同点）。

   基来源（唯一真源，不在脚本内硬抄）：B2T_MASTERS_TSV 指的 TSV 的 jkey 列，缺省
   reduction/bubble/generic/masters_t3.tsv（步骤 1 lsym 线交换对称认证基，17 行）。
   认证结论：M_full＝a[-1,6]×b[-2,7]、盒外列 0；E_DE 建议用的 Δ_full＝(1,1,2,2)
   （无对称纪元的墙测值，对称系统沿用为初试建议，完成约化即不再测）。
   步骤 3 复用本脚本：B2T_MASTERS_TSV 指向 0302 产出的 dlog_basis.tsv（同格式），
   两段协议与 Δ 口径不变，包络换成 C_dlog／E_dlog。

   两段用法（B2T_DE_STAGE_SPEC＝"<suffix>,<aMin>,<aMax>,<bMin>,<bMax>"）：
     探针 suffix=dep，包络 M_full：读 de_targets.tsv 的求导像 J 键，脚本直接
       打印 C_DE 最小盒与建议的 E_DE＝C_DE⊕Δ_full；
     正式 suffix=de，包络 E_DE：产物交 0210_de_matrix.py（薄封装 →
       01-bubble/code/b2t_de_matrix.py）做数值 DE 装配与闭环／scaling 判定。
   求导像出包络时 DSUserMI 报 missingDerivativeIntegrals 并以退出码 2 终止；
   按管线步骤 2.1 口径外扩一轮 Δ 重跑，不得中途改 target。

   种子过滤器：B2T_SEEDCUT＝"Ex1,Ex2,Ex3,Ex4"（A＝Automatic），缺省
   {10,4,10,4}——DE 系统要的是关系饱和（Ex1/Ex3 是真旋钮、Ex2/Ex4 实测惰性；
   用户裁定 Ex1/Ex3 不取 14）。B2T_UNCUT=1 全关过滤器。
   B2T_PROBE_DIM 只替换探针 dim（缺省 37/13）：ε 标度检验（dlog 判定）要在第二个
   dim 上重导同一包络同一基的系统，配合 0201 的同名旋钮与 0210 的 B2T_DE_STAGE。
   B2T_PROBE_PHYS="<delta>,<eps>" 沿论文物理轨迹取整点（标度检验的正解，
   单换 dim 会让 delta=alpha/eps 漂移，见探针注释）。
   B2T_PROBE="<dim>,<a1>,<a2>,<b1>,<b2>" 五参数直给，优先级最高，诊断用。
   输出目录已存在时须 B2T_OVERWRITE=1。
   退出码：0 成功；1 初始化/输入失败；2 生成、求导像闭包或导出失败。
   UTF-8（经 run_0200_de_export.wl ASCII runner 调用）。 *)


(* ::Chapter:: *)
(*路径配置与 stage 解析*)

(* 任务根＝本脚本上溯 5 级（01-bubble/code/generic/02_numeric_de/）。 *)
Get[FileNameJoin[{DirectoryName[DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]]], "common", "paths.wl"}]];
projectRoot = P["PROJECT_ROOT"];
packageDir  = P["PACKAGE_DIR"];
(* 大系统内存纪律：不保留 In/Out 历史。 *)
$HistoryLength = 0;
scriptStart = AbsoluteTime[];

stageSpec = Environment["B2T_DE_STAGE_SPEC"];
stageSuffix = "dep"; aRange = {-1, 6}; bRange = {-2, 7};
If[StringQ[stageSpec] && StringLength[stageSpec] > 0,
  specParts = StringSplit[stageSpec, ","];
  If[Length[specParts] =!= 5,
    Print["[02de] B2T_DE_STAGE_SPEC 格式错误（须 suffix,aMin,aMax,bMin,bMax）: ", stageSpec];
    Exit[1]];
  stageSuffix = specParts[[1]];
  aRange = ToExpression /@ specParts[[{2, 3}]];
  bRange = ToExpression /@ specParts[[{4, 5}]]];
outDir = FileNameJoin[{projectRoot, "bubble", "tmp_results", "02_de_" <> stageSuffix}];
Print["[02de] stage=", stageSuffix, "  aRange=", aRange, "  bRange=", bRange];

(* 防误删护栏：stage 目录已存在则拒绝，显式 B2T_OVERWRITE=1 才清空重建。 *)
If[DirectoryQ[outDir] && Environment["B2T_OVERWRITE"] =!= "1",
  Print["[02de] 拒绝执行：输出目录已存在：", outDir, "（确认废弃可设 B2T_OVERWRITE=1）"];
  Exit[1]];

If[! MemberQ[$Path, packageDir], PrependTo[$Path, packageDir]];
Needs["dSIBP`"];

(* B2T_SYM=linesym（缺省）：加载线交换 symmetryRules（bubble2theta_line_sym.wl，
   规则成立条件＝对称幂次零点，探针在下方强制并校验）；none＝退役无对称宿主。 *)
symMode = Environment["B2T_SYM"];
If[! StringQ[symMode] || symMode === "", symMode = "linesym"];
If[! MemberQ[{"linesym", "none"}, symMode],
  Print["[02de] B2T_SYM 只支持 linesym/none，当前: ", symMode]; Exit[1]];
lineSymQ = symMode === "linesym";
If[lineSymQ,
  Get[P["RULE_LINE_SYM"]];
  symmetryRulesValue = bubble2thetaLineSymRules,
  symmetryRulesValue = {}];
Print["[02de] B2T_SYM=", symMode];

If[DirectoryQ[outDir], DeleteDirectory[outDir, DeleteContents -> True]];
CreateDirectory[outDir, CreateIntermediateDirectories -> True];

(* 幂次差 Δ_full＝(Δa⁺, Δa⁻, Δb⁺, Δb⁻)＝(1,1,2,2)（步骤 1.4 落盘值，
   reduction/bubble/generic/envelope_delta.tsv），只用于打印建议的 E_DE。 *)
deltaFull = {1, 1, 2, 2};


(* ::Chapter:: *)
(*主积分基读入*)

(* masters_t3.tsv：表头 jkey/flat/bname/sector/parity/sumpow/inT3box/stability，
   jkey 列即 J[...] 的 InputForm。按 flat 升序读入，保持认证时的次序。
   B2T_MASTERS_TSV 可换基表（步骤 3 指向 0302 产出的 dlog_basis.tsv，同格式），
   缺省＝步骤 1 认证基。基表换了两段包络协议不变（先 dep 探针再 de 正式）。 *)
mastersPath = FileNameJoin[{projectRoot, "reduction", "bubble", "generic", "masters_t3.tsv"}];
mastersEnv = Environment["B2T_MASTERS_TSV"];
If[StringQ[mastersEnv] && StringLength[mastersEnv] > 0,
  mastersPath = If[FileExistsQ[mastersEnv], mastersEnv,
    FileNameJoin[{projectRoot, mastersEnv}]]];
Print["[02de] 基表: ", mastersPath];
If[! FileExistsQ[mastersPath],
  Print["[02de] 失败：找不到主积分表 ", mastersPath]; Exit[1]];
masterRows = Rest[Import[mastersPath, "TSV"]];
masterRows = Select[masterRows, Length[#] >= 4 && StringQ[#[[1]]] &];
masterRows = SortBy[masterRows, ToExpression[#[[2]]] &];
userExpressions = ToExpression[#[[1]]] & /@ masterRows;
masterFlats = ToExpression[#[[2]]] & /@ masterRows;
If[Length[userExpressions] < 1 || ! (And @@ (Head[#] === J & /@ userExpressions)),
  Print["[02de] 失败：主积分表解析异常（", Length[userExpressions], " 行）"]; Exit[1]];
userNames = "gm" <> ToString[#] & /@ Range[Length[userExpressions]];
Print["[02de] 强制主积分基：", Length[userExpressions], " 个（flat ",
  masterFlats[[1]], "..", masterFlats[[Last[masterFlats]]], "）"];


(* ::Chapter:: *)
(*case 输入：general 全宇称宿主*)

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

(* 探针参数点＝步骤 1 认证同点（linesym＝对称幂次零点 alpha1=alpha2、
   beta1=beta2=0——线交换规则的成立条件；none＝非对称 alpha/beta，退役对照）。
   P1/P2/ss11 不在此代入：backend 变量承载，数值化在 ratracer 端 set。

   ε 标度检验（步骤 3 dlog 判定）用哪个旋钮：
   - B2T_PROBE_DIM 只换 dim。**这不足以做标度检验**：论文 Regulators 是
     {d -> 3-2ep, rho1 -> delta*ep, rho2 -> delta*ep}（ordered_cde.m 首行），
     对应 dSIBP 的 alpha_i = delta*eps，故固定 alpha 换 dim 会让 delta=alpha/eps
     跟着变；CDE 留数 R_W(delta) 是 delta 的二次多项式，比例性对任何基都不成立。
   - B2T_PROBE_PHYS="<delta>,<eps>" 沿物理轨迹取整点：dim=3-2eps、
     alpha1=alpha2=delta*eps、beta1=beta2=0（单幂 q^-b）。两点同 delta、只差 eps
     才可比。设置时覆盖 B2T_PROBE_DIM。 *)
probeDimEnv = Environment["B2T_PROBE_DIM"];
probeDim = If[StringQ[probeDimEnv] && StringLength[probeDimEnv] > 0,
   ToExpression[probeDimEnv], 37/13];
If[! (NumberQ[probeDim] && Im[probeDim] === 0),
  Print["[02de] B2T_PROBE_DIM 须为实数：", probeDimEnv]; Exit[1]];
{probeA1, probeA2, probeB1, probeB2} =
   If[lineSymQ, {7/13, 7/13, 0, 0}, {7/13, 11/17, 5/19, 9/23}];
physEnv = Environment["B2T_PROBE_PHYS"];
If[StringQ[physEnv] && StringLength[physEnv] > 0,
  physParts = ToExpression /@ StringSplit[physEnv, ","];
  If[! (Length[physParts] === 2 && (And @@ (NumberQ /@ physParts))),
   Print["[02de] B2T_PROBE_PHYS 须为 <delta>,<eps>：", physEnv]; Exit[1]];
  probeEps = physParts[[2]];
  probeDim = 3 - 2 probeEps;
  probeA1 = probeA2 = physParts[[1]]*probeEps;
  probeB1 = probeB2 = 0;
  Print["[02de] 物理轨迹探针 delta=", physParts[[1]], " eps=", probeEps,
   " -> dim=", probeDim, " alpha=", probeA1, " beta=0"]];
(* B2T_PROBE="<dim>,<alpha1>,<alpha2>,<beta1>,<beta2>" 直接指定五参数，
   优先级最高。诊断用：物理轨迹上闭环破了，要分清是 alpha1=alpha2（E1/E2 孪生
   退化）还是 beta=0（传播子幂次变整数）造成的，就分别只改一项。 *)
rawEnv = Environment["B2T_PROBE"];
If[StringQ[rawEnv] && StringLength[rawEnv] > 0,
  rawParts = ToExpression /@ StringSplit[rawEnv, ","];
  If[! (Length[rawParts] === 5 && (And @@ (NumberQ /@ rawParts))),
   Print["[02de] B2T_PROBE 须为 dim,alpha1,alpha2,beta1,beta2：", rawEnv]; Exit[1]];
  {probeDim, probeA1, probeA2, probeB1, probeB2} = rawParts;
  Print["[02de] 原始探针 dim=", probeDim, " alpha=", {probeA1, probeA2},
   " beta=", {probeB1, probeB2}]];
(* linesym 规则只在对称幂次零点下是族内恒等式（bubble2theta_line_sym.wl
   首部），任何探针旋钮给出的终值必须满足 alpha1=alpha2、beta1=beta2=0。 *)
If[lineSymQ && ! TrueQ[probeA1 === probeA2 && probeB1 === 0 && probeB2 === 0],
  Print["[02de] linesym 探针须 alpha1=alpha2、beta1=beta2=0，当前: ",
    {probeA1, probeA2, probeB1, probeB2}]; Exit[1]];
probeRules = {dim -> probeDim, alpha1 -> probeA1, alpha2 -> probeA2,
   beta1 -> probeB1, beta2 -> probeB2};
ratracerPoint = <|"ip1" -> "23/9", "ip2" -> "29/11", "dsc3" -> "17/7"|>;

(* 种子过滤器旋钮（与 0001 同口径）。 *)
uncutQ = Environment["B2T_UNCUT"] === "1";
seedCutSpec = {10, 4, 10, 4};
seedCutEnv = Environment["B2T_SEEDCUT"];
If[StringQ[seedCutEnv] && StringLength[seedCutEnv] > 0,
  cutParts = StringTrim /@ StringSplit[seedCutEnv, ","];
  If[Length[cutParts] =!= 4,
    Print["[02de] B2T_SEEDCUT 格式错误（须 Ex1,Ex2,Ex3,Ex4；A＝Automatic）: ", seedCutEnv];
    Exit[1]];
  seedCutSpec = If[# === "A", Automatic, ToExpression[#]] & /@ cutParts];
Print["[02de] seed filters: ", If[uncutQ, "None (uncut)",
   "SeedEnvelopeCut -> " <> ToString[seedCutSpec, InputForm]]];


(* ::Chapter:: *)
(*初始化、撒点与数值线性系统*)

context = DSInit[caseInput, WriteInitializationFiles -> False,
   GenerateDerivativeMetadata -> False];
If[Lookup[context, "status", "missing"] =!= "initialized",
  Print["[02de] DSInit 失败: ", Lookup[context, "status", "missing"]]; Exit[1]];

seedData = DSSeeds[context];
allSeeds = DSAllSeeds[seedData];
If[Lookup[seedData, "status", "missing"] =!= "generated",
  Print["[02de] DSSeeds 失败: ", Lookup[seedData, "status", "missing"]]; Exit[1]];
templateCount = Length[allSeeds];
Print["[02de] 模板数: ", templateCount];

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
  Print["[02de] DSGenerateIBP 失败: ", Lookup[generatedIBP, "status", "missing"]];
  Exit[2]];
ClearAll[seedData, allSeeds];

linearData = DSLinear[generatedIBP, context,
   LinearSystemMode -> "numeric", CoefficientRules -> probeRules,
   KiraOrdering -> Automatic];
If[Lookup[linearData, "status", "missing"] =!= "generated",
  Print["[02de] DSLinear 失败: ", Lookup[linearData, "status", "missing"]]; Exit[2]];
completeSystemQ = TrueQ[Lookup[linearData, "completeSystemQ", False]];
Print["[02de] linear: ", Lookup[linearData, "integralCount", "?"], " integrals, ",
  Lookup[linearData, "equationCount", "?"], " equations;  completeSystemQ=",
  completeSystemQ];
If[! completeSystemQ,
  Print["[02de] 警告：系统不完整（包络内有分组撒点为空），导出不可用于 DE"]];


(* ::Section::Closed:: *)
(*认证基在场核对*)

(* 24 个 J 键必须都在撒点包络生成的积分表里，否则 DSUserMI 会静默换基。 *)
integralIdRules = Association[Lookup[linearData, "integralRules", {}]];
missingMasters = Select[userExpressions, ! KeyExistsQ[integralIdRules, #] &];
If[missingMasters =!= {},
  Print["[02de] 失败：", Length[missingMasters], " 个主积分不在积分表（包络不够？）：",
    InputForm[Take[missingMasters, UpTo[6]]]];
  Exit[2]];
Print["[02de] ", Length[userExpressions], " 个主积分全部在积分表内"];


(* ::Chapter:: *)
(*强制主积分与求导像闭包*)

(* scalingDegrees 交包自动算（一般 loop topology 次数）；本线 alpha/beta 非对称，
   不得沿用对角线的 -2 eps (1+delta) 常数次数。 *)
linearWithUserMI = DSUserMI[linearData, userExpressions,
   <|"names" -> userNames,
     "activeIndices" -> Range[Length[userExpressions]],
     "derivativeVariables" -> {ss11, P1, P2}|>];
If[KeyExistsQ[linearWithUserMI, "reason"],
  Print["[02de] DSUserMI 失败: ", Lookup[linearWithUserMI, "reason", "?"],
    "  missing（up to 12）: ",
    InputForm[Take[Lookup[linearWithUserMI, "missingDerivativeIntegrals", {}], UpTo[12]]]];
  Print["[02de] 求导像出包络——按 E_DE＝C_DE⊕Δ_full 外扩一轮重跑"];
  Exit[2]];
userMIData = DSUserMI[linearWithUserMI];
Print["[02de] userMIData keys: ", Sort[Keys[userMIData]]];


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
  Print["[02de] DSKiraExport 失败: ", Lookup[formalExport, "status", "missing"],
    "  原因: ", Lookup[formalExport, "reason", None]];
  Exit[2]];
Print["[02de] formal export ready: ", Lookup[formalExport, "equationCount", "?"],
  " equations"];

(* backend 变量硬门禁：多一个符号变量就会让数值约化残留符号、DE 装配失败。 *)
backendVars = Lookup[formalExport, "backendCoefficientVariables", {}];
Print["[02de] backend 变量: ", backendVars];
If[Sort[backendVars] =!= Sort[{"ip1", "ip2", "dsc3"}],
  Print["[02de] 失败：backend 变量超出预期 {ip1,ip2,dsc3}：", backendVars];
  Exit[2]];
Export[FileNameJoin[{outDir, "ratracer_set.txt"}],
  StringRiffle[("set " <> # <> " " <> Lookup[ratracerPoint, #, "MISSING"]) & /@
    backendVars, " "], "Text"];


(* ::Chapter:: *)
(*辅助映射、求导像清单与 C_DE 建议包络*)

(* id 编码＝三个 1..99 指标（base-99，与 0001/0101 同款）。DSUserMI 移号后
   userMI 占 1..24，原积分后移。 *)
digitBase = 99;
idDigits[id_Integer] := Module[{r = id - 1, d1, d2, d3},
   d1 = Mod[r, digitBase] + 1; r = Quotient[r, digitBase];
   d2 = Mod[r, digitBase] + 1; r = Quotient[r, digitBase];
   d3 = r + 1;
   {d1, d2, d3}];
idName[id_Integer] := "B[" <> StringRiffle[ToString /@ idDigits[id], ","] <> "]";
If[Lookup[linearWithUserMI, "integralCount", 0] > digitBase^3,
  Print["[02de] 失败：积分数超过三指标 base-99 编码容量。"]; Exit[2]];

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
  Print["[02de] 警告：存在未分类 pack 形状的积分，请检查 integral_map.tsv。"]];

(* userMI 成员映射：name、masterId、masterBname，随后逐成员 coeff、Bname、J。 *)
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
      Print["[02de] FAIL member not in integral list: ", InputForm[jt]]; Exit[2]];
    cells = Join[cells, {ToString[InputForm[c]], idName[id],
      ToString[InputForm[jt]]}];
    , {t, If[Head[umExprs[[mi]]] === Plus, List @@ Expand[umExprs[[mi]]], {Expand[umExprs[[mi]]]}]}];
  umRows = Join[umRows, {Join[{userNames[[mi]], ToString[umIds[[mi]]],
     idName[umIds[[mi]]], ToString[masterFlats[[mi]]]}, cells]}];
  , {mi, Length[umIds]}];
Export[FileNameJoin[{outDir, "usermi_map.tsv"}],
  StringRiffle[#, "\t"] & /@ umRows, "Table"];

(* 求导像清单 de_targets.tsv：id、B 名、sector、J 键、isMaster（1＝该 J 键就是认证主积分）。
   求导像带的是位移后的 J id（≥25），故不能用 id 判主积分，必须比 J 键本身。 *)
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
Print["[02de] 求导像 target ", Length[derivIds], " 个（其中恰为主积分 ",
  nMasterHits, " 个）；见 de_targets.tsv"];


(* ::Section::Closed:: *)
(*C_DE 最小盒与 E_DE 建议*)

(* C_DE＝「主积分∪求导像」全体指标表示成员的最小指标盒（管线步骤 2.1）；
   E_DE＝C_DE⊕Δ_full。top 形 J[{a1,a2},{{b1,n11,n12},{b2,n21,n22}},{}] 取
   a1,a2 与 b1,b2；subsector 形 J[{n},{{bS1},{bS2}},{}] 的两 pack 单槽按 b 计。 *)
indexBox[ints_List] := Module[{av, bv},
   av = Flatten[Cases[ints, J[a_List, _, {}] :> a, {1}]];
   bv = Flatten[Cases[ints, J[_, packs_, {}] :> First /@ packs, {1}]];
   {Min[av], Max[av], Min[bv], Max[bv]}];

cDE = indexBox[Join[userExpressions, derivInts]];
eDE = {cDE[[1]] - deltaFull[[2]], cDE[[2]] + deltaFull[[1]],
   cDE[[3]] - deltaFull[[4]], cDE[[4]] + deltaFull[[3]]};
Print["[02de] C_DE＝a[", cDE[[1]], ",", cDE[[2]], "]×b[", cDE[[3]], ",", cDE[[4]],
  "]  →  E_DE＝C_DE⊕Δ_full＝a[", eDE[[1]], ",", eDE[[2]], "]×b[", eDE[[3]], ",",
  eDE[[4]], "]"];
Print["[02de] 下一段命令：B2T_DE_STAGE_SPEC=\"de,", eDE[[1]], ",", eDE[[2]], ",",
  eDE[[3]], ",", eDE[[4]], "\""];
Export[FileNameJoin[{outDir, "cde_box.tsv"}],
  {"stage\t" <> stageSuffix,
   "envelope\ta[" <> ToString[aRange[[1]]] <> "," <> ToString[aRange[[2]]] <>
    "]xb[" <> ToString[bRange[[1]]] <> "," <> ToString[bRange[[2]]] <> "]",
   "C_DE\ta[" <> ToString[cDE[[1]]] <> "," <> ToString[cDE[[2]]] <> "]xb[" <>
    ToString[cDE[[3]]] <> "," <> ToString[cDE[[4]]] <> "]",
   "deltaFull\t" <> StringRiffle[ToString /@ deltaFull, ","],
   "E_DE\ta[" <> ToString[eDE[[1]]] <> "," <> ToString[eDE[[2]]] <> "]xb[" <>
    ToString[eDE[[3]]] <> "," <> ToString[eDE[[4]]] <> "]"}, "Table"];


(* ::Chapter:: *)
(*运行摘要*)

summary = <|
   "caseName" -> "bubble2thetaMassless",
   "kinematics" -> "general: E1 != E2 (independent P1, P2), full parity",
   "basisMode" -> "formal " <> ToString[Length[userExpressions]] <>
     "-master forced basis (" <>
     StringReplace[mastersPath, projectRoot ~~ rest__ :> rest] <> ")",
   "symmetryRules" -> If[lineSymQ,
     "linesym (bubble2theta_line_sym.wl; probe alpha1=alpha2, beta1=beta2=0)",
     "none"],
   "stageSuffix" -> stageSuffix,
   "envelope" -> {aRange, bRange},
   "seedFilters" -> If[uncutQ, "None (B2T_UNCUT=1)",
     "SeedEnvelopeCut -> " <> ToString[seedCutSpec, InputForm]],
   "completeSystemQ" -> completeSystemQ,
   "templateCount" -> templateCount,
   "integralCount" -> Lookup[linearWithUserMI, "integralCount", "missing"],
   "equationCount" -> Lookup[linearWithUserMI, "equationCount", "missing"],
   "formalEquationCount" -> Lookup[formalExport, "equationCount", "missing"],
   "userMICount" -> Length[umIds],
   "masterIds" -> umIds,
   "derivativeVariables" -> {ss11, P1, P2},
   "derivativeTargetCount" -> Length[derivIds],
   "derivativeTargetsThatAreMasters" -> nMasterHits,
   "targetCount" -> Length[Lookup[activeData, "targetIntegralIDs", {}]],
   "cDEBox" -> cDE,
   "deltaFull" -> deltaFull,
   "eDEBox" -> eDE,
   "probeRules" -> probeRules,
   "ratracerPoint" -> ratracerPoint,
   "backendVariables" -> backendVars,
   "phaseConvention" -> "J[id] == I^phase[id] * Kira[id]; P1 == -I*ip1, P2 == -I*ip2",
   "wallSeconds" -> Round[AbsoluteTime[] - scriptStart]
   |>;
Export[FileNameJoin[{outDir, "summary.txt"}], ToString[InputForm[summary]], "Text"];
Print["[02de] 摘要: ", summary];
Print["[02de] DONE"];
Exit[If[completeSystemQ, 0, 2]]
