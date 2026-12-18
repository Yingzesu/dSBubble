(* ::Package:: *)
(* 0502_export.wl —— 论文 massless χ³ 振幅 check 步骤 2 之一：
   ε 符号化 IBP 导出（0200_de_export.wl 的 check 侧变体，宿主与 0001/0200 谱系一致）。

   目的：给「χ³ 成员→U 基」约化提供含 ε 依赖的系数。与 0200 的三处差别：
     1. LinearSystemMode -> "symbolic"：DSLinear 不代入 dim/alpha/beta 数值探针，
        方程系数保留调节子符号（manual 的 formal 路线：DSKiraPlan numericStage
        symbolic + 空规则）。
     2. 物理轨迹代换（dim->3-2ep、alpha_i->delta*ep、beta_i->0，delta=7 固定、
        ep 自由变量）不在导出内做，由 02_translate.py 对 ibp.kira 做字面代换——
        规避 dSIBP CoefficientRules 只收数值的风险；代换后 alpha1=alpha2 成立，
        linesym 规则（对称幂次零点条件）在片上恒真。
     3. 包络缺省 a[-4,3]×b[-4,9]：旧 E_DE ⊕ χ³ 成员 a∈[-4,-1]²（DSUserMI 求导像
        闭包沿用旧 E_DE 验证过的并集超集；b 段不动）。
   产物（CHI3_AMPRT/02_export_<tag>/）：DSKiraExport 的 userSystem/ibp.kira、
   dsibp-export-manifest.wl（含 integralPhaseRules 相位）、integral_map.tsv
   （id↔B 名↔J 键，userMI 移号后口径）、usermi_map.tsv、summary.txt。
   下游：02_translate.py（ibp.kira→probe_χ³.eqns＋ep 代换）→ 02_defn.wl（U 基
   defn.eqns，ε 符号化）→ 02_reduce.py（ratracer reconstruct，4 自由变量）。

   旋钮：B2T_MLCHI3_TAG（输出子目录后缀，缺省 mlchi3）、B2T_MLCHI3_BOX
   （"aMin,aMax,bMin,bMax"，缺省 -4,3,-4,9）、B2T_MASTERS_TSV（强制主积分表，
   缺省 MASTERS_T3=17 认证基）、B2T_OVERWRITE=1 才清空已存在的输出目录。
   退出码：0 成功；1 初始化/输入失败；2 生成/闭包/导出失败。UTF-8（ASCII runner 调用）。 *)


(* ::Chapter:: *)
(*路径配置与包络解析*)

(* 任务根＝本脚本上溯 4 级（01-bubble/test/check_massless_bubble/）。 *)
Get[FileNameJoin[{Nest[DirectoryName, AbsoluteFileName[$InputFileName], 5],
    "common", "paths.wl"}]];
projectRoot = P["PROJECT_ROOT"];
packageDir = P["PACKAGE_DIR"];
(* 大系统内存纪律：不保留 In/Out 历史。 *)
$HistoryLength = 0;
scriptStart = AbsoluteTime[];

mlchiTag = Environment["B2T_MLCHI3_TAG"];
If[! StringQ[mlchiTag] || StringLength[mlchiTag] == 0, mlchiTag = "mlchi3"];
outDir = FileNameJoin[{P["CHI3_AMPRT"], "02_export_" <> mlchiTag}];

boxEnv = Environment["B2T_MLCHI3_BOX"];
aRange = {-4, 3}; bRange = {-4, 9};
If[StringQ[boxEnv] && StringLength[boxEnv] > 0,
  boxParts = ToExpression /@ StringSplit[boxEnv, ","];
  If[Length[boxParts] =!= 4,
    Print["[mlchi] B2T_MLCHI3_BOX 格式错误（须 aMin,aMax,bMin,bMax）: ", boxEnv];
    Exit[1]];
  aRange = boxParts[[{1, 2}]]; bRange = boxParts[[{3, 4}]]];
Print["[mlchi] tag=", mlchiTag, "  aRange=", aRange, "  bRange=", bRange];

(* 防误删护栏：输出目录已存在则拒绝，显式 B2T_OVERWRITE=1 才清空重建。 *)
If[DirectoryQ[outDir] && Environment["B2T_OVERWRITE"] =!= "1",
  Print["[mlchi] 拒绝执行：输出目录已存在：", outDir, "（确认废弃可设 B2T_OVERWRITE=1）"];
  Exit[1]];

If[! MemberQ[$Path, packageDir], PrependTo[$Path, packageDir]];
Needs["dSIBP`"];

(* 线交换对称宿主（与 0200 缺省同口径）：symmetryRules 成立条件＝对称幂次零点
   alpha1=alpha2、beta1=beta2=0——本导出不代入数值，符号层面该条件由
   02_translate.py 的 alpha1=alpha2=delta*ep 代换在片上保证。 *)
Get[P["RULE_LINE_SYM"]];
symmetryRulesValue = bubble2thetaLineSymRules;
Print["[mlchi] B2T_SYM=linesym（规则按片上恒真使用）"];


(* ::Chapter:: *)
(*主积分基读入*)

(* masters_t3.tsv：17 认证基（lsym 纪元真源）。DSUserMI 只用它在场核对＋移号；
   真正的 U 基（论文 f 行）在 02_defn.wl 的 defn.eqns 里由 ratracer 侧强制。 *)
mastersPath = P["MASTERS_T3"];
mastersEnv = Environment["B2T_MASTERS_TSV"];
If[StringQ[mastersEnv] && StringLength[mastersEnv] > 0,
  mastersPath = If[FileExistsQ[mastersEnv], mastersEnv,
    FileNameJoin[{projectRoot, mastersEnv}]]];
Print["[mlchi] 基表: ", mastersPath];
If[! FileExistsQ[mastersPath],
  Print["[mlchi] 失败：找不到主积分表 ", mastersPath]; Exit[1]];
masterRows = Rest[Import[mastersPath, "TSV"]];
masterRows = Select[masterRows, Length[#] >= 4 && StringQ[#[[1]]] &];
masterRows = SortBy[masterRows, ToExpression[#[[2]]] &];
userExpressions = ToExpression[#[[1]]] & /@ masterRows;
masterFlats = ToExpression[#[[2]]] & /@ masterRows;
If[Length[userExpressions] < 1 || ! (And @@ (Head[#] === J & /@ userExpressions)),
  Print["[mlchi] 失败：主积分表解析异常（", Length[userExpressions], " 行）"]; Exit[1]];
userNames = "gm" <> ToString[#] & /@ Range[Length[userExpressions]];
Print["[mlchi] 场核对基：", Length[userExpressions], " 个（flat ",
  masterFlats[[1]], "..", Last[masterFlats], "）"];


(* ::Chapter:: *)
(*case 输入与初始化（general 全宇称双 theta 宿主，同 0200）*)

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

(* 种子过滤器与 0200 同口径（Ex1/Ex3 真旋钮 10、Ex2/Ex4 惰性 4）。 *)
uncutQ = Environment["B2T_UNCUT"] === "1";
seedCutSpec = {10, 4, 10, 4};
seedCutEnv = Environment["B2T_SEEDCUT"];
If[StringQ[seedCutEnv] && StringLength[seedCutEnv] > 0,
  cutParts = StringTrim /@ StringSplit[seedCutEnv, ","];
  If[Length[cutParts] =!= 4,
   Print["[mlchi] B2T_SEEDCUT 格式错误（须 Ex1,Ex2,Ex3,Ex4）: ", seedCutEnv];
   Exit[1]];
  seedCutSpec = If[# === "A", Automatic, ToExpression[#]] & /@ cutParts];
Print["[mlchi] seed filters: ", If[uncutQ, "None (uncut)",
   "SeedEnvelopeCut -> " <> ToString[seedCutSpec, InputForm]]];

If[DirectoryQ[outDir], DeleteDirectory[outDir, DeleteContents -> True]];
CreateDirectory[outDir, CreateIntermediateDirectories -> True];

context = DSInit[caseInput, WriteInitializationFiles -> False,
   GenerateDerivativeMetadata -> False];
If[Lookup[context, "status", "missing"] =!= "initialized",
   Print["[mlchi] DSInit 失败: ", Lookup[context, "status", "missing"]]; Exit[1]];


(* ::Chapter:: *)
(*撒点、IBP 生成与符号线性系统*)

seedData = DSSeeds[context];
allSeeds = DSAllSeeds[seedData];
If[Lookup[seedData, "status", "missing"] =!= "generated",
   Print["[mlchi] DSSeeds 失败: ", Lookup[seedData, "status", "missing"]]; Exit[1]];
Print["[mlchi] 模板数: ", Length[allSeeds]];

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
   Print["[mlchi] DSGenerateIBP 失败: ", Lookup[generatedIBP, "status", "missing"]];
   Exit[2]];
ClearAll[seedData, allSeeds];

(* 关键差别：symbolic 模式、无 CoefficientRules——dim/alpha/beta 留符号。 *)
linearData = DSLinear[generatedIBP, context, LinearSystemMode -> "symbolic"];
If[Lookup[linearData, "status", "missing"] =!= "generated",
   Print["[mlchi] DSLinear(symbolic) 失败: ",
     Lookup[linearData, "status", "missing"], "  原因: ",
     Lookup[linearData, "reason", None]];
   Exit[2]];
completeSystemQ = TrueQ[Lookup[linearData, "completeSystemQ", False]];
Print["[mlchi] linear(symbolic): ", Lookup[linearData, "integralCount", "?"],
   " integrals, ", Lookup[linearData, "equationCount", "?"],
   " equations;  completeSystemQ=", completeSystemQ];
If[! completeSystemQ,
   Print["[mlchi] 警告：系统不完整（包络内有分组撒点为空），导出按现状继续"]];


(* ::Section::Closed:: *)
(*认证基在场核对（17 个 J 键必须在撒点包络生成的积分表里）*)

integralIdRules = Association[Lookup[linearData, "integralRules", {}]];
missingMasters = Select[userExpressions, ! KeyExistsQ[integralIdRules, #] &];
If[missingMasters =!= {},
   Print["[mlchi] 失败：", Length[missingMasters], " 个主积分不在积分表（包络不够？）：",
     InputForm[Take[missingMasters, UpTo[6]]]];
   Exit[2]];
Print["[mlchi] ", Length[userExpressions], " 个主积分全部在积分表内"];


(* ::Chapter:: *)
(*强制主积分与求导像闭包（同 0200 协议，包络超集应自动通过）*)

linearWithUserMI = DSUserMI[linearData, userExpressions,
   <|"names" -> userNames,
     "activeIndices" -> Range[Length[userExpressions]],
     "derivativeVariables" -> {ss11, P1, P2}|>];
If[KeyExistsQ[linearWithUserMI, "reason"],
   Print["[mlchi] DSUserMI 失败: ", Lookup[linearWithUserMI, "reason", "?"],
     "  missing（up to 12）: ",
     InputForm[Take[Lookup[linearWithUserMI, "missingDerivativeIntegrals", {}], UpTo[12]]]];
   Print["[mlchi] 求导像出包络——按并集超集口径外扩 B2T_MLCHI3_BOX 重跑"];
   Exit[2]];
userMIData = DSUserMI[linearWithUserMI];
Print["[mlchi] userMIData keys: ", Sort[Keys[userMIData]]];


(* ::Chapter:: *)
(*formal 导出（numericStage symbolic + 空规则：调节子全留符号）*)

formalPlan = DSKiraPlan[linearWithUserMI,
   <|"stage" -> "formal",
     "activeBasis" -> Automatic,
     "numericStage" -> "symbolic",
     "coefficientRules" -> {},
     "outputDirectory" -> outDir,
     "jobOptions" -> <|"RunInitiate" -> False, "RunFirefly" -> False,
       "WriteKira2MathJob" -> False, "WriteRunScript" -> False|>|>];
formalExport = DSKiraExport[formalPlan];
If[Lookup[formalExport, "status", "missing"] =!= "ready",
   Print["[mlchi] DSKiraExport 失败: ", Lookup[formalExport, "status", "missing"],
     "  原因: ", Lookup[formalExport, "reason", None]];
   Exit[2]];
Print["[mlchi] formal export ready: ", Lookup[formalExport, "equationCount", "?"],
   " equations"];

(* backend 变量记录（软门禁）：symbolic 模式下调节子被映成 dsc 轴（映射在 manifest
   的 coefficientVariableMap，由 02_translate.py 解析）；此处只硬性要求 ip1/ip2 在场。 *)
backendVars = Lookup[formalExport, "backendCoefficientVariables", {}];
Print["[mlchi] backend 变量: ", backendVars];
If[! (And @@ Table[MemberQ[backendVars, v], {v, {"ip1", "ip2"}}]),
   Print["[mlchi] 失败：backend 变量缺 ip1/ip2：", backendVars];
   Exit[2]];


(* ::Chapter:: *)
(*辅助映射：integral_map 与 usermi_map（id↔B 名↔J 键，02_defn/02_reduce 用）*)

(* 原始 TSV 写盘（writeText）：Export[..., "Table"] 会给含空格字段整行加引号，
   WL Import["TSV"] 读回成单字段——0420 的 jbmap 先例即原始写盘。 *)
writeBytes[path_, bytes_] := Module[{str = OpenWrite[path, BinaryFormat -> True]},
   BinaryWrite[str, bytes]; Close[str]; Null];
writeText[path_, s_] := writeBytes[path, Select[ToCharacterCode[s, "UTF8"], # != 13 &]];
writeTSV[path_, rows_] := writeText[path, StringRiffle[rows, "\n"] <> "\n"];

(* id 编码＝三个 1..99 指标（base-99，与 0001/0200 同款）；userMI 移号后
   gm 基占 1..17，原积分后移。 *)
digitBase = 99;
idDigits[id_Integer] := Module[{r = id - 1, d1, d2, d3},
   d1 = Mod[r, digitBase] + 1; r = Quotient[r, digitBase];
   d2 = Mod[r, digitBase] + 1; r = Quotient[r, digitBase];
   d3 = r + 1;
   {d1, d2, d3}];
idName[id_Integer] := "B[" <> StringRiffle[ToString /@ idDigits[id], ","] <> "]";
If[Lookup[linearWithUserMI, "integralCount", 0] > digitBase^3,
   Print["[mlchi] 失败：积分数超过三指标 base-99 编码容量。"]; Exit[2]];

sectorOfClass[J[_, {{_, _, _}, {_, _, _}}, {}]] = "top";
sectorOfClass[J[_, {{_}, {_, _, _}}, {}]] = "e1";
sectorOfClass[J[_, {{_, _, _}, {_}}, {}]] = "e2";
sectorOfClass[J[_, {{_}, {_}}, {}]] = "subsector";
sectorOfClass[_] = "unknown";

shiftedRules = Lookup[linearWithUserMI, "integralRules", {}];
mapRows = ({ToString[Last[#]], idName[Last[#]], sectorOfClass[First[#]],
     ToString[InputForm[First[#]]]} &) /@ shiftedRules;
mapRows = SortBy[mapRows, ToExpression[First[#]] &];
writeTSV[FileNameJoin[{outDir, "integral_map.tsv"}],
  StringRiffle[#, "\t"] & /@ mapRows];
If[MemberQ[mapRows[[All, 3]], "unknown"],
   Print["[mlchi] 警告：存在未分类 pack 形状的积分，请检查 integral_map.tsv。"]];

(* userMI 成员映射：name、masterId、masterBname、成员系数×B 名×J 键。 *)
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
      Print["[mlchi] FAIL member not in integral list: ", InputForm[jt]]; Exit[2]];
    cells = Join[cells, {ToString[InputForm[c]], idName[id],
      ToString[InputForm[jt]]}];
    , {t, If[Head[umExprs[[mi]]] === Plus, List @@ Expand[umExprs[[mi]]], {Expand[umExprs[[mi]]]}]}];
  umRows = Join[umRows, {Join[{userNames[[mi]], ToString[umIds[[mi]]],
     idName[umIds[[mi]]], ToString[masterFlats[[mi]]]}, cells]}];
  , {mi, Length[umIds]}];
writeTSV[FileNameJoin[{outDir, "usermi_map.tsv"}],
  StringRiffle[#, "\t"] & /@ umRows];


(* ::Chapter:: *)
(*运行摘要*)

summary = <|
   "caseName" -> "bubble2thetaMassless",
   "purpose" -> "mlchi3 check stage-02 epsilon-symbolic IBP export",
   "tag" -> mlchiTag,
   "envelope" -> {aRange, bRange},
   "symbolicMode" -> True,
   "trajectorySubstitution" -> "dim->3-2ep, alpha_i->7ep, beta_i->0 (delta=7, in 02_translate.py)",
   "symmetryRules" -> "linesym (on-slice via alpha1=alpha2 substitution)",
   "seedFilters" -> If[uncutQ, "None (B2T_UNCUT=1)",
     "SeedEnvelopeCut -> " <> ToString[seedCutSpec, InputForm]],
   "completeSystemQ" -> completeSystemQ,
   "integralCount" -> Lookup[linearWithUserMI, "integralCount", "missing"],
   "equationCount" -> Lookup[linearWithUserMI, "equationCount", "missing"],
   "formalEquationCount" -> Lookup[formalExport, "equationCount", "missing"],
   "userMICount" -> Length[umIds],
   "derivativeVariables" -> {ss11, P1, P2},
   "backendVariables" -> backendVars,
   "phaseConvention" -> "J[id] == I^phase[id] * Kira[id]; P1 == -I*ip1, P2 == -I*ip2",
   "wallSeconds" -> Round[AbsoluteTime[] - scriptStart]
   |>;
Export[FileNameJoin[{outDir, "summary.txt"}], ToString[InputForm[summary]], "Text"];
Print["[mlchi] 摘要: ", summary];
Print["[mlchi] DONE"];
Exit[If[completeSystemQ, 0, 2]]
