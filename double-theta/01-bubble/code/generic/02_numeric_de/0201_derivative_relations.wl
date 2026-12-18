(* ::Package:: *)
(* 0201_derivative_relations.wl —— 双 theta 无质量 bubble 导数关系展开（#9 封闭性判定第一步）。
   用途：对输入文件给出的 J 积分清单（已规范化的具体指标形式），用公开 API ds[]
   展开对 ss11 与 P1、P2 的导数，得到符号系数的 J 线性组合；同时给出探针数值点的
   精确有理系数实部/虚部（Q 网格，I 只出现在 P1=-23 I/9、P2=-29 I/11 代入），供 09 脚本做
   ratracer 数值约化与封闭子空间迭代。
   Convention: B2T_EGEN=1 lineage only (diagonal lineage retired); derivative
   variables {ss11, P1, P2}; no envelope needed (ds does not scan).
   B2T_EGEN=1：general 双外能谱系（M1-GE 主线）——顶点外能 P1、P2 独立。
   B2T_SYM=linesym（缺省，2026-11-01 线交换对称纪元）：加载
   bubble2theta_line_sym.wl 作 symmetryRules、canonicalizeJ 过同组规则（幂等）、
   探针＝对称幂次零点 alpha1=alpha2=7/13、beta1=beta2=0（与 0200 的 linesym
   模式及 01_numeric_lsym stage 同口径，须配 B2T_PARITY=none）。
   B2T_SYM=none＝退役的无对称宿主（canonicalizeJ 恒等、非对称探针），仅对照。
   B2T_PARITY=ee/oo/none selects the parity block, verbatim from script 01.
   数值点（EGEN linesym）：dim=37/13、alpha1=alpha2=7/13、beta1=beta2=0，
   ss11=17/7, P1=-I*ip1=-23 I/9, P2=-I*ip2=-29 I/11
   （backend 名 {ip1,ip2,dsc3}，与 01_numeric_lsym 的 summary.txt 一致）。
   输入：环境变量 B2T_DERIV_INPUT（每行一个 J 的 InputForm，必须为具体整数指标）。
   旋钮：B2T_PROBE_DIM 只改探针的 dim（缺省 37/13，即 ε=1/13）；ε 标度检验
   （步骤 3/4 的 dlog 判定）用它换第二个 dim 重展开，其余参数与数值点不动。
   输出：B2T_DERIV_TSV：inputIdx, var, jCanonical(descendant), coeffSymbolic,
   coeffRe, coeffIm, status（ok / notNumeric / failed / noJTerm）。
   注意：descendant 落在包络外不算错误（由 09 端对照 integral_map 标记）。 *)

(* 任务根＝本脚本上溯 4 级（01-bubble/code/generic/02_numeric_de/）；接统一路径配置。 *)
Get[FileNameJoin[{DirectoryName[DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]]], "common", "paths.wl"}]];
projectRoot = P["PROJECT_ROOT"];
packageDir  = P["PACKAGE_DIR"];
If[! MemberQ[$Path, packageDir], PrependTo[$Path, packageDir]];
Needs["dSIBP`"];

(* 对角谱系已退役（现役对角链 = 01-bubble/test/singletheta_st_03/04 +
   01-bubble/code/sym/01-03）。线交换对称在对称幂次零点（alpha1=alpha2、
   beta1=beta2=0）下成立（bubble2theta_line_sym.wl；2026-11-01 认证纪元；
   旧「交换已全部证伪」只适用于不对称 beta 探针，证伪记录在该文件首部）。 *)
eGenQ = Environment["B2T_EGEN"] === "1";
If[! eGenQ,
  Print["[08] 对角谱系已退役：设 B2T_EGEN=1，或改走 singletheta_st_03_de.wl"];
  Exit[1]];
parityMode = Environment["B2T_PARITY"];
If[! StringQ[parityMode], parityMode = ""];
If[parityMode === "", parityMode = "ee"];
If[! MemberQ[{"ee", "oo", "none"}, parityMode],
  Print["[08] B2T_PARITY 只支持 ee/oo/none，当前: ", parityMode]; Exit[1]];
parityRemainder = If[parityMode === "oo", 1, 0];

(* B2T_SYM=linesym（缺省）：线交换 symmetryRules＋对称幂次零点探针；none＝退役
   无对称宿主。lsym 认证 stage（01_numeric_lsym）在 parity none 下导出，
   故 linesym 模式强制 B2T_PARITY=none，口径与 stage 一致。 *)
symMode = Environment["B2T_SYM"];
If[! StringQ[symMode] || symMode === "", symMode = "linesym"];
If[! MemberQ[{"linesym", "none"}, symMode],
  Print["[0201] B2T_SYM 只支持 linesym/none，当前: ", symMode]; Exit[1]];
lineSymQ = symMode === "linesym";
If[lineSymQ && parityMode =!= "none",
  Print["[0201] B2T_SYM=linesym 须配 B2T_PARITY=none（认证 stage 口径）"];
  Exit[1]];
If[lineSymQ,
  Get[P["RULE_LINE_SYM"]];
  symmetryRulesValue = bubble2thetaLineSymRules,
  symmetryRulesValue = {}];
Print["[0201] B2T_SYM=", symMode];


(* ::Chapter:: *)
(*caseInput（与 01 脚本 B2T_EGEN 分支一致）*)


(* ::Section::Closed:: *)
(*拓扑与规范设置*)
masslessLineSpec[lineId_Integer, mom_] :=
  <|"id" -> lineId, "endpoints" -> {v1, v2}, "momentum" -> mom,
    "massType" -> "massless"|>;
caseInput = <|
   "name" -> "bubble2thetaMassless",
   "vertices" -> {
     <|"id" -> v1, "vertexType" -> "+",
       "externalLegEnergy" -> P1|>,
     <|"id" -> v2, "vertexType" -> "+",
       "externalLegEnergy" -> P2|>},
   "lines" -> {masslessLineSpec[1, q], masslessLineSpec[2, q - k]},
   "loopMomenta" -> {q},
   "loopExternalMomenta" -> {k},
   "independentExternalMomenta" -> {},
   "ibpMode" -> "full",
   "ispData" -> {},
   "zeroPointRules" -> {a0[v1] -> alpha1, a0[v2] -> alpha2,
     b0[1] -> beta1, b0[2] -> beta2},
   "symmetryRules" -> symmetryRulesValue,
   "parityConstraints" -> If[parityMode === "none", {},
     {b[1] + n[1, 1] + n[1, 2] -> parityRemainder,
      b[2] + n[2, 1] + n[2, 2] -> parityRemainder}]
   |>;

context = DSInit[caseInput, WriteInitializationFiles -> False,
   GenerateDerivativeMetadata -> False];
If[Lookup[context, "status", "missing"] =!= "initialized",
  Print["[08] DSInit 失败: ", Lookup[context, "status", "missing"]];
  Exit[1]
  ];


(* ::Chapter:: *)
(*输入清单读取与校验*)


(* ::Section::Closed:: *)
(*逐行解析并规范化*)
(* 输入应为具体整数指标的 J 形式；过 symmetryRules 规范化（幂等），
   非 J 头的行直接报错退出，避免把 seed association 之类喂给 ds。 *)
inputFile = Environment["B2T_DERIV_INPUT"];
If[inputFile === $Failed || ! FileExistsQ[inputFile],
  Print["[08] 失败：B2T_DERIV_INPUT 未设或文件不存在: ", inputFile];
  Exit[2]
  ];

(* linesym：输入过线交换规则规范化（幂等——认证基与 stage integral_map 已是
   规范形，此步防御非规范输入）；none：恒等（输入必须已是规范形——
   直接取自 stage 的 integral_map）。 *)
canonicalizeJ[int_] := If[lineSymQ, int /. bubble2thetaLineSymRules, int];
inputLines = Select[StringSplit[Import[inputFile, "Text"], "\n"], StringLength[#] > 0 &];
inputInts = ToExpression /@ inputLines;
badIdx = Select[Range[Length[inputInts]],
   Head[canonicalizeJ[inputInts[[#]]]] =!= J && ! TrueQ[canonicalizeJ[inputInts[[#]]] === 0] &];
If[badIdx =!= {},
  Print["[08] 失败：以下输入行不是（规范后不为 0 的）J 积分: ", badIdx];
  Exit[2]
  ];
inputCanon = canonicalizeJ /@ inputInts;
Print["[08] 输入清单: ", Length[inputCanon], " 个积分（来自 ", inputFile, "）"];


(* ::Chapter:: *)
(*ds 导数展开与系数数值化*)


(* ::Section::Closed:: *)
(*数值代入与系数抽取*)
(* Numeric point matches the stage probe (01_numeric_lsym): linesym＝
   dim=37/13, alpha1=alpha2=7/13, beta1=beta2=0, ss11=17/7,
   P1=-23 I/9, P2=-29 I/11; none＝dim=37/13, alpha1=7/13, alpha2=11/17,
   beta1=5/19, beta2=9/23.
   B2T_PROBE_DIM 只换 dim；B2T_PROBE_PHYS="<delta>,<eps>" 沿物理轨迹取整点
   （dim=3-2eps、alpha_i=delta*eps、beta_i=0），与 0200 同口径，理由见 0200 的
   探针注释。两者都由 b2t_de_matrix.py 随环境透传。 *)
probeDimEnv = Environment["B2T_PROBE_DIM"];
probeDim = If[StringQ[probeDimEnv] && StringLength[probeDimEnv] > 0,
   ToExpression[probeDimEnv], 37/13];
If[! (NumberQ[probeDim] && Im[probeDim] === 0),
  Print["[0201] B2T_PROBE_DIM 须为实数：", probeDimEnv]; Exit[1]];
{probeA1, probeA2, probeB1, probeB2} =
   If[lineSymQ, {7/13, 7/13, 0, 0}, {7/13, 11/17, 5/19, 9/23}];
physEnv = Environment["B2T_PROBE_PHYS"];
If[StringQ[physEnv] && StringLength[physEnv] > 0,
  physParts = ToExpression /@ StringSplit[physEnv, ","];
  If[! (Length[physParts] === 2 && (And @@ (NumberQ /@ physParts))),
   Print["[0201] B2T_PROBE_PHYS 须为 <delta>,<eps>：", physEnv]; Exit[1]];
  probeEps = physParts[[2]];
  probeDim = 3 - 2 probeEps;
  probeA1 = probeA2 = physParts[[1]]*probeEps;
  probeB1 = probeB2 = 0;
  Print["[0201] 物理轨迹探针 delta=", physParts[[1]], " eps=", probeEps,
   " -> dim=", probeDim, " alpha=", probeA1, " beta=0"]];
(* B2T_PROBE="<dim>,<alpha1>,<alpha2>,<beta1>,<beta2>" 优先级最高，诊断用，
   理由见 0200 同名旋钮注释。 *)
rawEnv = Environment["B2T_PROBE"];
If[StringQ[rawEnv] && StringLength[rawEnv] > 0,
  rawParts = ToExpression /@ StringSplit[rawEnv, ","];
  If[! (Length[rawParts] === 5 && (And @@ (NumberQ /@ rawParts))),
   Print["[0201] B2T_PROBE 须为 dim,alpha1,alpha2,beta1,beta2：", rawEnv]; Exit[1]];
  {probeDim, probeA1, probeA2, probeB1, probeB2} = rawParts;
  Print["[0201] 原始探针 dim=", probeDim, " alpha=", {probeA1, probeA2},
   " beta=", {probeB1, probeB2}]];
(* linesym 规则只在对称幂次零点下成立（同 0200 的校验）。 *)
If[lineSymQ && ! TrueQ[probeA1 === probeA2 && probeB1 === 0 && probeB2 === 0],
  Print["[0201] linesym 探针须 alpha1=alpha2、beta1=beta2=0，当前: ",
    {probeA1, probeA2, probeB1, probeB2}]; Exit[1]];
Print["[0201] probe dim = ", probeDim];
numericRules = {dim -> probeDim, alpha1 -> probeA1, alpha2 -> probeA2,
   beta1 -> probeB1, beta2 -> probeB2, ss11 -> 17/7,
   P1 -> -23 I/9, P2 -> -29 I/11};

numericValueOf[coeff_] := Module[{val = Together[Expand[coeff /. numericRules]]},
   If[NumericQ[Quiet[N[val]]],
    {ToString[InputForm[Re[val]]], ToString[InputForm[Im[val]]], "ok"},
    {"", "", "notNumeric"}]
   ];

(* 展开 ds 结果为项列表；0 或失败单独标记。 *)
derivTerms[expr_] := Module[{terms},
   If[Head[expr] =!= Plus, terms = {expr}, terms = List @@ expr];
   Select[terms, ! TrueQ[# === 0] &]
   ];

splitTerm[term_] := Module[{jpart = First@Cases[{term}, J[___], Infinity, 1]},
   If[jpart === Missing["NotFound"],
    {term, None}, {Expand[term/jpart], jpart}]
   ];


(* ::Section::Closed:: *)
(*主循环：逐积分 × 逐变量*)
outTsv = Environment["B2T_DERIV_TSV"];
If[outTsv === $Failed || StringLength[outTsv] == 0,
  Print["[08] 失败：未设 B2T_DERIV_TSV 输出路径。"];
  Exit[2]
  ];

outRows = {};
Do[
  int = inputCanon[[idx]];
  Do[
    res = Quiet@Check[ds[int, var, context], $Failed];
    If[res === $Failed || ! FreeQ[Hold[res], ds],
     AppendTo[outRows, {idx, ToString[var], "", "", "", "", "failed"}];
     Continue[]
     ];
    res = Expand[res];
    If[TrueQ[res === 0],
     AppendTo[outRows, {idx, ToString[var], "ZERO", "0", "0", "0", "ok"}];
     Continue[]
     ];
    Scan[
     (term = #;
       {coeff, jpart} = splitTerm[term];
       If[jpart === None,
        AppendTo[outRows, {idx, ToString[var], ToString[InputForm[term]],
          "1", "1", "0", "noJTerm"}];
        ,
        {re, im, st} = numericValueOf[coeff];
        (* descendant 键过 canonicalizeJ（linesym 下＝线交换规则，σ=+1 无符号
           相位，系数不变；none 下恒等），保证与 stage integral_map 可对上。 *)
        AppendTo[outRows, {idx, ToString[var],
          ToString[InputForm[canonicalizeJ[jpart]]],
          ToString[InputForm[coeff]], re, im, st}];
        ]
       ) &,
     derivTerms[res]];
    ,
    {var, {ss11, P1, P2}}];
  If[Mod[idx, 20] == 0, Print["[08] 进度 ", idx, "/", Length[inputCanon]]];
  , {idx, Length[inputCanon]}];

Export[outTsv, StringRiffle[#, "\t"] & /@ outRows, "Table"];
Print["[08] 导数展开完成：", Length[outRows], " 行 -> ", outTsv];
Exit[0]
