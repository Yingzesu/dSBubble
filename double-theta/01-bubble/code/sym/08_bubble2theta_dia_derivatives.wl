(* ::Package:: *)
(* 08_bubble2theta_dia_derivatives.wl —— sym 线（E1==E2 对角折入双 theta 无质量
   bubble）导数关系展开，步骤 2 闭环判定的第一步。generic 线的对应脚本＝
   generic/02_numeric_de/0201_derivative_relations.wl。

   用途：对输入文件给出的 J 积分清单（已规范化的具体指标形式），用公开 API ds[]
   展开对 ss11 与 E1、E2 的导数，得到符号系数的 J 线性组合；同时给出数值点的精确
   有理系数实部/虚部（I 只出现在 E1=-3 I/5、E2=-3 I/5 代入），供
   10_bubble2theta_dia_de_matrix.py 做 ratracer 数值约化与 DE 装配。

   宿主与 07_bubble2theta_dia_de_export.wl 逐字一致（conv_vertex 顶点交换规范化、
   parityConstraints {}、两顶点外能 E1/E2、调节子点 eps=1/13、delta=7 →
   dim=37/13、alpha1=alpha2=7/13、beta1=beta2=0），故 ds[] 的后代与 stage 的
   integral_map 同一规范形。数值点＝认证 pt1 的对角切片：ss11=17/7、
   E1=-I*ie1=-3 I/5、E2=-I*ie2=-3 I/5（backend 名 {ie1,ie2,dsc3}）。
   输入：环境变量 B2T_DERIV_INPUT（每行一个 J 的 InputForm，必须为具体整数指标）。
   输出：B2T_DERIV_TSV：inputIdx, var, jCanonical(descendant), coeffSymbolic,
   coeffRe, coeffIm, status（ok / notNumeric / failed / noJTerm）。
   注意：descendant 落在包络外不算错误（由 10 号端对照 integral_map 标记）。
   退出码：0 成功；1 初始化失败；2 输入/输出路径缺失或输入行不是 J。
   UTF-8（经 run_08_deriv.wl ASCII runner 调用）。 *)


(* ::Chapter:: *)
(*路径配置与包加载*)

(* 任务根＝本脚本上溯 4 级（01-bubble/code/sym/）；接统一路径配置。 *)
Get[FileNameJoin[{DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]], "common", "paths.wl"}]];
projectRoot = P["PROJECT_ROOT"];
packageDir  = P["PACKAGE_DIR"];
$HistoryLength = 0;
If[! MemberQ[$Path, packageDir], PrependTo[$Path, packageDir]];
Needs["dSIBP`"];


(* ::Chapter:: *)
(*caseInput（与 07 导出同宿主：顶点交换折入）*)


(* ::Section::Closed:: *)
(*拓扑与规范设置*)
masslessLineSpec[lineId_Integer, mom_] :=
  <|"id" -> lineId, "endpoints" -> {v1, v2}, "momentum" -> mom,
    "massType" -> "massless"|>;

(* 顶点折入规则（04/07 同款）：theta 折层由 026 包内置，本文件贡献顶点交换
   规范化（a 升序＋符号 (-1)^(n1+n2)、a1==a2 奇消零）。 *)
Get[FileNameJoin[{projectRoot, "01-bubble", "test", "singletheta_st_conv_vertex.wl"}]];
Print["[08dia] conv_vertex 规则载入：", Length[singlethetaStVertexRules],
  " 条（E1==E2 切片专用）"];

caseInput = <|
   "name" -> "bubble2thetaTwoE",
   "vertices" -> {
     <|"id" -> v1, "vertexType" -> "+", "externalLegEnergy" -> E1|>,
     <|"id" -> v2, "vertexType" -> "+", "externalLegEnergy" -> E2|>},
   "lines" -> {masslessLineSpec[1, q], masslessLineSpec[2, q - k]},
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

context = DSInit[caseInput, WriteInitializationFiles -> False,
   GenerateDerivativeMetadata -> False];
If[Lookup[context, "status", "missing"] =!= "initialized",
  Print["[08dia] DSInit 失败: ", Lookup[context, "status", "missing"]];
  Exit[1]];


(* ::Chapter:: *)
(*输入清单读取与校验*)


(* ::Section::Closed:: *)
(*逐行解析*)
(* 输入应为具体整数指标的 J 形式（直接取自 masters_t3.tsv 的 jkey 列，已是
   conv_vertex 规范形）；非 J 头的行直接报错退出，避免把 seed association 之类
   喂给 ds。ds[] 带 context（含 symmetryRules），后代同为规范形。 *)
inputFile = Environment["B2T_DERIV_INPUT"];
If[inputFile === $Failed || ! FileExistsQ[inputFile],
  Print["[08dia] 失败：B2T_DERIV_INPUT 未设或文件不存在: ", inputFile];
  Exit[2]];

inputLines = Select[StringSplit[Import[inputFile, "Text"], "\n"], StringLength[#] > 0 &];
inputInts = ToExpression /@ inputLines;
badIdx = Select[Range[Length[inputInts]], Head[inputInts[[#]]] =!= J &];
If[badIdx =!= {},
  Print["[08dia] 失败：以下输入行不是 J 积分: ", badIdx];
  Exit[2]];
Print["[08dia] 输入清单: ", Length[inputInts], " 个积分（来自 ", inputFile, "）"];


(* ::Chapter:: *)
(*ds 导数展开与系数数值化*)


(* ::Section::Closed:: *)
(*数值代入与系数抽取*)
(* Numeric point matches script 07's diagonal probe: dim=37/13,
   alpha1=alpha2=7/13, beta1=beta2=0, ss11=17/7, E1=E2=-3 I/5. *)
numericRules = {dim -> 37/13, alpha1 -> 7/13, alpha2 -> 7/13,
   beta1 -> 0, beta2 -> 0, ss11 -> 17/7, E1 -> -3 I/5, E2 -> -3 I/5};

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
  Print["[08dia] 失败：未设 B2T_DERIV_TSV 输出路径。"];
  Exit[2]];

outRows = {};
Do[
  int = inputInts[[idx]];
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
        AppendTo[outRows, {idx, ToString[var], ToString[InputForm[jpart]],
          ToString[InputForm[coeff]], re, im, st}];
        ]
       ) &,
     derivTerms[res]];
    ,
    {var, {ss11, E1, E2}}];
  If[Mod[idx, 20] == 0, Print["[08dia] 进度 ", idx, "/", Length[inputInts]]];
  , {idx, Length[inputInts]}];

Export[outTsv, StringRiffle[#, "\t"] & /@ outRows, "Table"];
Print["[08dia] 导数展开完成：", Length[outRows], " 行 -> ", outTsv];
Exit[0]
