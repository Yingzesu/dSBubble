(* ::Package:: *)

(* ::Title:: *)
(* B 类单-Heaviside top sector 与 delta subsector 的完整 tq-IBP *)

(* ::Text:: *)
(*
  本文件只定义积分族、IBP、对称性、seed/target 生成和 Kira 导出工具；
  具体 seed 范围由 ibp_Btheta_delta_test.wl 与
  ibp_Btheta_delta_mastercheck.wl 设置。

  取 sigma=+1 的单分支

    exp[i (k1-q-k) tau1 + i (k2+q+k) tau2] theta(tau1-tau2),

  其中 q=|q|, k=|q+ks|, ks2=|ks|^2。sigma=-1 的分支可由
  k1<->k2, tau1<->tau2，或把 $BThetaSign 改成 -1 后重新生成得到。

  为保证 tau=0 端点的时间 IBP，可将实际时间幂写成

    nu1 = a1 + rho1,   nu2 = a2 + rho2,

  先在 Re[nu_i] 足够大的区域推导，再亚纯延拓到所需的整数 a_i。
  rho1,rho2 在整个约化过程中保持为独立符号，不能提前置零。

  为去掉 IBP 系数中的显式虚数单位，程序中的形式积分定义为

    BTop[a1,a2,b1,b2] = i^(a1+a2) I_+[a1,a2,b1,b2],
    BDelta[n,b1,b2]   = i^(n-1)   I_delta[n,b1,b2].

  delta 接触项中 n=a1+a2，实际总时间幂为 n+rho1+rho2。
*)


(* ::Chapter:: *)
(* 初始化 *)


ClearAll[
  BTop, BDelta, Tuserweight,
  d, ks2, k1, k2, rho1, rho2,
  $BThetaSign,
  bTopTimeIBP, bTopTotalTimeIBP, bDeltaTimeIBP,
  bTopMomIBP, bDeltaMomIBP,
  bCanonicalize, bZeroRules, bCleanEquations,
  bSeedList, bSeedTopRect, bSeedDeltaRect, bSeedAllRect,
  bTargetTopRect, bTargetDeltaRect,
  bSortKey, bIntegralCases,
  bWriteKiraEquations, bWriteKiraList, ExportBThetaDeltaSystem,
  bReadMasterWeights, bReadMasters,
  bConsistencyChecks
];

$BThetaSign = 1;


(* ::Chapter:: *)
(* 带 regulator 的时间 IBP *)


(* tau1-IBP：

   0 = -(a1+rho1) T[a1-1,a2,b1,b2]
       + k1 T[a1,a2,b1,b2]
       - sigma T[a1,a2,b1-1,b2]
       - sigma T[a1,a2,b1,b2-1]
       + sigma C[a1+a2,b1,b2].

   这里已经使用上面的 i 相位重标度。 *)
bTopTimeIBP[expr_BTop, 1] := Module[
  {a1 = expr[[1]], a2 = expr[[2]], b1 = expr[[3]], b2 = expr[[4]], s = $BThetaSign},
  -(a1 + rho1) BTop[a1 - 1, a2, b1, b2]
  + k1 expr
  - s BTop[a1, a2, b1 - 1, b2]
  - s BTop[a1, a2, b1, b2 - 1]
  + s BDelta[a1 + a2, b1, b2]
];

(* tau2-IBP：delta 项和内部能量移位项的符号与 tau1-IBP 相反。 *)
bTopTimeIBP[expr_BTop, 2] := Module[
  {a1 = expr[[1]], a2 = expr[[2]], b1 = expr[[3]], b2 = expr[[4]], s = $BThetaSign},
  -(a2 + rho2) BTop[a1, a2 - 1, b1, b2]
  + k2 expr
  + s BTop[a1, a2, b1 - 1, b2]
  + s BTop[a1, a2, b1, b2 - 1]
  - s BDelta[a1 + a2, b1, b2]
];

(* 两条时间 IBP 之和。它不独立，仅用于检查：内部能量和 delta 都应消失。 *)
bTopTotalTimeIBP[expr_BTop] := Module[
  {a1 = expr[[1]], a2 = expr[[2]], b1 = expr[[3]], b2 = expr[[4]]},
  -(a1 + rho1) BTop[a1 - 1, a2, b1, b2]
  -(a2 + rho2) BTop[a1, a2 - 1, b1, b2]
  +(k1 + k2) expr
];

(* delta subsector 只有一个总时间变量。 *)
bDeltaTimeIBP[expr_BDelta] := Module[
  {n = expr[[1]], b1 = expr[[2]], b2 = expr[[3]]},
  -(n + rho1 + rho2) BDelta[n - 1, b1, b2]
  +(k1 + k2) expr
];


(* ::Chapter:: *)
(* 动量 IBP *)


(*
  记 p 为 loop vector，l=p+ks，q=|p|，k=|l|。

  第一条使用 d/dp_mu (p_mu ...)。指数相位的动量导数为

    i sigma (tau2-tau1) d(q+k)/dp_mu.

  在相位重标度后

    i (tau2-tau1) -> T[a1+1,a2]-T[a1,a2+1].
*)
bTopMomIBP[expr_BTop, 1] := Module[
  {a1 = expr[[1]], a2 = expr[[2]], b1 = expr[[3]], b2 = expr[[4]], s = $BThetaSign,
   phaseA1, phaseA2},

  phaseA1 =
      BTop[a1 + 1, a2, b1 - 1, b2]
    + 1/2 BTop[a1 + 1, a2, b1 - 2, b2 + 1]
    + 1/2 BTop[a1 + 1, a2, b1, b2 - 1]
    - ks2/2 BTop[a1 + 1, a2, b1, b2 + 1];

  phaseA2 =
      BTop[a1, a2 + 1, b1 - 1, b2]
    + 1/2 BTop[a1, a2 + 1, b1 - 2, b2 + 1]
    + 1/2 BTop[a1, a2 + 1, b1, b2 - 1]
    - ks2/2 BTop[a1, a2 + 1, b1, b2 + 1];

  -b2/2 BTop[a1, a2, b1 - 2, b2 + 2]
  +(d - b1 - b2/2) expr
  +b2 ks2/2 BTop[a1, a2, b1, b2 + 2]
  +s (phaseA1 - phaseA2)
];

(* 第二条使用 d/dp_mu ((p+ks)_mu ...)。 *)
bTopMomIBP[expr_BTop, 2] := Module[
  {a1 = expr[[1]], a2 = expr[[2]], b1 = expr[[3]], b2 = expr[[4]], s = $BThetaSign,
   phaseA1, phaseA2},

  phaseA1 =
      1/2 BTop[a1 + 1, a2, b1 - 1, b2]
    + 1/2 BTop[a1 + 1, a2, b1 + 1, b2 - 2]
    - ks2/2 BTop[a1 + 1, a2, b1 + 1, b2]
    + BTop[a1 + 1, a2, b1, b2 - 1];

  phaseA2 =
      1/2 BTop[a1, a2 + 1, b1 - 1, b2]
    + 1/2 BTop[a1, a2 + 1, b1 + 1, b2 - 2]
    - ks2/2 BTop[a1, a2 + 1, b1 + 1, b2]
    + BTop[a1, a2 + 1, b1, b2 - 1];

  +(d - b2 - b1/2) expr
  -b1/2 BTop[a1, a2, b1 + 2, b2 - 2]
  +b1 ks2/2 BTop[a1, a2, b1 + 2, b2]
  +s (phaseA1 - phaseA2)
];

(* delta 相位只含 k1+k2，不依赖 loop momentum，因此是标准 massless bubble IBP。 *)
bDeltaMomIBP[expr_BDelta, 1] := Module[
  {n = expr[[1]], b1 = expr[[2]], b2 = expr[[3]]},
  -b2/2 BDelta[n, b1 - 2, b2 + 2]
  +(d - b1 - b2/2) expr
  +b2 ks2/2 BDelta[n, b1, b2 + 2]
];

bDeltaMomIBP[expr_BDelta, 2] := Module[
  {n = expr[[1]], b1 = expr[[2]], b2 = expr[[3]]},
  +(d - b2 - b1/2) expr
  -b1/2 BDelta[n, b1 + 2, b2 - 2]
  +b1 ks2/2 BDelta[n, b1 + 2, b2]
];


(* ::Chapter:: *)
(* 对称性、零 sector 与一致性检查 *)


(* p -> -p-ks 交换 q 与 k；top 相位只依赖 q+k，所以两类积分都对称。 *)
bCanonicalize[expr_] := expr /. {
  BTop[a1_, a2_, b1_, b2_] :>
    If[OrderedQ[{b1, b2}], BTop[a1, a2, b1, b2], BTop[a1, a2, b2, b1]],
  BDelta[n_, b1_, b2_] :>
    If[OrderedQ[{b1, b2}], BDelta[n, b1, b2], BDelta[n, b2, b1]]
};

(* 保守的无尺度规则：delta 动量 bubble 在恰好 pinched 掉一个非负幂分母时无尺度。
   对负指标（非多项式模长 numerator）不作额外假设。 *)
bZeroRules = {
  BDelta[n_, b1_Integer, b2_Integer] /;
      b1 >= 0 && b2 >= 0 && (b1 == 0 || b2 == 0) :> 0
};

bCleanEquations[eqs_] := Module[{out},
  out = Flatten[{eqs}] /. bZeroRules;
  out = bCanonicalize[out];
  out = Expand[out] // DeleteDuplicates // Complement[#, {0}] &;
  out
];

(* 自动检查：两条时间 IBP 的和、q<->k 下两条动量 IBP都必须一致。 *)
bConsistencyChecks[] := Module[
  {top = BTop[aa1, aa2, bb1, bb2], del = BDelta[nn, bb1, bb2],
   topMom2Swapped, deltaMom2Swapped, checks},
  topMom2Swapped =
    bTopMomIBP[BTop[aa1, aa2, bb2, bb1], 2] /.
      BTop[x_, y_, u_, v_] :> BTop[x, y, v, u];
  deltaMom2Swapped =
    bDeltaMomIBP[BDelta[nn, bb2, bb1], 2] /.
      BDelta[x_, u_, v_] :> BDelta[x, v, u];
  checks = <|
    "TimeSum" ->
      TrueQ[Expand[bTopTimeIBP[top, 1] + bTopTimeIBP[top, 2] - bTopTotalTimeIBP[top]] === 0],
    "TopMomentumSymmetry" ->
      TrueQ[Expand[bTopMomIBP[top, 1] - topMom2Swapped] === 0],
    "DeltaMomentumSymmetry" ->
      TrueQ[Expand[bDeltaMomIBP[del, 1] - deltaMom2Swapped] === 0]
  |>;
  checks
];


(* ::Chapter:: *)
(* Seed 与 target 生成 *)


bSeedList[x_List] := x;
bSeedList[x_] := {x};

bSeedTopRect[a1s_, a2s_, b1s_, b2s_] := Module[{eqs, int},
  eqs = Flatten@Table[
    int = BTop[a1, a2, b1, b2];
    {
      bTopTimeIBP[int, 1],
      bTopTimeIBP[int, 2],
      bTopMomIBP[int, 1],
      bTopMomIBP[int, 2]
    },
    {a1, bSeedList[a1s]}, {a2, bSeedList[a2s]},
    {b1, bSeedList[b1s]}, {b2, bSeedList[b2s]}
  ];
  bCleanEquations[eqs]
];

bSeedDeltaRect[ns_, b1s_, b2s_] := Module[{eqs, int},
  eqs = Flatten@Table[
    int = BDelta[n, b1, b2];
    {
      bDeltaTimeIBP[int],
      bDeltaMomIBP[int, 1],
      bDeltaMomIBP[int, 2]
    },
    {n, bSeedList[ns]}, {b1, bSeedList[b1s]}, {b2, bSeedList[b2s]}
  ];
  bCleanEquations[eqs]
];

bSeedAllRect[a1s_, a2s_, ns_, b1s_, b2s_] :=
  bCleanEquations@Join[
    bSeedTopRect[a1s, a2s, b1s, b2s],
    bSeedDeltaRect[ns, b1s, b2s]
  ];

bTargetTopRect[a1s_, a2s_, b1s_, b2s_] :=
  DeleteDuplicates@bCanonicalize@Flatten@Table[
    BTop[a1, a2, b1, b2],
    {a1, bSeedList[a1s]}, {a2, bSeedList[a2s]},
    {b1, bSeedList[b1s]}, {b2, bSeedList[b2s]}
  ];

bTargetDeltaRect[ns_, b1s_, b2s_] :=
  DeleteDuplicates@bCanonicalize@Flatten@Table[
    BDelta[n, b1, b2],
    {n, bSeedList[ns]}, {b1, bSeedList[b1s]}, {b2, bSeedList[b2s]}
  ] /. bZeroRules // DeleteCases[0];


(* ::Chapter:: *)
(* Kira 排序：delta subsector 始终排在 top sector 前面 *)


bSortKey[BDelta[n_Integer, b1_Integer, b2_Integer]] := {
  0,
  Abs[n] + Abs[b1] + Abs[b2],
  If[b1 < 0 || b2 < 0, 1, 0],
  Abs[n], Abs[b1] + Abs[b2], Abs[b1], Abs[b2],
  n, b1, b2
};

bSortKey[BTop[a1_Integer, a2_Integer, b1_Integer, b2_Integer]] := {
  1,
  Abs[a1] + Abs[a2] + Abs[b1] + Abs[b2],
  If[b1 < 0 || b2 < 0, 1, 0],
  Abs[a1] + Abs[a2], Abs[b1] + Abs[b2],
  Abs[a1], Abs[a2], Abs[b1], Abs[b2],
  a1, a2, b1, b2
};

bSortKey[x_] := {Infinity, x};

bIntegralCases[expr_] := Cases[expr, (_BTop | _BDelta), Infinity];


(* ::Chapter:: *)
(* Kira 导出与结果读取 *)


bWriteKiraEquations[file_String, equations_, repToNum_] := Module[
  {stream, ints, weights, line},
  stream = OpenWrite[file];
  Do[
    ints = DeleteDuplicates[bIntegralCases[eq]];
    weights = ints /. repToNum /. Tuserweight[j_] :> j;
    line = StringJoin@Table[
      ToString[weights[[j]], InputForm] <> "*(" <>
      StringReplace[
        ToString[Factor[Coefficient[eq, ints[[j]]]], InputForm],
        Whitespace -> ""
      ] <> ")\n",
      {j, Length[ints]}
    ];
    WriteString[stream, line <> "\n"],
    {eq, equations}
  ];
  Close[stream];
];

bWriteKiraList[file_String, weights_List] := Module[{stream},
  stream = OpenWrite[file];
  Scan[(WriteString[stream, ToString[#, InputForm] <> "\n"]) &, weights];
  Close[stream];
];

Options[ExportBThetaDeltaSystem] = {
  "ReductionMode" -> "FireFly",
  "Parallel" -> 10,
  "Settings" -> <||>
};

ExportBThetaDeltaSystem[
    dir_String,
    equationsIn_,
    topTargetsIn_,
    deltaTargetsIn_,
    OptionsPattern[]
  ] := Module[
  {equations, topTargets, deltaTargets, allTargets, vars,
   repFromNum, repToNum, orderedTable,
   topWeights, deltaWeights, allWeights,
   jobsText, runText, mode, parallel, settings},

  equations = bCleanEquations[equationsIn];
  topTargets = DeleteDuplicates[bCanonicalize[Flatten[{topTargetsIn}]]];
  deltaTargets = DeleteDuplicates[bCanonicalize[Flatten[{deltaTargetsIn}]] /. bZeroRules] // DeleteCases[0];
  allTargets = DeleteDuplicates@Join[deltaTargets, topTargets];

  If[!DirectoryQ[dir], CreateDirectory[dir, CreateIntermediateDirectories -> True]];
  If[!DirectoryQ[FileNameJoin[{dir, "userSystem"}]],
    CreateDirectory[FileNameJoin[{dir, "userSystem"}], CreateIntermediateDirectories -> True]
  ];
  If[!DirectoryQ[FileNameJoin[{dir, "result"}]],
    CreateDirectory[FileNameJoin[{dir, "result"}], CreateIntermediateDirectories -> True]
  ];

  vars = DeleteDuplicates@Join[
    DeleteDuplicates[bIntegralCases[equations]],
    allTargets
  ];
  vars = SortBy[vars, bSortKey];

  repFromNum = Table[Tuserweight[j] -> vars[[j]], {j, Length[vars]}];
  repToNum = Table[vars[[j]] -> Tuserweight[j], {j, Length[vars]}];
  orderedTable = Table[{j, vars[[j]], bSortKey[vars[[j]]]}, {j, Length[vars]}];

  deltaWeights = Sort[deltaTargets /. repToNum /. Tuserweight[j_] :> j];
  topWeights = Sort[topTargets /. repToNum /. Tuserweight[j_] :> j];
  allWeights = Join[deltaWeights, topWeights] // DeleteDuplicates;

  Export[FileNameJoin[{dir, "result", "repkira2BTheta.m"}], repFromNum];
  Export[FileNameJoin[{dir, "result", "repBTheta2num.m"}], repToNum];
  Export[FileNameJoin[{dir, "result", "orderedBThetaTable.m"}], orderedTable];
  Export[FileNameJoin[{dir, "result", "targetBTop.m"}], topTargets];
  Export[FileNameJoin[{dir, "result", "targetBDelta.m"}], deltaTargets];
  Export[FileNameJoin[{dir, "result", "targetWeightsTop.m"}], topWeights];
  Export[FileNameJoin[{dir, "result", "targetWeightsDelta.m"}], deltaWeights];
  Export[FileNameJoin[{dir, "result", "targetWeights.m"}], allWeights];

  Export[
    FileNameJoin[{dir, "result", "orderedBThetaTable.txt"}],
    StringRiffle[
      (ToString[#[[1]]] <> " -> " <> ToString[#[[2]], InputForm] <>
       "    key = " <> ToString[#[[3]], InputForm]) & /@ orderedTable,
      "\n"
    ],
    "String"
  ];

  settings = Join[
    <|
      "Sign" -> $BThetaSign,
      "Equations" -> Length[equations],
      "Integrals" -> Length[vars],
      "DeltaTargets" -> Length[deltaWeights],
      "TopTargets" -> Length[topWeights],
      "ConsistencyChecks" -> bConsistencyChecks[]
    |>,
    OptionValue["Settings"]
  ];
  Export[FileNameJoin[{dir, "result", "settings_BTheta.m"}], settings];

  bWriteKiraList[FileNameJoin[{dir, "list"}], allWeights];
  bWriteKiraEquations[
    FileNameJoin[{dir, "userSystem", "ibp.kira"}],
    equations,
    repToNum
  ];

  mode = OptionValue["ReductionMode"];
  parallel = OptionValue["Parallel"];
  jobsText = Which[
    mode === "MastersOnly",
    "jobs:\n" <>
    "  - reduce_user_defined_system:\n" <>
    "      input_system: {files: [\"userSystem\"], config: false}\n" <>
    "      select_integrals:\n" <>
    "        select_mandatory_list:\n" <>
    "          - [list]\n" <>
    "      run_initiate: true\n",

    mode === "FireFly",
    "jobs:\n" <>
    "  - reduce_user_defined_system:\n" <>
    "      input_system: {files: [\"userSystem\"], config: false}\n" <>
    "      select_integrals:\n" <>
    "        select_mandatory_list:\n" <>
    "          - [list]\n" <>
    "      run_initiate: true\n" <>
    "      run_firefly: true\n" <>
    "  - kira2math:\n" <>
    "      target:\n" <>
    "       - [list]\n",

    True,
    "jobs:\n" <>
    "  - reduce_user_defined_system:\n" <>
    "      input_system: {files: [\"userSystem\"], config: false}\n" <>
    "      select_integrals:\n" <>
    "        select_mandatory_list:\n" <>
    "          - [list]\n" <>
    "      run_initiate: true\n" <>
    "      run_triangular: true\n" <>
    "      run_back_substitution: true\n" <>
    "  - kira2math:\n" <>
    "      target:\n" <>
    "       - [list]\n"
  ];
  Export[FileNameJoin[{dir, "jobs.yaml"}], jobsText, "String"];

  runText =
    "rm -f kira.log firefly.log\n" <>
    "rm -rf results tmp sectormappings firefly_saves ff_save\n" <>
    "${KIRA_BIN:-kira} --parallel=${KIRA_PARALLEL:-" <> ToString[parallel] <> "} jobs.yaml\n";
  Export[FileNameJoin[{dir, "run.sh"}], runText, "String"];

  settings
];

bReadMasterWeights[file_String] := Module[{text},
  If[!FileExistsQ[file], Return[{}]];
  text = Import[file, "Text"];
  StringCases[
    text,
    StartOfLine ~~ WhitespaceCharacter ... ~~ n : DigitCharacter .. ~~
      WhitespaceCharacter ... ~~ "#" ~~ Except["\n"] ... :> ToExpression[n]
  ]
];

bReadMasters[dir_String, which_: "masters.final"] := Module[
  {mapFile, masterFile, rules, weights},
  mapFile = FileNameJoin[{dir, "result", "repkira2BTheta.m"}];
  masterFile = FileNameJoin[{dir, "results", "Tuserweight", which}];
  If[!FileExistsQ[mapFile] || !FileExistsQ[masterFile], Return[$Failed]];
  rules = Get[mapFile];
  weights = bReadMasterWeights[masterFile];
  <|
    "Count" -> Length[weights],
    "Weights" -> weights,
    "Integrals" -> (Tuserweight /@ weights /. rules),
    "File" -> masterFile
  |>
];
