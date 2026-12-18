(* ::Package:: *)

(* Direct Kira system for the doubly regulated mixed-sign momentum family.

   Jm[n1,n2,b1,b2] = Integral[d^(3-2 ep) p,
     1/(D1^(n1+ep) D2^(n2+ep) q^b1 ell^b2)],

   D1 = k1+q+ell,  D2 = k2+q+ell,  K^2 = ks2.

   This workspace is deliberately independent of the old unregulated Jpm
   reduction and of the analytically continued sigma=+ Jp reduction. *)

ClearAll["Global`*"];

taskDir = DirectoryName[$InputFileName];
SetDirectory[taskDir];

ClearAll[
  Jm, Tuserweight, ep, d, k1, k2, ks2, K,
  shiftJm, momIBPJm, algRelJm, canonJm, jmSortKey,
  LJmSingle, LJm, dJmIntegral, dJm,
  exportKiraSystem
];

shiftJm[expr_Jm, deltas_List] := Jm @@ (List @@ expr + deltas);

momIBPJm[expr_Jm, 1] := Module[
  {
    n1 = expr[[1]], n2 = expr[[2]],
    b1 = expr[[3]], b2 = expr[[4]],
    alpha1, alpha2
  },
  alpha1 = n1 + ep;
  alpha2 = n2 + ep;
  (3 - 2 ep - b1 - b2/2) expr
  - b2/2 shiftJm[expr, {0, 0, -2, 2}]
  + b2 ks2/2 shiftJm[expr, {0, 0, 0, 2}]
  - alpha1 shiftJm[expr, {1, 0, -1, 0}]
  - alpha1/2 shiftJm[expr, {1, 0, -2, 1}]
  - alpha1/2 shiftJm[expr, {1, 0, 0, -1}]
  + alpha1 ks2/2 shiftJm[expr, {1, 0, 0, 1}]
  - alpha2 shiftJm[expr, {0, 1, -1, 0}]
  - alpha2/2 shiftJm[expr, {0, 1, -2, 1}]
  - alpha2/2 shiftJm[expr, {0, 1, 0, -1}]
  + alpha2 ks2/2 shiftJm[expr, {0, 1, 0, 1}]
];

momIBPJm[expr_Jm, 2] := Module[
  {
    n1 = expr[[1]], n2 = expr[[2]],
    b1 = expr[[3]], b2 = expr[[4]],
    alpha1, alpha2
  },
  alpha1 = n1 + ep;
  alpha2 = n2 + ep;
  (3 - 2 ep - b1/2 - b2) expr
  - b1/2 shiftJm[expr, {0, 0, 2, -2}]
  + b1 ks2/2 shiftJm[expr, {0, 0, 2, 0}]
  - alpha1 shiftJm[expr, {1, 0, 0, -1}]
  - alpha1/2 shiftJm[expr, {1, 0, -1, 0}]
  - alpha1/2 shiftJm[expr, {1, 0, 1, -2}]
  + alpha1 ks2/2 shiftJm[expr, {1, 0, 1, 0}]
  - alpha2 shiftJm[expr, {0, 1, 0, -1}]
  - alpha2/2 shiftJm[expr, {0, 1, -1, 0}]
  - alpha2/2 shiftJm[expr, {0, 1, 1, -2}]
  + alpha2 ks2/2 shiftJm[expr, {0, 1, 1, 0}]
];

(* D1-q-ell-k1=0, D2-q-ell-k2=0 and D1-D2-k1+k2=0. *)
algRelJm[expr_Jm, 1] := Module[
  {n1 = expr[[1]], n2 = expr[[2]], b1 = expr[[3]], b2 = expr[[4]]},
  Jm[n1 - 1, n2, b1, b2]
  - Jm[n1, n2, b1 - 1, b2]
  - Jm[n1, n2, b1, b2 - 1]
  - k1 expr
];

algRelJm[expr_Jm, 2] := Module[
  {n1 = expr[[1]], n2 = expr[[2]], b1 = expr[[3]], b2 = expr[[4]]},
  Jm[n1, n2 - 1, b1, b2]
  - Jm[n1, n2, b1 - 1, b2]
  - Jm[n1, n2, b1, b2 - 1]
  - k2 expr
];

algRelJm[expr_Jm, 3] := Module[
  {n1 = expr[[1]], n2 = expr[[2]], b1 = expr[[3]], b2 = expr[[4]]},
  Jm[n1 - 1, n2, b1, b2]
  - Jm[n1, n2 - 1, b1, b2]
  - (k1 - k2) expr
];

canonJm[expr_] := expr /. Jm[n1_, n2_, b1_, b2_] :>
  If[OrderedQ[{b1, b2}], Jm[n1, n2, b1, b2], Jm[n1, n2, b2, b1]];

jmSortKey[Jm[n1_Integer, n2_Integer, b1_Integer, b2_Integer]] := {
  Count[{n1, n2, b1, b2}, x_ /; x < 0],
  Total[Abs[{n1, n2, b1, b2}]],
  Total[Abs[{n1, n2}]],
  Total[Abs[{b1, b2}]],
  n1, n2, b1, b2
};

(* In u=q^2 and v=ell^2, the D -> D-2 recurrence uses
   L=d/du+d/dv.  Both energy denominators have the same sign here. *)
LJmSingle[n1_, n2_, b1_, b2_] := Expand[
  -(n1 + ep)/2 (
    Jm[n1 + 1, n2, b1 + 1, b2]
      + Jm[n1 + 1, n2, b1, b2 + 1]
  )
  -(n2 + ep)/2 (
    Jm[n1, n2 + 1, b1 + 1, b2]
      + Jm[n1, n2 + 1, b1, b2 + 1]
  )
  -b1/2 Jm[n1, n2, b1 + 2, b2]
  -b2/2 Jm[n1, n2, b1, b2 + 2]
];

LJm[expr_] := Module[{terms},
  terms = If[Head[Expand[expr]] === Plus, List @@ Expand[expr], {Expand[expr]}];
  Expand@Total[
    terms /. HoldPattern[(c_. Jm[n1_, n2_, b1_, b2_]) /; FreeQ[c, Jm]] :>
      c LJmSingle[n1, n2, b1, b2]
  ]
];

rootRootDminus2 = Jm[0, 0, 1, 1];
rootD1Dminus2 = (
  Jm[1, 0, -1, 1] + 2 Jm[1, 0, 0, 0]
    + Jm[1, 0, 1, -1] - K^2 Jm[1, 0, 1, 1]
);
rootD2Dminus2 = (
  Jm[0, 1, -1, 1] + 2 Jm[0, 1, 0, 0]
    + Jm[0, 1, 1, -1] - K^2 Jm[0, 1, 1, 1]
);
radialDminus2 = (
  Jm[0, 0, 0, 1] + 2 Jm[0, 0, 1, 0]
    + Jm[0, 0, 2, -1] - K^2 Jm[0, 0, 2, 1]
);

(* The sign of the fifth entry follows directly from
   omegaMinus wedge dlog(D1) for D1=k1+q+ell. *)
dlogPeriods = Expand /@ {
  K Jm[0, 0, 2, 2],
  K Jm[1, 0, 1, 2],
  K Jm[0, 1, 1, 2],
  K LJm[rootRootDminus2]/ep,
  -LJm[rootD1Dminus2]/ep,
  LJm[rootD2Dminus2]/ep,
  LJm[radialDminus2]/ep
};

dJmIntegral[Jm[n1_, n2_, b1_, b2_], k1] :=
  -(n1 + ep) Jm[n1 + 1, n2, b1, b2];
dJmIntegral[Jm[n1_, n2_, b1_, b2_], k2] :=
  -(n2 + ep) Jm[n1, n2 + 1, b1, b2];

dJm[expr_, var : (k1 | k2)] := Module[{expanded, terms},
  expanded = Expand[expr];
  terms = If[Head[expanded] === Plus, List @@ expanded, {expanded}];
  Expand@Total[
    terms /. HoldPattern[(c_. j_Jm) /; FreeQ[c, Jm]] :>
      D[c, var] j + c dJmIntegral[j, var]
  ]
];

(* Latest paper order: root trio, direct pair, radial, terminal. *)
paperBasisPermutation={4,5,6,2,3,7,1};
dlogPeriods=dlogPeriods[[paperBasisPermutation]];

derivatives = Flatten@Table[dJm[dlogPeriods[[i]], var], {i, 7}, {var, {k1, k2}}];

expectedSeven = {
  Jm[0, 0, 0, 0], Jm[0, 0, 0, 1], Jm[0, 1, 0, 0],
  Jm[0, 0, 0, 2], Jm[0, 0, 0, 3], Jm[0, 0, 1, 2],
  Jm[0, 0, 2, 2]
};

targets = DeleteDuplicates@Map[
  canonJm,
  Join[
    expectedSeven,
    Cases[dlogPeriods, _Jm, Infinity],
    Cases[derivatives, _Jm, Infinity]
  ]
];

seedMin = -3;
seedMax = 6;
generic = Jm[n1, n2, b1, b2];

equations = Flatten@Table[
  {
    momIBPJm[generic, 1], momIBPJm[generic, 2],
    algRelJm[generic, 1], algRelJm[generic, 2], algRelJm[generic, 3]
  },
  {n1, seedMin, seedMax}, {n2, seedMin, seedMax},
  {b1, seedMin, seedMax}, {b2, seedMin, seedMax}
];
equations = DeleteCases[DeleteDuplicates[Expand /@ (canonJm /@ equations)], 0];

variables = SortBy[
  DeleteDuplicates@Join[Cases[equations, _Jm, Infinity], targets],
  jmSortKey
];

exportKiraSystem[equations_, variables_, targets_] := Module[
  {repKiraToJm, repJmToNum, stream, ints, indices, coefficient, targetWeights},
  CreateDirectory["userSystem", CreateIntermediateDirectories -> True];
  CreateDirectory["result", CreateIntermediateDirectories -> True];

  repKiraToJm = Table[Tuserweight[i] -> variables[[i]], {i, Length[variables]}];
  repJmToNum = Reverse /@ repKiraToJm;

  stream = OpenWrite[FileNameJoin[{taskDir, "userSystem", "ibp.kira"}]];
  Do[
    ints = DeleteDuplicates@Cases[equations[[i]], _Jm, Infinity];
    indices = ints /. repJmToNum /. Tuserweight[n_] :> n;
    Do[
      coefficient = Factor@Coefficient[equations[[i]], ints[[j]]];
      WriteString[
        stream,
        ToString[indices[[j]], InputForm], "*(",
        StringReplace[ToString[coefficient, InputForm], Whitespace -> ""], ")\n"
      ],
      {j, Length[ints]}
    ];
    WriteString[stream, "\n"],
    {i, Length[equations]}
  ];
  Close[stream];

  targetWeights = Sort[targets /. repJmToNum /. Tuserweight[n_] :> n];
  Export["list", StringRiffle[ToString /@ targetWeights, "\n"] <> "\n", "String"];
  Export["result/repkira2Jm.m", repKiraToJm];
  Export["result/repJm2num.m", repJmToNum];
  Export["result/targets.m", targets];
  Export[
    "result/dlog_input.m",
    <|
      "DlogNames" -> ({
        "dlog(q) wedge dlog(ell)",
        "dlog(D1) wedge dlog(ell)",
        "dlog(D2) wedge dlog(ell)",
        "omegaPlus wedge omegaMinus/(8 K^2)",
        "omegaMinus wedge dlog(D1)/(4 K)",
        "-omegaMinus wedge dlog(D2)/(4 K)",
        "-omegaMinus wedge dlog(q)/(2 K)"
      }[[paperBasisPermutation]]),
      "Dminus2Representatives" -> {
        rootRootDminus2, -rootD1Dminus2, rootD2Dminus2, radialDminus2
      },
      "PeriodsBeforeReduction" -> dlogPeriods,
      "DerivativesK1K2BeforeReduction" -> derivatives,
      "ExpectedSevenDirections" -> expectedSeven
    |>
  ];
  Export[
    "result/settings.m",
    <|
      "Family" -> "Jm[n1,n2,b1,b2]",
      "D1" -> "k1+q+ell", "D2" -> "k2+q+ell",
      "Dimension" -> 3 - 2 ep, "Rho1" -> ep, "Rho2" -> ep,
      "SeedRange" -> {seedMin, seedMax},
      "EquationCount" -> Length[equations],
      "IntegralCount" -> Length[variables],
      "TargetCount" -> Length[targets],
      "QEllSymmetry" -> True,
      "ScalelessPinchRules" -> {}
    |>
  ];

  Export[
    "jobs.yaml",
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
    "String"
  ];
  Export[
    "run.sh",
    "rm -f kira.log firefly.log\n" <>
    "rm -rf results tmp sectormappings firefly_saves ff_save\n" <>
    "kira --parallel=10 jobs.yaml\n",
    "String"
  ];
];

exportKiraSystem[equations, variables, targets];

Print[InputForm@<|
  "Workspace" -> taskDir,
  "EquationCount" -> Length[equations],
  "IntegralCount" -> Length[variables],
  "TargetCount" -> Length[targets]
|>];
