(* ::Package:: *)

(* Direct CDE audit for the equal-regulator mixed-sign J family.

   This is the Jm adapter of the established direct workflow in
   audit_seven_original_top_basis.wl:

     differentiate the displayed representatives;
     reduce every generated integral with one fresh Kira table;
     change from the seven Laporta masters to the dlog basis;
     extract constant dlog residues and verify reconstruction/flatness.

   No stored mixed-sector connection is used as input. *)

ClearAll["Global`*"];

taskDir = DirectoryName[$InputFileName];
SetDirectory[taskDir];

ClearAll[
  Jm, Tuserweight, ep, k1, k2, K, ks2,
  canonJm, reduceJm, coefficientRow, dJm, dKJm,
  entrywiseCancel, zeroQ, matrixZeroQ, matrixEqualQ,
  epsilonFormQ, curvature, residueAt, constantResidueQ
];

repToNum = Get[FileNameJoin[{taskDir, "result", "repJm2num.m"}]];
repFromNum = Get[FileNameJoin[{taskDir, "result", "repkira2Jm.m"}]];
kiraRules = Flatten@{
  Get[FileNameJoin[{
    taskDir, "results", "Tuserweight", "kira_list.m"
  }]]
};
kiraDispatch = Dispatch[kiraRules];
toNumberDispatch = Dispatch[repToNum];
fromNumberDispatch = Dispatch[repFromNum];
dlogData = Get[FileNameJoin[{taskDir, "result", "dlog_input.m"}]];

masterWeights = {1, 2, 3, 5, 12, 13, 27};
rawMasters = (Tuserweight /@ masterWeights) /. repFromNum;

canonJm[expr_] := expr /. Jm[n1_, n2_, b1_, b2_] :>
  If[OrderedQ[{b1, b2}],
    Jm[n1, n2, b1, b2],
    Jm[n1, n2, b2, b1]
  ];

reduceJm[expr_] := Module[{canonical, numbered, reduced, result},
  canonical = canonJm[Expand[expr /. K^2 -> ks2]];
  numbered = Expand[canonical /. toNumberDispatch];
  reduced = Expand[numbered /. kiraDispatch];
  result = Expand[reduced /. fromNumberDispatch /. ks2 -> K^2];
  Collect[result, _Jm]
];

coefficientRow[expr_, basis_] :=
  (Factor@Cancel[#] &) /@
    (Coefficient[Expand[expr], #] & /@ basis);

(* These are the same direct differentiation rules used by the existing
   full-family audit, now with the actual powers n_i+ep. *)
dJm[expr_, k1] :=
  D[expr, k1] +
    (expr /. Jm[n1_, n2_, b1_, b2_] :>
      -(n1 + ep) Jm[n1 + 1, n2, b1, b2]);

dJm[expr_, k2] :=
  D[expr, k2] +
    (expr /. Jm[n1_, n2_, b1_, b2_] :>
      -(n2 + ep) Jm[n1, n2 + 1, b1, b2]);

dKJm[Jm[n1_, n2_, b1_, b2_]] :=
  1/K (
    (3 - n1 - n2 - b1 - b2 - 4 ep) Jm[n1, n2, b1, b2]
      + k1 (n1 + ep) Jm[n1 + 1, n2, b1, b2]
      + k2 (n2 + ep) Jm[n1, n2 + 1, b1, b2]
  );

dJm[expr_, K] :=
  D[expr, K] + (expr /. integral_Jm :> dKJm[integral]);

entrywiseCancel[matrix_] := Map[Factor@Cancel[#] &, matrix, {2}];
zeroQ[value_] := TrueQ[Cancel[value] === 0];
matrixZeroQ[matrix_] := And @@ (zeroQ /@ Flatten[matrix]);
matrixEqualQ[a_, b_] := matrixZeroQ[entrywiseCancel[a - b]];
epsilonFormQ[matrix_] :=
  matrixZeroQ[Map[Cancel, D[matrix/ep, ep], {2}]];

curvature[a_, x_, b_, y_] := entrywiseCancel[
  D[b, x] - D[a, y] + b.a - a.b
];

residueAt[component_, letter_, variable_, value_] :=
  Map[
    Cancel[Limit[Cancel[letter #], variable -> value]] &,
    component,
    {2}
  ];

constantResidueQ[residue_] := And @@ Flatten@Table[
  matrixZeroQ[D[residue, variable]],
  {variable, {k1, k2, K, ep}}
];

dlogBasis = dlogData["PeriodsBeforeReduction"];
Print["Reducing the seven dlog representatives..."];
reducedBasis = reduceJm /@ dlogBasis;
basisToMasters = coefficientRow[#, rawMasters] & /@ reducedBasis;
Export[FileNameJoin[{taskDir, "stage_basis_reduction.m"}], <|
  "DlogBasis" -> dlogBasis,
  "ReducedBasis" -> reducedBasis,
  "RawMasters" -> rawMasters,
  "BasisToMasters" -> basisToMasters
|>];
Print["Basis reduction complete."];

Print["Reducing the 21 direct derivatives..."];
directDerivativeReductions = Table[
  reduceJm[dJm[dlogBasis[[i]], variable]],
  {variable, {k1, k2, K}},
  {i, Length[dlogBasis]}
];

derivativeToMasters = Map[
  coefficientRow[#, rawMasters] &,
  directDerivativeReductions,
  {2}
];
Export[FileNameJoin[{taskDir, "stage_derivative_reduction.m"}], <|
  "DerivativeReductions" -> directDerivativeReductions,
  "DerivativeToMasters" -> derivativeToMasters
|>];
Print["Derivative reduction complete."];

Print["Changing to the dlog basis..."];
connection = Map[
  entrywiseCancel[#.Inverse[basisToMasters]] &,
  derivativeToMasters
];
Export[FileNameJoin[{taskDir, "stage_connection.m"}], connection];
Print["Connection construction complete."];

{Ak1, Ak2, AK} = connection;

letters = {
  K, k1, k2,
  K - k1, K + k1,
  K - k2, K + k2,
  k1 - k2
};

residues = {
  residueAt[AK/ep, K, K, 0],
  residueAt[Ak1/ep, k1, k1, 0],
  residueAt[Ak2/ep, k2, k2, 0],
  residueAt[AK/ep, K - k1, K, k1],
  residueAt[AK/ep, K + k1, K, -k1],
  residueAt[AK/ep, K - k2, K, k2],
  residueAt[AK/ep, K + k2, K, -k2],
  residueAt[Ak1/ep, k1 - k2, k1, k2]
};
Print["Residue extraction complete."];

reconstructed = Table[
  entrywiseCancel@Sum[
    residues[[a]] D[Log[letters[[a]]], variable],
    {a, Length[letters]}
  ],
  {variable, {k1, k2, K}}
];

remainingBasisIntegrals = Complement[
  DeleteDuplicates@Cases[reducedBasis, _Jm, Infinity],
  rawMasters
];
remainingDerivativeIntegrals = Complement[
  DeleteDuplicates@Cases[directDerivativeReductions, _Jm, Infinity],
  rawMasters
];

eulerMatrix = entrywiseCancel[k1 Ak1 + k2 Ak2 + K AK];
expectedEulerMatrix = -4 ep IdentityMatrix[Length[dlogBasis]];

nonzeroLetterPositions = Flatten@Position[
  residues,
  residue_ /; !matrixZeroQ[residue],
  {1},
  Heads -> False
];
nonzeroLetters = letters[[nonzeroLetterPositions]];
nonzeroResidues = residues[[nonzeroLetterPositions]];

audit = <|
  "FreshKiraTable" ->
    FileNameJoin[{taskDir, "results", "Tuserweight", "kira_list.m"}],
  "MasterCount" -> Length[rawMasters],
  "RawMasters" -> rawMasters,
  "NoUnreducedBasisIntegrals" -> (remainingBasisIntegrals === {}),
  "NoUnreducedDerivativeIntegrals" ->
    (remainingDerivativeIntegrals === {}),
  "DlogBasisRank" -> MatrixRank[
    basisToMasters /. {
      ep -> 1/17, k1 -> 7/5, k2 -> 11/7, K -> 13/6
    }
  ],
  "StrictEpsilonForm" -> (epsilonFormQ /@ connection),
  "ConstantResidues" -> (constantResidueQ /@ nonzeroResidues),
  "ExactDlogReconstruction" -> MapThread[
    matrixEqualQ,
    {connection/ep, reconstructed}
  ],
  "EulerDegreeMinus4Epsilon" ->
    matrixEqualQ[eulerMatrix, expectedEulerMatrix],
  "Flatness" -> {
    matrixZeroQ[curvature[Ak1, k1, Ak2, k2]],
    matrixZeroQ[curvature[Ak1, k1, AK, K]],
    matrixZeroQ[curvature[Ak2, k2, AK, K]]
  },
  "ThreeScaleAlphabet" -> nonzeroLetters
|>;

dimensionlessLetters = DeleteDuplicates[
  Cancel[# /. {k1 -> K/x, k2 -> K/y}] & /@ nonzeroLetters,
  zeroQ[#1/#2 - 1] &
];

result = <|
  "Family" -> HoldForm[Jm[n1, n2, b1, b2]],
  "Definition" ->
    "D1=k1+q+ell, D2=k2+q+ell, rho1=rho2=ep, d=3-2 ep",
  "DlogNames" -> dlogData["DlogNames"],
  "DlogBasisBeforeReduction" -> dlogBasis,
  "ReducedDlogBasis" -> reducedBasis,
  "RawMasters" -> rawMasters,
  "BasisToMasters" -> basisToMasters,
  "ConnectionMatrices" ->
    AssociationThread[{k1, k2, K}, connection],
  "Letters" -> nonzeroLetters,
  "Residues" -> AssociationThread[nonzeroLetters, nonzeroResidues],
  "DimensionlessLetterRepresentatives" -> dimensionlessLetters,
  "Audit" -> audit
|>;

Export[FileNameJoin[{taskDir, "cde.m"}], result];
Export[
  FileNameJoin[{taskDir, "canonical_cde_audit.txt"}],
  ToString[InputForm[audit]] <> "\n",
  "String"
];

Print[InputForm[audit]];
