(* Load current paper data. No reduction, differentiation, or filesystem mutation. *)
$BubblePaperRoot=DirectoryName[$InputFileName];
LoadBubblePaper[]:=Module[{root=$BubblePaperRoot,c,b,g,m},
 c=Get[FileNameJoin[{root,"research","ordered","cde.m"}]];
 b=Get[FileNameJoin[{root,"research","ordered","boundary.m"}]];
 g=Get[FileNameJoin[{root,"research","ordered","mpl.m"}]];
 m=Get[FileNameJoin[{root,"mixed.m"}]];
 <|"OrderedBasis"->c["ShortCandidates"],
   "OrderedDimensionlessResidues"->c["Residues"],
   "OrderedDimensionfulResidues"->Association[KeyValueMap[
     #1->(#2-If[#1===K,2(1+delta)IdentityMatrix[10],0])&,c["Residues"]]],
   "BlowupResidues"->c["Blowup"]["Residues"],
   "MixedBasis"->m["Basis"],"MixedResidues"->m["Residues"],
   "BoundaryLaurentCoefficients"->b["OptionalPureCoefficients"],
   "MPLCoefficients"->g["I"],
   "MPLConvention"->"epsilon^2 f = Sum[epsilon^n I[n],{n,0,3}] + O[epsilon^4]; no new basis change",
   "OrderedOrder"->Range[10],"MixedOrder"->Range[7],
   "Measure"->"exp((1+2 delta) EulerGamma ep) d^d p / Pi^((d-1)/2)",
   "Symbols"->"BTop=T; BDelta=C; Jm=J_m; ep=epsilon; F[1]..F[7] follow current chapter 4",
   "SavedConstructionChecks"->c["Checks"]|>
];
