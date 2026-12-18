(* Current radial dlog construction with independent spatial/time regulators.
   Reuses the established full ordered/contact IBP generator, read-only. *)
Get[FileNameJoin[{Nest[DirectoryName,DirectoryName[$InputFileName],2],"research","ibp","ibp.wl"}]];
$BThetaSign=1;
projectDir=FileNameJoin[{Nest[DirectoryName,DirectoryName[$InputFileName],2],"research","ordered"}];
momentumSeedMin=-5;momentumSeedMax=9;
reductionDir=FileNameJoin[{projectDir,"kira"}];
eta=delta ep;
specialization={d->3-2 ep,rho1->eta,rho2->eta};

timeFactor[a_Integer]:=FunctionExpand[Pochhammer[1+eta,a]];
fromJ=HoldPattern[Jp[n1_Integer,n2_Integer,b1_Integer,b2_Integer]]:>
 BTop[n1-1,n2-1,b1,b2]/(timeFactor[n1-1] timeFactor[n2-1]);
liftJ[expr_]:=Factor /@ bCanonicalize[Expand[expr/.fromJ]];

dimensionDerivative[Jp[n1_,n2_,b1_,b2_]]:=Expand[
 (n1+eta)/2 (Jp[n1+1,n2,b1+1,b2]+Jp[n1+1,n2,b1,b2+1])
 -(n2+eta)/2 (Jp[n1,n2+1,b1+1,b2]+Jp[n1,n2+1,b1,b2+1])
 -b1/2 Jp[n1,n2,b1+2,b2]-b2/2 Jp[n1,n2,b1,b2+2]];
dimensionDerivativeExpression[expr_]:=Expand[
 expr/.HoldPattern[int_Jp]:>dimensionDerivative[int]];

lowerSeeds={
 K Jp[0,0,1,1],
 Jp[1,0,-1,1]+2 Jp[1,0,0,0]+Jp[1,0,1,-1]-K^2 Jp[1,0,1,1],
 Jp[0,1,-1,1]+2 Jp[0,1,0,0]+Jp[0,1,1,-1]-K^2 Jp[0,1,1,1],
 Jp[0,0,0,1]+2 Jp[0,0,1,0]+Jp[0,0,2,-1]-K^2 Jp[0,0,2,1]};
quotientPeriods=Join[{
 K Jp[0,0,2,2],-K Jp[1,0,1,2],K Jp[0,1,1,2]},
 dimensionDerivativeExpression[#]/ep& /@ lowerSeeds];
topLift=liftJ /@ quotientPeriods;
contactBasis={
 (1-2 ep)^2 (k1+k2)/(ep^2 K) BDelta[0,1,1],
 (4 ep-1)(k1+k2)/ep BDelta[0,1,2],K(k1+k2) BDelta[0,2,2]};
(* Contact,H,V,terminal ordering from the outset. *)
unreducedBasis=Join[contactBasis,topLift[[{4,5,6,2,3,7,1}]]];
commonDegree=-2 ep-2 eta;

(* Literal external derivatives, including a spatial K derivative.
   This does not infer the K derivative from the Euler relation. *)
dIntegral[BTop[a1_,a2_,b1_,b2_],k1]:=-BTop[a1+1,a2,b1,b2];
dIntegral[BTop[a1_,a2_,b1_,b2_],k2]:=-BTop[a1,a2+1,b1,b2];
dIntegral[BDelta[n_,b1_,b2_],k1]:=-BDelta[n+1,b1,b2];
dIntegral[BDelta[n_,b1_,b2_],k2]:=-BDelta[n+1,b1,b2];
timeDifference[a1_,a2_,b1_,b2_]:=
 BTop[a1+1,a2,b1,b2]-BTop[a1,a2+1,b1,b2];
dIntegral[BTop[a1_,a2_,b1_,b2_],K]:=Expand[1/(2 K)(
 -b2(BTop[a1,a2,b1,b2]+K^2 BTop[a1,a2,b1,b2+2]
   -BTop[a1,a2,b1-2,b2+2])
 +timeDifference[a1,a2,b1,b2-1]
 +K^2 timeDifference[a1,a2,b1,b2+1]
 -timeDifference[a1,a2,b1-2,b2+1])];
dIntegral[BDelta[n_,b1_,b2_],K]:=Expand[-b2/(2 K)(
 BDelta[n,b1,b2]+K^2 BDelta[n,b1,b2+2]-BDelta[n,b1-2,b2+2])];
dExpression[expr_,var_]:=Module[{ints=DeleteDuplicates@Cases[expr,_BTop|_BDelta,{0,Infinity}]},
 Expand[D[expr,var]+Total[Coefficient[Expand[expr],#] dIntegral[#,var]& /@ ints]]];

rawMasterCandidates={BDelta[0,1,1],BDelta[0,1,2],BDelta[0,2,2],
 BTop[0,0,0,0],BTop[0,0,0,1],BTop[0,-1,0,0],BTop[0,0,0,2],
 BTop[0,0,0,3],BTop[0,0,1,2],BTop[0,0,2,2]};
zeroQ[x_]:=TrueQ[Together[x]===0];
matrixZeroQ[m_]:=And@@(zeroQ /@ Flatten[m]);
coefficientRow[expr_,basis_]:=Together /@ (Coefficient[Expand[expr],#]& /@ basis);
