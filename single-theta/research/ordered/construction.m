<|"Regulators" -> {d -> 3 - 2*ep, rho1 -> delta*ep, rho2 -> delta*ep}, 
 "TimeRegulator" -> delta*ep, "Measure" -> 
  "exp(3 EulerGamma ep) d^d p / pi^((d-1)/2), unchanged", 
 "LowerSeeds" -> {K*Jp[0, 0, 1, 1], Jp[1, 0, -1, 1] + 2*Jp[1, 0, 0, 0] + 
    Jp[1, 0, 1, -1] - K^2*Jp[1, 0, 1, 1], Jp[0, 1, -1, 1] + 
    2*Jp[0, 1, 0, 0] + Jp[0, 1, 1, -1] - K^2*Jp[0, 1, 1, 1], 
   Jp[0, 0, 0, 1] + 2*Jp[0, 0, 1, 0] + Jp[0, 0, 2, -1] - K^2*Jp[0, 0, 2, 1]}, 
 "QuotientPeriods" -> {K*Jp[0, 0, 2, 2], -(K*Jp[1, 0, 1, 2]), 
   K*Jp[0, 1, 1, 2], (-1/2*(K*Jp[0, 0, 1, 3]) - (K*Jp[0, 0, 3, 1])/2 - 
     (delta*ep*K*Jp[0, 1, 1, 2])/2 - (delta*ep*K*Jp[0, 1, 2, 1])/2 + 
     (delta*ep*K*Jp[1, 0, 1, 2])/2 + (delta*ep*K*Jp[1, 0, 2, 1])/2)/ep, 
   (-1/2*Jp[1, 0, -1, 3] + Jp[1, 0, 1, 1] + (K^2*Jp[1, 0, 1, 3])/2 - 
     Jp[1, 0, 3, -1]/2 + (K^2*Jp[1, 0, 3, 1])/2 - (delta*ep*Jp[1, 1, -1, 2])/
      2 - (3*delta*ep*Jp[1, 1, 0, 1])/2 - (3*delta*ep*Jp[1, 1, 1, 0])/2 + 
     (delta*ep*K^2*Jp[1, 1, 1, 2])/2 - (delta*ep*Jp[1, 1, 2, -1])/2 + 
     (delta*ep*K^2*Jp[1, 1, 2, 1])/2 + Jp[2, 0, -1, 2]/2 + 
     (delta*ep*Jp[2, 0, -1, 2])/2 + (3*Jp[2, 0, 0, 1])/2 + 
     (3*delta*ep*Jp[2, 0, 0, 1])/2 + (3*Jp[2, 0, 1, 0])/2 + 
     (3*delta*ep*Jp[2, 0, 1, 0])/2 - (K^2*Jp[2, 0, 1, 2])/2 - 
     (delta*ep*K^2*Jp[2, 0, 1, 2])/2 + Jp[2, 0, 2, -1]/2 + 
     (delta*ep*Jp[2, 0, 2, -1])/2 - (K^2*Jp[2, 0, 2, 1])/2 - 
     (delta*ep*K^2*Jp[2, 0, 2, 1])/2)/ep, 
   (-1/2*Jp[0, 1, -1, 3] + Jp[0, 1, 1, 1] + (K^2*Jp[0, 1, 1, 3])/2 - 
     Jp[0, 1, 3, -1]/2 + (K^2*Jp[0, 1, 3, 1])/2 - Jp[0, 2, -1, 2]/2 - 
     (delta*ep*Jp[0, 2, -1, 2])/2 - (3*Jp[0, 2, 0, 1])/2 - 
     (3*delta*ep*Jp[0, 2, 0, 1])/2 - (3*Jp[0, 2, 1, 0])/2 - 
     (3*delta*ep*Jp[0, 2, 1, 0])/2 + (K^2*Jp[0, 2, 1, 2])/2 + 
     (delta*ep*K^2*Jp[0, 2, 1, 2])/2 - Jp[0, 2, 2, -1]/2 - 
     (delta*ep*Jp[0, 2, 2, -1])/2 + (K^2*Jp[0, 2, 2, 1])/2 + 
     (delta*ep*K^2*Jp[0, 2, 2, 1])/2 + (delta*ep*Jp[1, 1, -1, 2])/2 + 
     (3*delta*ep*Jp[1, 1, 0, 1])/2 + (3*delta*ep*Jp[1, 1, 1, 0])/2 - 
     (delta*ep*K^2*Jp[1, 1, 1, 2])/2 + (delta*ep*Jp[1, 1, 2, -1])/2 - 
     (delta*ep*K^2*Jp[1, 1, 2, 1])/2)/ep, 
   (-1/2*Jp[0, 0, 0, 3] + Jp[0, 0, 2, 1]/2 + (K^2*Jp[0, 0, 2, 3])/2 - 
     Jp[0, 0, 3, 0] - Jp[0, 0, 4, -1] + K^2*Jp[0, 0, 4, 1] - 
     (delta*ep*Jp[0, 1, 0, 2])/2 - (3*delta*ep*Jp[0, 1, 1, 1])/2 - 
     (3*delta*ep*Jp[0, 1, 2, 0])/2 + (delta*ep*K^2*Jp[0, 1, 2, 2])/2 - 
     (delta*ep*Jp[0, 1, 3, -1])/2 + (delta*ep*K^2*Jp[0, 1, 3, 1])/2 + 
     (delta*ep*Jp[1, 0, 0, 2])/2 + (3*delta*ep*Jp[1, 0, 1, 1])/2 + 
     (3*delta*ep*Jp[1, 0, 2, 0])/2 - (delta*ep*K^2*Jp[1, 0, 2, 2])/2 + 
     (delta*ep*Jp[1, 0, 3, -1])/2 - (delta*ep*K^2*Jp[1, 0, 3, 1])/2)/ep}, 
 "TopLifts" -> {delta^2*ep^2*K*BTop[-1, -1, 2, 2], 
   -(delta*ep*K*BTop[0, -1, 1, 2]), delta*ep*K*BTop[-1, 0, 1, 2], 
   -(delta^2*ep*K*BTop[-1, -1, 1, 3]) - delta^2*ep*K*BTop[-1, 0, 1, 2] + 
    delta^2*ep*K*BTop[0, -1, 1, 2], -(delta*BTop[0, -1, -1, 3]) + 
    delta*BTop[0, -1, 1, 1] + delta*K^2*BTop[0, -1, 1, 3] - 
    delta*BTop[0, 0, -1, 2] - 3*delta*BTop[0, 0, 0, 1] + 
    delta*K^2*BTop[0, 0, 1, 2] + (delta*BTop[1, -1, -1, 2])/(1 + delta*ep) + 
    (delta^2*ep*BTop[1, -1, -1, 2])/(1 + delta*ep) + 
    (3*delta*BTop[1, -1, 0, 1])/(1 + delta*ep) + 
    (3*delta^2*ep*BTop[1, -1, 0, 1])/(1 + delta*ep) - 
    (delta*K^2*BTop[1, -1, 1, 2])/(1 + delta*ep) - 
    (delta^2*ep*K^2*BTop[1, -1, 1, 2])/(1 + delta*ep), 
   -(delta*BTop[-1, 0, -1, 3]) + delta*BTop[-1, 0, 1, 1] + 
    delta*K^2*BTop[-1, 0, 1, 3] - (delta*BTop[-1, 1, -1, 2])/(1 + delta*ep) - 
    (delta^2*ep*BTop[-1, 1, -1, 2])/(1 + delta*ep) - 
    (3*delta*BTop[-1, 1, 0, 1])/(1 + delta*ep) - 
    (3*delta^2*ep*BTop[-1, 1, 0, 1])/(1 + delta*ep) + 
    (delta*K^2*BTop[-1, 1, 1, 2])/(1 + delta*ep) + 
    (delta^2*ep*K^2*BTop[-1, 1, 1, 2])/(1 + delta*ep) + 
    delta*BTop[0, 0, -1, 2] + 3*delta*BTop[0, 0, 0, 1] - 
    delta*K^2*BTop[0, 0, 1, 2], -(delta^2*ep*BTop[-1, -1, -1, 4]) - 
    (3*delta^2*ep*BTop[-1, -1, 0, 3])/2 + (delta^2*ep*BTop[-1, -1, 1, 2])/2 + 
    delta^2*ep*K^2*BTop[-1, -1, 1, 4] + (delta^2*ep*K^2*BTop[-1, -1, 2, 3])/
     2 - (delta^2*ep*BTop[-1, 0, -1, 3])/2 - 2*delta^2*ep*BTop[-1, 0, 0, 2] - 
    (3*delta^2*ep*BTop[-1, 0, 1, 1])/2 + (delta^2*ep*K^2*BTop[-1, 0, 1, 3])/
     2 + (delta^2*ep*K^2*BTop[-1, 0, 2, 2])/2 + 
    (delta^2*ep*BTop[0, -1, -1, 3])/2 + 2*delta^2*ep*BTop[0, -1, 0, 2] + 
    (3*delta^2*ep*BTop[0, -1, 1, 1])/2 - (delta^2*ep*K^2*BTop[0, -1, 1, 3])/
     2 - (delta^2*ep*K^2*BTop[0, -1, 2, 2])/2}, 
 "Basis" -> {((1 - 2*ep)^2*(k1 + k2)*BDelta[0, 1, 1])/(ep^2*K), 
   ((-1 + 4*ep)*(k1 + k2)*BDelta[0, 1, 2])/ep, K*(k1 + k2)*BDelta[0, 2, 2], 
   -(delta^2*ep*K*BTop[-1, -1, 1, 3]) - delta^2*ep*K*BTop[-1, 0, 1, 2] + 
    delta^2*ep*K*BTop[0, -1, 1, 2], -(delta*BTop[0, -1, -1, 3]) + 
    delta*BTop[0, -1, 1, 1] + delta*K^2*BTop[0, -1, 1, 3] - 
    delta*BTop[0, 0, -1, 2] - 3*delta*BTop[0, 0, 0, 1] + 
    delta*K^2*BTop[0, 0, 1, 2] + (delta*BTop[1, -1, -1, 2])/(1 + delta*ep) + 
    (delta^2*ep*BTop[1, -1, -1, 2])/(1 + delta*ep) + 
    (3*delta*BTop[1, -1, 0, 1])/(1 + delta*ep) + 
    (3*delta^2*ep*BTop[1, -1, 0, 1])/(1 + delta*ep) - 
    (delta*K^2*BTop[1, -1, 1, 2])/(1 + delta*ep) - 
    (delta^2*ep*K^2*BTop[1, -1, 1, 2])/(1 + delta*ep), 
   -(delta*BTop[-1, 0, -1, 3]) + delta*BTop[-1, 0, 1, 1] + 
    delta*K^2*BTop[-1, 0, 1, 3] - (delta*BTop[-1, 1, -1, 2])/(1 + delta*ep) - 
    (delta^2*ep*BTop[-1, 1, -1, 2])/(1 + delta*ep) - 
    (3*delta*BTop[-1, 1, 0, 1])/(1 + delta*ep) - 
    (3*delta^2*ep*BTop[-1, 1, 0, 1])/(1 + delta*ep) + 
    (delta*K^2*BTop[-1, 1, 1, 2])/(1 + delta*ep) + 
    (delta^2*ep*K^2*BTop[-1, 1, 1, 2])/(1 + delta*ep) + 
    delta*BTop[0, 0, -1, 2] + 3*delta*BTop[0, 0, 0, 1] - 
    delta*K^2*BTop[0, 0, 1, 2], -(delta*ep*K*BTop[0, -1, 1, 2]), 
   delta*ep*K*BTop[-1, 0, 1, 2], -(delta^2*ep*BTop[-1, -1, -1, 4]) - 
    (3*delta^2*ep*BTop[-1, -1, 0, 3])/2 + (delta^2*ep*BTop[-1, -1, 1, 2])/2 + 
    delta^2*ep*K^2*BTop[-1, -1, 1, 4] + (delta^2*ep*K^2*BTop[-1, -1, 2, 3])/
     2 - (delta^2*ep*BTop[-1, 0, -1, 3])/2 - 2*delta^2*ep*BTop[-1, 0, 0, 2] - 
    (3*delta^2*ep*BTop[-1, 0, 1, 1])/2 + (delta^2*ep*K^2*BTop[-1, 0, 1, 3])/
     2 + (delta^2*ep*K^2*BTop[-1, 0, 2, 2])/2 + 
    (delta^2*ep*BTop[0, -1, -1, 3])/2 + 2*delta^2*ep*BTop[0, -1, 0, 2] + 
    (3*delta^2*ep*BTop[0, -1, 1, 1])/2 - (delta^2*ep*K^2*BTop[0, -1, 1, 3])/
     2 - (delta^2*ep*K^2*BTop[0, -1, 2, 2])/2, 
   delta^2*ep^2*K*BTop[-1, -1, 2, 2]}, "CommonDegree" -> -2*ep - 2*delta*ep, 
 "Derivatives" -> {(4*BDelta[0, 1, 1])/K + BDelta[0, 1, 1]/(ep^2*K) - 
    (4*BDelta[0, 1, 1])/(ep*K) - (4*k1*BDelta[1, 1, 1])/K - 
    (k1*BDelta[1, 1, 1])/(ep^2*K) + (4*k1*BDelta[1, 1, 1])/(ep*K) - 
    (4*k2*BDelta[1, 1, 1])/K - (k2*BDelta[1, 1, 1])/(ep^2*K) + 
    (4*k2*BDelta[1, 1, 1])/(ep*K), (4*BDelta[0, 1, 1])/K + 
    BDelta[0, 1, 1]/(ep^2*K) - (4*BDelta[0, 1, 1])/(ep*K) - 
    (4*k1*BDelta[1, 1, 1])/K - (k1*BDelta[1, 1, 1])/(ep^2*K) + 
    (4*k1*BDelta[1, 1, 1])/(ep*K) - (4*k2*BDelta[1, 1, 1])/K - 
    (k2*BDelta[1, 1, 1])/(ep^2*K) + (4*k2*BDelta[1, 1, 1])/(ep*K), 
   (2*k1*BDelta[0, -1, 3])/K^2 + (k1*BDelta[0, -1, 3])/(2*ep^2*K^2) - 
    (2*k1*BDelta[0, -1, 3])/(ep*K^2) + (2*k2*BDelta[0, -1, 3])/K^2 + 
    (k2*BDelta[0, -1, 3])/(2*ep^2*K^2) - (2*k2*BDelta[0, -1, 3])/(ep*K^2) - 
    (6*k1*BDelta[0, 1, 1])/K^2 - (3*k1*BDelta[0, 1, 1])/(2*ep^2*K^2) + 
    (6*k1*BDelta[0, 1, 1])/(ep*K^2) - (6*k2*BDelta[0, 1, 1])/K^2 - 
    (3*k2*BDelta[0, 1, 1])/(2*ep^2*K^2) + (6*k2*BDelta[0, 1, 1])/(ep*K^2) - 
    2*k1*BDelta[0, 1, 3] - (k1*BDelta[0, 1, 3])/(2*ep^2) + 
    (2*k1*BDelta[0, 1, 3])/ep - 2*k2*BDelta[0, 1, 3] - 
    (k2*BDelta[0, 1, 3])/(2*ep^2) + (2*k2*BDelta[0, 1, 3])/ep, 
   4*BDelta[0, 1, 2] - BDelta[0, 1, 2]/ep - 4*k1*BDelta[1, 1, 2] + 
    (k1*BDelta[1, 1, 2])/ep - 4*k2*BDelta[1, 1, 2] + (k2*BDelta[1, 1, 2])/ep, 
   4*BDelta[0, 1, 2] - BDelta[0, 1, 2]/ep - 4*k1*BDelta[1, 1, 2] + 
    (k1*BDelta[1, 1, 2])/ep - 4*k2*BDelta[1, 1, 2] + (k2*BDelta[1, 1, 2])/ep, 
   (4*k1*BDelta[0, -1, 4])/K - (k1*BDelta[0, -1, 4])/(ep*K) + 
    (4*k2*BDelta[0, -1, 4])/K - (k2*BDelta[0, -1, 4])/(ep*K) - 
    (4*k1*BDelta[0, 1, 2])/K + (k1*BDelta[0, 1, 2])/(ep*K) - 
    (4*k2*BDelta[0, 1, 2])/K + (k2*BDelta[0, 1, 2])/(ep*K) - 
    4*K*k1*BDelta[0, 1, 4] + (K*k1*BDelta[0, 1, 4])/ep - 
    4*K*k2*BDelta[0, 1, 4] + (K*k2*BDelta[0, 1, 4])/ep, 
   K*BDelta[0, 2, 2] - K*k1*BDelta[1, 2, 2] - K*k2*BDelta[1, 2, 2], 
   K*BDelta[0, 2, 2] - K*k1*BDelta[1, 2, 2] - K*k2*BDelta[1, 2, 2], 
   k1*BDelta[0, 0, 4] + k2*BDelta[0, 0, 4] - K^2*k1*BDelta[0, 2, 4] - 
    K^2*k2*BDelta[0, 2, 4], delta^2*ep*K*BTop[0, -1, 1, 3] + 
    delta^2*ep*K*BTop[0, 0, 1, 2] - delta^2*ep*K*BTop[1, -1, 1, 2], 
   delta^2*ep*K*BTop[-1, 0, 1, 3] + delta^2*ep*K*BTop[-1, 1, 1, 2] - 
    delta^2*ep*K*BTop[0, 0, 1, 2], (-3*delta^2*ep*BTop[-1, -1, -1, 5])/2 + 
    (delta^2*ep*BTop[-1, -1, 1, 3])/2 + (3*delta^2*ep*K^2*BTop[-1, -1, 1, 5])/
     2 - (3*delta^2*ep*BTop[-1, 0, -1, 4])/2 + (delta^2*ep*BTop[-1, 0, 1, 2])/
     2 + (3*delta^2*ep*K^2*BTop[-1, 0, 1, 4])/2 - 
    (delta^2*ep*BTop[-1, 1, -1, 3])/2 + (delta^2*ep*BTop[-1, 1, 1, 1])/2 + 
    (delta^2*ep*K^2*BTop[-1, 1, 1, 3])/2 + (3*delta^2*ep*BTop[0, -1, -1, 4])/
     2 - (delta^2*ep*BTop[0, -1, 1, 2])/2 - 
    (3*delta^2*ep*K^2*BTop[0, -1, 1, 4])/2 + delta^2*ep*BTop[0, 0, -1, 3] - 
    delta^2*ep*BTop[0, 0, 1, 1] - delta^2*ep*K^2*BTop[0, 0, 1, 3] - 
    (delta^2*ep*BTop[1, -1, -1, 3])/2 + (delta^2*ep*BTop[1, -1, 1, 1])/2 + 
    (delta^2*ep*K^2*BTop[1, -1, 1, 3])/2, delta*BTop[1, -1, -1, 3] - 
    delta*BTop[1, -1, 1, 1] - delta*K^2*BTop[1, -1, 1, 3] + 
    delta*BTop[1, 0, -1, 2] + 3*delta*BTop[1, 0, 0, 1] - 
    delta*K^2*BTop[1, 0, 1, 2] - (delta*BTop[2, -1, -1, 2])/(1 + delta*ep) - 
    (delta^2*ep*BTop[2, -1, -1, 2])/(1 + delta*ep) - 
    (3*delta*BTop[2, -1, 0, 1])/(1 + delta*ep) - 
    (3*delta^2*ep*BTop[2, -1, 0, 1])/(1 + delta*ep) + 
    (delta*K^2*BTop[2, -1, 1, 2])/(1 + delta*ep) + 
    (delta^2*ep*K^2*BTop[2, -1, 1, 2])/(1 + delta*ep), 
   delta*BTop[0, 0, -1, 3] - delta*BTop[0, 0, 1, 1] - 
    delta*K^2*BTop[0, 0, 1, 3] + delta*BTop[0, 1, -1, 2] + 
    3*delta*BTop[0, 1, 0, 1] - delta*K^2*BTop[0, 1, 1, 2] - 
    (delta*BTop[1, 0, -1, 2])/(1 + delta*ep) - (delta^2*ep*BTop[1, 0, -1, 2])/
     (1 + delta*ep) - (3*delta*BTop[1, 0, 0, 1])/(1 + delta*ep) - 
    (3*delta^2*ep*BTop[1, 0, 0, 1])/(1 + delta*ep) + 
    (delta*K^2*BTop[1, 0, 1, 2])/(1 + delta*ep) + 
    (delta^2*ep*K^2*BTop[1, 0, 1, 2])/(1 + delta*ep), 
   (-3*delta*BTop[0, -1, -3, 5])/(2*K) + (2*delta*BTop[0, -1, -1, 3])/K + 
    3*delta*K*BTop[0, -1, -1, 5] - (delta*BTop[0, -1, 1, 1])/(2*K) - 
    (3*delta*K^3*BTop[0, -1, 1, 5])/2 - (3*delta*BTop[0, 0, -3, 4])/(2*K) - 
    (3*delta*BTop[0, 0, -2, 3])/(2*K) + (2*delta*BTop[0, 0, -1, 2])/K + 
    3*delta*K*BTop[0, 0, -1, 4] + (3*delta*BTop[0, 0, 0, 1])/(2*K) + 
    (3*delta*K*BTop[0, 0, 0, 3])/2 - (delta*BTop[0, 0, 1, 0])/(2*K) - 
    (3*delta*K^3*BTop[0, 0, 1, 4])/2 - (delta*BTop[0, 1, -3, 3])/(2*K) - 
    (3*delta*BTop[0, 1, -2, 2])/(2*K) + (delta*BTop[0, 1, -1, 1])/(2*K) + 
    delta*K*BTop[0, 1, -1, 3] + (3*delta*BTop[0, 1, 0, 0])/(2*K) + 
    (3*delta*K*BTop[0, 1, 0, 2])/2 - (delta*K*BTop[0, 1, 1, 1])/2 - 
    (delta*K^3*BTop[0, 1, 1, 3])/2 + (delta*BTop[1, -1, -3, 4])/(2*K) + 
    (delta*BTop[1, -1, -3, 4])/((1 + delta*ep)*K) + 
    (delta^2*ep*BTop[1, -1, -3, 4])/((1 + delta*ep)*K) + 
    (3*delta*BTop[1, -1, -2, 3])/(2*(1 + delta*ep)*K) + 
    (3*delta^2*ep*BTop[1, -1, -2, 3])/(2*(1 + delta*ep)*K) - 
    (delta*BTop[1, -1, -1, 2])/K - (delta*BTop[1, -1, -1, 2])/
     ((1 + delta*ep)*K) - (delta^2*ep*BTop[1, -1, -1, 2])/
     ((1 + delta*ep)*K) - delta*K*BTop[1, -1, -1, 4] - 
    (2*delta*K*BTop[1, -1, -1, 4])/(1 + delta*ep) - 
    (2*delta^2*ep*K*BTop[1, -1, -1, 4])/(1 + delta*ep) - 
    (3*delta*BTop[1, -1, 0, 1])/(2*(1 + delta*ep)*K) - 
    (3*delta^2*ep*BTop[1, -1, 0, 1])/(2*(1 + delta*ep)*K) - 
    (3*delta*K*BTop[1, -1, 0, 3])/(2*(1 + delta*ep)) - 
    (3*delta^2*ep*K*BTop[1, -1, 0, 3])/(2*(1 + delta*ep)) + 
    (delta*BTop[1, -1, 1, 0])/(2*K) + delta*K*BTop[1, -1, 1, 2] - 
    (delta*K*BTop[1, -1, 1, 2])/(1 + delta*ep) - 
    (delta^2*ep*K*BTop[1, -1, 1, 2])/(1 + delta*ep) + 
    (delta*K^3*BTop[1, -1, 1, 4])/2 + (delta*K^3*BTop[1, -1, 1, 4])/
     (1 + delta*ep) + (delta^2*ep*K^3*BTop[1, -1, 1, 4])/(1 + delta*ep) + 
    (delta*BTop[1, 0, -3, 3])/(2*K) + (delta*BTop[1, 0, -3, 3])/
     (2*(1 + delta*ep)*K) + (delta^2*ep*BTop[1, 0, -3, 3])/
     (2*(1 + delta*ep)*K) + (3*delta*BTop[1, 0, -2, 2])/(2*K) + 
    (3*delta*BTop[1, 0, -2, 2])/(2*(1 + delta*ep)*K) + 
    (3*delta^2*ep*BTop[1, 0, -2, 2])/(2*(1 + delta*ep)*K) - 
    (delta*BTop[1, 0, -1, 1])/(2*K) - (delta*BTop[1, 0, -1, 1])/
     (2*(1 + delta*ep)*K) - (delta^2*ep*BTop[1, 0, -1, 1])/
     (2*(1 + delta*ep)*K) - delta*K*BTop[1, 0, -1, 3] - 
    (delta*K*BTop[1, 0, -1, 3])/(1 + delta*ep) - 
    (delta^2*ep*K*BTop[1, 0, -1, 3])/(1 + delta*ep) - 
    (3*delta*BTop[1, 0, 0, 0])/(2*K) - (3*delta*BTop[1, 0, 0, 0])/
     (2*(1 + delta*ep)*K) - (3*delta^2*ep*BTop[1, 0, 0, 0])/
     (2*(1 + delta*ep)*K) - (3*delta*K*BTop[1, 0, 0, 2])/2 - 
    (3*delta*K*BTop[1, 0, 0, 2])/(2*(1 + delta*ep)) - 
    (3*delta^2*ep*K*BTop[1, 0, 0, 2])/(2*(1 + delta*ep)) + 
    (delta*K*BTop[1, 0, 1, 1])/2 + (delta*K*BTop[1, 0, 1, 1])/
     (2*(1 + delta*ep)) + (delta^2*ep*K*BTop[1, 0, 1, 1])/
     (2*(1 + delta*ep)) + (delta*K^3*BTop[1, 0, 1, 3])/2 + 
    (delta*K^3*BTop[1, 0, 1, 3])/(2*(1 + delta*ep)) + 
    (delta^2*ep*K^3*BTop[1, 0, 1, 3])/(2*(1 + delta*ep)) - 
    (delta*BTop[2, -1, -3, 3])/(2*(1 + delta*ep)*K) - 
    (delta^2*ep*BTop[2, -1, -3, 3])/(2*(1 + delta*ep)*K) - 
    (3*delta*BTop[2, -1, -2, 2])/(2*(1 + delta*ep)*K) - 
    (3*delta^2*ep*BTop[2, -1, -2, 2])/(2*(1 + delta*ep)*K) + 
    (delta*BTop[2, -1, -1, 1])/(2*(1 + delta*ep)*K) + 
    (delta^2*ep*BTop[2, -1, -1, 1])/(2*(1 + delta*ep)*K) + 
    (delta*K*BTop[2, -1, -1, 3])/(1 + delta*ep) + 
    (delta^2*ep*K*BTop[2, -1, -1, 3])/(1 + delta*ep) + 
    (3*delta*BTop[2, -1, 0, 0])/(2*(1 + delta*ep)*K) + 
    (3*delta^2*ep*BTop[2, -1, 0, 0])/(2*(1 + delta*ep)*K) + 
    (3*delta*K*BTop[2, -1, 0, 2])/(2*(1 + delta*ep)) + 
    (3*delta^2*ep*K*BTop[2, -1, 0, 2])/(2*(1 + delta*ep)) - 
    (delta*K*BTop[2, -1, 1, 1])/(2*(1 + delta*ep)) - 
    (delta^2*ep*K*BTop[2, -1, 1, 1])/(2*(1 + delta*ep)) - 
    (delta*K^3*BTop[2, -1, 1, 3])/(2*(1 + delta*ep)) - 
    (delta^2*ep*K^3*BTop[2, -1, 1, 3])/(2*(1 + delta*ep)), 
   delta*BTop[0, 0, -1, 3] - delta*BTop[0, 0, 1, 1] - 
    delta*K^2*BTop[0, 0, 1, 3] + (delta*BTop[0, 1, -1, 2])/(1 + delta*ep) + 
    (delta^2*ep*BTop[0, 1, -1, 2])/(1 + delta*ep) + 
    (3*delta*BTop[0, 1, 0, 1])/(1 + delta*ep) + 
    (3*delta^2*ep*BTop[0, 1, 0, 1])/(1 + delta*ep) - 
    (delta*K^2*BTop[0, 1, 1, 2])/(1 + delta*ep) - 
    (delta^2*ep*K^2*BTop[0, 1, 1, 2])/(1 + delta*ep) - 
    delta*BTop[1, 0, -1, 2] - 3*delta*BTop[1, 0, 0, 1] + 
    delta*K^2*BTop[1, 0, 1, 2], delta*BTop[-1, 1, -1, 3] - 
    delta*BTop[-1, 1, 1, 1] - delta*K^2*BTop[-1, 1, 1, 3] + 
    (delta*BTop[-1, 2, -1, 2])/(1 + delta*ep) + 
    (delta^2*ep*BTop[-1, 2, -1, 2])/(1 + delta*ep) + 
    (3*delta*BTop[-1, 2, 0, 1])/(1 + delta*ep) + 
    (3*delta^2*ep*BTop[-1, 2, 0, 1])/(1 + delta*ep) - 
    (delta*K^2*BTop[-1, 2, 1, 2])/(1 + delta*ep) - 
    (delta^2*ep*K^2*BTop[-1, 2, 1, 2])/(1 + delta*ep) - 
    delta*BTop[0, 1, -1, 2] - 3*delta*BTop[0, 1, 0, 1] + 
    delta*K^2*BTop[0, 1, 1, 2], (-3*delta*BTop[-1, 0, -3, 5])/(2*K) + 
    (2*delta*BTop[-1, 0, -1, 3])/K + 3*delta*K*BTop[-1, 0, -1, 5] - 
    (delta*BTop[-1, 0, 1, 1])/(2*K) - (3*delta*K^3*BTop[-1, 0, 1, 5])/2 - 
    (delta*BTop[-1, 1, -3, 4])/(2*K) - (delta*BTop[-1, 1, -3, 4])/
     ((1 + delta*ep)*K) - (delta^2*ep*BTop[-1, 1, -3, 4])/
     ((1 + delta*ep)*K) - (3*delta*BTop[-1, 1, -2, 3])/(2*(1 + delta*ep)*K) - 
    (3*delta^2*ep*BTop[-1, 1, -2, 3])/(2*(1 + delta*ep)*K) + 
    (delta*BTop[-1, 1, -1, 2])/K + (delta*BTop[-1, 1, -1, 2])/
     ((1 + delta*ep)*K) + (delta^2*ep*BTop[-1, 1, -1, 2])/
     ((1 + delta*ep)*K) + delta*K*BTop[-1, 1, -1, 4] + 
    (2*delta*K*BTop[-1, 1, -1, 4])/(1 + delta*ep) + 
    (2*delta^2*ep*K*BTop[-1, 1, -1, 4])/(1 + delta*ep) + 
    (3*delta*BTop[-1, 1, 0, 1])/(2*(1 + delta*ep)*K) + 
    (3*delta^2*ep*BTop[-1, 1, 0, 1])/(2*(1 + delta*ep)*K) + 
    (3*delta*K*BTop[-1, 1, 0, 3])/(2*(1 + delta*ep)) + 
    (3*delta^2*ep*K*BTop[-1, 1, 0, 3])/(2*(1 + delta*ep)) - 
    (delta*BTop[-1, 1, 1, 0])/(2*K) - delta*K*BTop[-1, 1, 1, 2] + 
    (delta*K*BTop[-1, 1, 1, 2])/(1 + delta*ep) + 
    (delta^2*ep*K*BTop[-1, 1, 1, 2])/(1 + delta*ep) - 
    (delta*K^3*BTop[-1, 1, 1, 4])/2 - (delta*K^3*BTop[-1, 1, 1, 4])/
     (1 + delta*ep) - (delta^2*ep*K^3*BTop[-1, 1, 1, 4])/(1 + delta*ep) - 
    (delta*BTop[-1, 2, -3, 3])/(2*(1 + delta*ep)*K) - 
    (delta^2*ep*BTop[-1, 2, -3, 3])/(2*(1 + delta*ep)*K) - 
    (3*delta*BTop[-1, 2, -2, 2])/(2*(1 + delta*ep)*K) - 
    (3*delta^2*ep*BTop[-1, 2, -2, 2])/(2*(1 + delta*ep)*K) + 
    (delta*BTop[-1, 2, -1, 1])/(2*(1 + delta*ep)*K) + 
    (delta^2*ep*BTop[-1, 2, -1, 1])/(2*(1 + delta*ep)*K) + 
    (delta*K*BTop[-1, 2, -1, 3])/(1 + delta*ep) + 
    (delta^2*ep*K*BTop[-1, 2, -1, 3])/(1 + delta*ep) + 
    (3*delta*BTop[-1, 2, 0, 0])/(2*(1 + delta*ep)*K) + 
    (3*delta^2*ep*BTop[-1, 2, 0, 0])/(2*(1 + delta*ep)*K) + 
    (3*delta*K*BTop[-1, 2, 0, 2])/(2*(1 + delta*ep)) + 
    (3*delta^2*ep*K*BTop[-1, 2, 0, 2])/(2*(1 + delta*ep)) - 
    (delta*K*BTop[-1, 2, 1, 1])/(2*(1 + delta*ep)) - 
    (delta^2*ep*K*BTop[-1, 2, 1, 1])/(2*(1 + delta*ep)) - 
    (delta*K^3*BTop[-1, 2, 1, 3])/(2*(1 + delta*ep)) - 
    (delta^2*ep*K^3*BTop[-1, 2, 1, 3])/(2*(1 + delta*ep)) + 
    (3*delta*BTop[0, 0, -3, 4])/(2*K) + (3*delta*BTop[0, 0, -2, 3])/(2*K) - 
    (2*delta*BTop[0, 0, -1, 2])/K - 3*delta*K*BTop[0, 0, -1, 4] - 
    (3*delta*BTop[0, 0, 0, 1])/(2*K) - (3*delta*K*BTop[0, 0, 0, 3])/2 + 
    (delta*BTop[0, 0, 1, 0])/(2*K) + (3*delta*K^3*BTop[0, 0, 1, 4])/2 + 
    (delta*BTop[0, 1, -3, 3])/(2*K) + (delta*BTop[0, 1, -3, 3])/
     (2*(1 + delta*ep)*K) + (delta^2*ep*BTop[0, 1, -3, 3])/
     (2*(1 + delta*ep)*K) + (3*delta*BTop[0, 1, -2, 2])/(2*K) + 
    (3*delta*BTop[0, 1, -2, 2])/(2*(1 + delta*ep)*K) + 
    (3*delta^2*ep*BTop[0, 1, -2, 2])/(2*(1 + delta*ep)*K) - 
    (delta*BTop[0, 1, -1, 1])/(2*K) - (delta*BTop[0, 1, -1, 1])/
     (2*(1 + delta*ep)*K) - (delta^2*ep*BTop[0, 1, -1, 1])/
     (2*(1 + delta*ep)*K) - delta*K*BTop[0, 1, -1, 3] - 
    (delta*K*BTop[0, 1, -1, 3])/(1 + delta*ep) - 
    (delta^2*ep*K*BTop[0, 1, -1, 3])/(1 + delta*ep) - 
    (3*delta*BTop[0, 1, 0, 0])/(2*K) - (3*delta*BTop[0, 1, 0, 0])/
     (2*(1 + delta*ep)*K) - (3*delta^2*ep*BTop[0, 1, 0, 0])/
     (2*(1 + delta*ep)*K) - (3*delta*K*BTop[0, 1, 0, 2])/2 - 
    (3*delta*K*BTop[0, 1, 0, 2])/(2*(1 + delta*ep)) - 
    (3*delta^2*ep*K*BTop[0, 1, 0, 2])/(2*(1 + delta*ep)) + 
    (delta*K*BTop[0, 1, 1, 1])/2 + (delta*K*BTop[0, 1, 1, 1])/
     (2*(1 + delta*ep)) + (delta^2*ep*K*BTop[0, 1, 1, 1])/
     (2*(1 + delta*ep)) + (delta*K^3*BTop[0, 1, 1, 3])/2 + 
    (delta*K^3*BTop[0, 1, 1, 3])/(2*(1 + delta*ep)) + 
    (delta^2*ep*K^3*BTop[0, 1, 1, 3])/(2*(1 + delta*ep)) - 
    (delta*BTop[1, 0, -3, 3])/(2*K) - (3*delta*BTop[1, 0, -2, 2])/(2*K) + 
    (delta*BTop[1, 0, -1, 1])/(2*K) + delta*K*BTop[1, 0, -1, 3] + 
    (3*delta*BTop[1, 0, 0, 0])/(2*K) + (3*delta*K*BTop[1, 0, 0, 2])/2 - 
    (delta*K*BTop[1, 0, 1, 1])/2 - (delta*K^3*BTop[1, 0, 1, 3])/2, 
   delta*ep*K*BTop[1, -1, 1, 2], delta*ep*K*BTop[0, 0, 1, 2], 
   -(delta*ep*BTop[0, -1, -1, 4]) + delta*ep*K^2*BTop[0, -1, 1, 4] - 
    (delta*ep*BTop[0, 0, -1, 3])/2 + (delta*ep*BTop[0, 0, 1, 1])/2 + 
    (delta*ep*K^2*BTop[0, 0, 1, 3])/2 + (delta*ep*BTop[1, -1, -1, 3])/2 - 
    (delta*ep*BTop[1, -1, 1, 1])/2 - (delta*ep*K^2*BTop[1, -1, 1, 3])/2, 
   -(delta*ep*K*BTop[0, 0, 1, 2]), -(delta*ep*K*BTop[-1, 1, 1, 2]), 
   delta*ep*BTop[-1, 0, -1, 4] - delta*ep*K^2*BTop[-1, 0, 1, 4] + 
    (delta*ep*BTop[-1, 1, -1, 3])/2 - (delta*ep*BTop[-1, 1, 1, 1])/2 - 
    (delta*ep*K^2*BTop[-1, 1, 1, 3])/2 - (delta*ep*BTop[0, 0, -1, 3])/2 + 
    (delta*ep*BTop[0, 0, 1, 1])/2 + (delta*ep*K^2*BTop[0, 0, 1, 3])/2, 
   delta^2*ep*BTop[0, -1, -1, 4] + (3*delta^2*ep*BTop[0, -1, 0, 3])/2 - 
    (delta^2*ep*BTop[0, -1, 1, 2])/2 - delta^2*ep*K^2*BTop[0, -1, 1, 4] - 
    (delta^2*ep*K^2*BTop[0, -1, 2, 3])/2 + (delta^2*ep*BTop[0, 0, -1, 3])/2 + 
    2*delta^2*ep*BTop[0, 0, 0, 2] + (3*delta^2*ep*BTop[0, 0, 1, 1])/2 - 
    (delta^2*ep*K^2*BTop[0, 0, 1, 3])/2 - (delta^2*ep*K^2*BTop[0, 0, 2, 2])/
     2 - (delta^2*ep*BTop[1, -1, -1, 3])/2 - 2*delta^2*ep*BTop[1, -1, 0, 2] - 
    (3*delta^2*ep*BTop[1, -1, 1, 1])/2 + (delta^2*ep*K^2*BTop[1, -1, 1, 3])/
     2 + (delta^2*ep*K^2*BTop[1, -1, 2, 2])/2, 
   delta^2*ep*BTop[-1, 0, -1, 4] + (3*delta^2*ep*BTop[-1, 0, 0, 3])/2 - 
    (delta^2*ep*BTop[-1, 0, 1, 2])/2 - delta^2*ep*K^2*BTop[-1, 0, 1, 4] - 
    (delta^2*ep*K^2*BTop[-1, 0, 2, 3])/2 + (delta^2*ep*BTop[-1, 1, -1, 3])/
     2 + 2*delta^2*ep*BTop[-1, 1, 0, 2] + (3*delta^2*ep*BTop[-1, 1, 1, 1])/
     2 - (delta^2*ep*K^2*BTop[-1, 1, 1, 3])/2 - 
    (delta^2*ep*K^2*BTop[-1, 1, 2, 2])/2 - (delta^2*ep*BTop[0, 0, -1, 3])/2 - 
    2*delta^2*ep*BTop[0, 0, 0, 2] - (3*delta^2*ep*BTop[0, 0, 1, 1])/2 + 
    (delta^2*ep*K^2*BTop[0, 0, 1, 3])/2 + (delta^2*ep*K^2*BTop[0, 0, 2, 2])/
     2, (-2*delta^2*ep*BTop[-1, -1, -3, 6])/K - 
    (9*delta^2*ep*BTop[-1, -1, -2, 5])/(4*K) + 
    (5*delta^2*ep*BTop[-1, -1, -1, 4])/(2*K) + 
    4*delta^2*ep*K*BTop[-1, -1, -1, 6] + (9*delta^2*ep*BTop[-1, -1, 0, 3])/
     (4*K) + 3*delta^2*ep*K*BTop[-1, -1, 0, 5] - 
    (delta^2*ep*BTop[-1, -1, 1, 2])/(2*K) - (delta^2*ep*K*BTop[-1, -1, 1, 4])/
     2 - 2*delta^2*ep*K^3*BTop[-1, -1, 1, 6] + 
    (delta^2*ep*K*BTop[-1, -1, 2, 3])/4 - 
    (3*delta^2*ep*K^3*BTop[-1, -1, 2, 5])/4 - 
    (5*delta^2*ep*BTop[-1, 0, -3, 5])/(4*K) - 
    (11*delta^2*ep*BTop[-1, 0, -2, 4])/(4*K) + 
    (3*delta^2*ep*BTop[-1, 0, -1, 3])/(4*K) + 
    (5*delta^2*ep*K*BTop[-1, 0, -1, 5])/2 + (11*delta^2*ep*BTop[-1, 0, 0, 2])/
     (4*K) + (7*delta^2*ep*K*BTop[-1, 0, 0, 4])/2 + 
    (delta^2*ep*BTop[-1, 0, 1, 1])/(2*K) + (delta^2*ep*K*BTop[-1, 0, 1, 3])/
     4 - (5*delta^2*ep*K^3*BTop[-1, 0, 1, 5])/4 + 
    (delta^2*ep*K*BTop[-1, 0, 2, 2])/4 - (3*delta^2*ep*K^3*BTop[-1, 0, 2, 4])/
     4 - (delta^2*ep*BTop[-1, 1, -3, 4])/(4*K) - 
    (delta^2*ep*BTop[-1, 1, -2, 3])/K - (delta^2*ep*BTop[-1, 1, -1, 2])/
     (2*K) + (delta^2*ep*K*BTop[-1, 1, -1, 4])/2 + 
    (delta^2*ep*BTop[-1, 1, 0, 1])/K + (5*delta^2*ep*K*BTop[-1, 1, 0, 3])/4 + 
    (3*delta^2*ep*BTop[-1, 1, 1, 0])/(4*K) + (delta^2*ep*K*BTop[-1, 1, 1, 2])/
     2 - (delta^2*ep*K^3*BTop[-1, 1, 1, 4])/4 - 
    (delta^2*ep*K*BTop[-1, 1, 2, 1])/4 - (delta^2*ep*K^3*BTop[-1, 1, 2, 3])/
     4 + (5*delta^2*ep*BTop[0, -1, -3, 5])/(4*K) + 
    (11*delta^2*ep*BTop[0, -1, -2, 4])/(4*K) - 
    (3*delta^2*ep*BTop[0, -1, -1, 3])/(4*K) - 
    (5*delta^2*ep*K*BTop[0, -1, -1, 5])/2 - (11*delta^2*ep*BTop[0, -1, 0, 2])/
     (4*K) - (7*delta^2*ep*K*BTop[0, -1, 0, 4])/2 - 
    (delta^2*ep*BTop[0, -1, 1, 1])/(2*K) - (delta^2*ep*K*BTop[0, -1, 1, 3])/
     4 + (5*delta^2*ep*K^3*BTop[0, -1, 1, 5])/4 - 
    (delta^2*ep*K*BTop[0, -1, 2, 2])/4 + (3*delta^2*ep*K^3*BTop[0, -1, 2, 4])/
     4 + (delta^2*ep*BTop[0, 0, -3, 4])/(2*K) + 
    (2*delta^2*ep*BTop[0, 0, -2, 3])/K + (delta^2*ep*BTop[0, 0, -1, 2])/K - 
    delta^2*ep*K*BTop[0, 0, -1, 4] - (2*delta^2*ep*BTop[0, 0, 0, 1])/K - 
    (5*delta^2*ep*K*BTop[0, 0, 0, 3])/2 - (3*delta^2*ep*BTop[0, 0, 1, 0])/
     (2*K) - delta^2*ep*K*BTop[0, 0, 1, 2] + 
    (delta^2*ep*K^3*BTop[0, 0, 1, 4])/2 + (delta^2*ep*K*BTop[0, 0, 2, 1])/2 + 
    (delta^2*ep*K^3*BTop[0, 0, 2, 3])/2 - (delta^2*ep*BTop[1, -1, -3, 4])/
     (4*K) - (delta^2*ep*BTop[1, -1, -2, 3])/K - 
    (delta^2*ep*BTop[1, -1, -1, 2])/(2*K) + (delta^2*ep*K*BTop[1, -1, -1, 4])/
     2 + (delta^2*ep*BTop[1, -1, 0, 1])/K + 
    (5*delta^2*ep*K*BTop[1, -1, 0, 3])/4 + (3*delta^2*ep*BTop[1, -1, 1, 0])/
     (4*K) + (delta^2*ep*K*BTop[1, -1, 1, 2])/2 - 
    (delta^2*ep*K^3*BTop[1, -1, 1, 4])/4 - (delta^2*ep*K*BTop[1, -1, 2, 1])/
     4 - (delta^2*ep*K^3*BTop[1, -1, 2, 3])/4, 
   -(delta^2*ep^2*K*BTop[0, -1, 2, 2]), -(delta^2*ep^2*K*BTop[-1, 0, 2, 2]), 
   delta^2*ep^2*BTop[-1, -1, 0, 4] - delta^2*ep^2*K^2*BTop[-1, -1, 2, 4] + 
    (delta^2*ep^2*BTop[-1, 0, 0, 3])/2 - (delta^2*ep^2*BTop[-1, 0, 2, 1])/2 - 
    (delta^2*ep^2*K^2*BTop[-1, 0, 2, 3])/2 - (delta^2*ep^2*BTop[0, -1, 0, 3])/
     2 + (delta^2*ep^2*BTop[0, -1, 2, 1])/2 + 
    (delta^2*ep^2*K^2*BTop[0, -1, 2, 3])/2, -BDelta[1, 1, 1], 
   -BDelta[1, 1, 1], BDelta[0, -1, 3]/(2*K) - BDelta[0, 1, 1]/(2*K) - 
    (K*BDelta[0, 1, 3])/2, -BDelta[1, 1, 2], -BDelta[1, 1, 2], 
   BDelta[0, -1, 4]/K - BDelta[0, 1, 2]/K - K*BDelta[0, 1, 4], 
   -BDelta[1, 2, 2], -BDelta[1, 2, 2], BDelta[0, 0, 4]/K - 
    BDelta[0, 2, 2]/K - K*BDelta[0, 2, 4], -BTop[1, 0, 0, 0], 
   -BTop[0, 1, 0, 0], BTop[0, 1, -2, 1]/(2*K) - BTop[0, 1, 0, -1]/(2*K) - 
    (K*BTop[0, 1, 0, 1])/2 - BTop[1, 0, -2, 1]/(2*K) + 
    BTop[1, 0, 0, -1]/(2*K) + (K*BTop[1, 0, 0, 1])/2, -BTop[1, 0, 0, 1], 
   -BTop[0, 1, 0, 1], BTop[0, 0, -2, 3]/(2*K) - BTop[0, 0, 0, 1]/(2*K) - 
    (K*BTop[0, 0, 0, 3])/2 + BTop[0, 1, -2, 2]/(2*K) - 
    BTop[0, 1, 0, 0]/(2*K) - (K*BTop[0, 1, 0, 2])/2 - 
    BTop[1, 0, -2, 2]/(2*K) + BTop[1, 0, 0, 0]/(2*K) + 
    (K*BTop[1, 0, 0, 2])/2, -BTop[1, -1, 0, 0], -BTop[0, 0, 0, 0], 
   BTop[0, 0, -2, 1]/(2*K) - BTop[0, 0, 0, -1]/(2*K) - 
    (K*BTop[0, 0, 0, 1])/2 - BTop[1, -1, -2, 1]/(2*K) + 
    BTop[1, -1, 0, -1]/(2*K) + (K*BTop[1, -1, 0, 1])/2, -BTop[1, 0, 0, 2], 
   -BTop[0, 1, 0, 2], BTop[0, 0, -2, 4]/K - BTop[0, 0, 0, 2]/K - 
    K*BTop[0, 0, 0, 4] + BTop[0, 1, -2, 3]/(2*K) - BTop[0, 1, 0, 1]/(2*K) - 
    (K*BTop[0, 1, 0, 3])/2 - BTop[1, 0, -2, 3]/(2*K) + 
    BTop[1, 0, 0, 1]/(2*K) + (K*BTop[1, 0, 0, 3])/2, -BTop[1, 0, 0, 3], 
   -BTop[0, 1, 0, 3], (3*BTop[0, 0, -2, 5])/(2*K) - 
    (3*BTop[0, 0, 0, 3])/(2*K) - (3*K*BTop[0, 0, 0, 5])/2 + 
    BTop[0, 1, -2, 4]/(2*K) - BTop[0, 1, 0, 2]/(2*K) - 
    (K*BTop[0, 1, 0, 4])/2 - BTop[1, 0, -2, 4]/(2*K) + 
    BTop[1, 0, 0, 2]/(2*K) + (K*BTop[1, 0, 0, 4])/2, -BTop[1, 0, 1, 2], 
   -BTop[0, 1, 1, 2], BTop[0, 0, -1, 4]/K - BTop[0, 0, 1, 2]/K - 
    K*BTop[0, 0, 1, 4] + BTop[0, 1, -1, 3]/(2*K) - BTop[0, 1, 1, 1]/(2*K) - 
    (K*BTop[0, 1, 1, 3])/2 - BTop[1, 0, -1, 3]/(2*K) + 
    BTop[1, 0, 1, 1]/(2*K) + (K*BTop[1, 0, 1, 3])/2, -BTop[1, 0, 2, 2], 
   -BTop[0, 1, 2, 2], BTop[0, 0, 0, 4]/K - BTop[0, 0, 2, 2]/K - 
    K*BTop[0, 0, 2, 4] + BTop[0, 1, 0, 3]/(2*K) - BTop[0, 1, 2, 1]/(2*K) - 
    (K*BTop[0, 1, 2, 3])/2 - BTop[1, 0, 0, 3]/(2*K) + 
    BTop[1, 0, 2, 1]/(2*K) + (K*BTop[1, 0, 2, 3])/2}, 
 "Checks" -> <|"TimeSum" -> True, "TopMomentumSymmetry" -> True, 
   "DeltaMomentumSymmetry" -> True, "NegativePochhammer" -> True, 
   "PochhammerRecurrence" -> True, "RadialDlogGeometry" -> True, 
   "BaikovDerivative" -> True, "ContactHasNoLoopTimeSource" -> True, 
   "BareIntegralDerivativeTargets" -> True, "EqualRegulatorFirstThree" -> 
    True|>, "Settings" -> <|"Sign" -> 1, "Equations" -> 34620, 
   "Integrals" -> 18886, "DeltaTargets" -> 11, "TopTargets" -> 163, 
   "ConsistencyChecks" -> <|"TimeSum" -> True, "TopMomentumSymmetry" -> True, 
     "DeltaMomentumSymmetry" -> True|>, "SpecializationAfterReduction" -> 
    {d -> 3 - 2*ep, rho1 -> delta*ep, rho2 -> delta*ep}, 
   "CurrentRadialSeed" -> Jp[0, 0, 0, 1] + 2*Jp[0, 0, 1, 0] + 
     Jp[0, 0, 2, -1] - K^2*Jp[0, 0, 2, 1], "DirectSpatialKDerivative" -> 
    True, "Preflight" -> <|"TimeSum" -> True, "TopMomentumSymmetry" -> True, 
     "DeltaMomentumSymmetry" -> True, "NegativePochhammer" -> True, 
     "PochhammerRecurrence" -> True, "RadialDlogGeometry" -> True, 
     "BaikovDerivative" -> True, "ContactHasNoLoopTimeSource" -> True, 
     "BareIntegralDerivativeTargets" -> True, "EqualRegulatorFirstThree" -> 
      True|>, "SeedRanges" -> {{-3, 4}, {-6, 8}, {-5, 9}}|>|>
