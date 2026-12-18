<|"Regulators" -> {d -> 3 - 2*ep, rho1 -> delta*ep, rho2 -> delta*ep}, 
 "Masters" -> {BDelta[0, 1, 1], BDelta[0, 1, 2], BDelta[0, 2, 2], 
   BTop[0, 0, 0, 0], BTop[0, 0, 0, 1], BTop[0, -1, 0, 0], BTop[0, 0, 0, 2], 
   BTop[0, 0, 0, 3], BTop[0, 0, 1, 2], BTop[0, 0, 2, 2]}, 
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
   delta^2*ep^2*K*BTop[-1, -1, 2, 2]}, "ReducedBasis" -> 
  {((1 - 4*ep + 4*ep^2)*(k1 + k2)*BDelta[0, 1, 1])/(ep^2*K), 
   ((-1 + 4*ep)*(k1 + k2)*BDelta[0, 1, 2])/ep, (K*k1 + K*k2)*BDelta[0, 2, 2], 
   ((2*K^2 - 8*ep*K^2 + 8*ep^2*K^2 - 8*delta*ep^2*K^2 - 8*delta^2*ep^2*K^2 + 
       16*delta*ep^3*K^2 + 16*delta^2*ep^3*K^2 - 3*k1^2 + 14*ep*k1^2 - 
       3*delta*ep*k1^2 - 20*ep^2*k1^2 + 14*delta*ep^2*k1^2 + 8*ep^3*k1^2 - 
       20*delta*ep^3*k1^2 + 8*delta*ep^4*k1^2 - 6*delta*ep*k1*k2 + 
       28*delta*ep^2*k1*k2 - 40*delta*ep^3*k1*k2 + 16*delta*ep^4*k1*k2 - 
       3*k2^2 + 14*ep*k2^2 - 3*delta*ep*k2^2 - 20*ep^2*k2^2 + 
       14*delta*ep^2*k2^2 + 8*ep^3*k2^2 - 20*delta*ep^3*k2^2 + 
       8*delta*ep^4*k2^2)*BDelta[0, 1, 1])/(2*ep^2*(-3 + 2*ep)*(1 + delta*ep)*
      K*(k1 - k2)) + (4*(-(delta*K^2) + 5*delta*ep*K^2 + 3*delta^2*ep*K^2 - 
       8*delta*ep^2*K^2 - 10*delta^2*ep^2*K^2 - 2*delta^3*ep^2*K^2 + 
       4*delta*ep^3*K^2 + 8*delta^2*ep^3*K^2 + 4*delta^3*ep^3*K^2 + 
       3*delta*k1*k2 - 17*delta*ep*k1*k2 - 3*delta^2*ep*k1*k2 + 
       34*delta*ep^2*k1*k2 + 14*delta^2*ep^2*k1*k2 - 28*delta*ep^3*k1*k2 - 
       20*delta^2*ep^3*k1*k2 + 8*delta*ep^4*k1*k2 + 8*delta^2*ep^4*k1*k2)*
      BTop[0, -1, 0, 0])/((-1 + ep)*ep*(1 + delta*ep)*K^3*(k1 - k2)) + 
    (2*(-3*delta*ep*K^2*k1 + 14*delta*ep^2*K^2*k1 + 6*delta^2*ep^2*K^2*k1 - 
       20*delta*ep^3*K^2*k1 - 16*delta^2*ep^3*K^2*k1 + 8*delta*ep^4*K^2*k1 + 
       8*delta^2*ep^4*K^2*k1 + 2*K^2*k2 - 10*ep*K^2*k2 - 3*delta*ep*K^2*k2 + 
       16*ep^2*K^2*k2 + 6*delta*ep^2*K^2*k2 - 2*delta^2*ep^2*K^2*k2 - 
       8*ep^3*K^2*k2 + 4*delta*ep^3*K^2*k2 + 8*delta^2*ep^3*K^2*k2 - 
       8*delta*ep^4*K^2*k2 - 8*delta^2*ep^4*K^2*k2 - 6*k1^2*k2 + 
       34*ep*k1^2*k2 + 3*delta*ep*k1^2*k2 - 68*ep^2*k1^2*k2 - 
       14*delta*ep^2*k1^2*k2 + 56*ep^3*k1^2*k2 + 20*delta*ep^3*k1^2*k2 - 
       16*ep^4*k1^2*k2 - 8*delta*ep^4*k1^2*k2 + 3*delta*ep*k1*k2^2 - 
       14*delta*ep^2*k1*k2^2 + 20*delta*ep^3*k1*k2^2 - 8*delta*ep^4*k1*k2^2)*
      BTop[0, 0, 0, 0])/((-1 + ep)*ep^2*(1 + delta*ep)*K^3*(k1 - k2)) - 
    (2*(K^4 - 4*ep*K^4 + 4*ep^2*K^4 - 4*delta*ep^2*K^4 - 4*delta^2*ep^2*K^4 + 
       8*delta*ep^3*K^4 + 8*delta^2*ep^3*K^4 - 3*K^2*k1^2 + 14*ep*K^2*k1^2 - 
       20*ep^2*K^2*k1^2 + 6*delta*ep^2*K^2*k1^2 + 3*delta^2*ep^2*K^2*k1^2 + 
       8*ep^3*K^2*k1^2 - 16*delta*ep^3*K^2*k1^2 - 8*delta^2*ep^3*K^2*k1^2 + 
       8*delta*ep^4*K^2*k1^2 + 4*delta^2*ep^4*K^2*k1^2 - 
       6*delta^2*ep^2*K^2*k1*k2 + 16*delta^2*ep^3*K^2*k1*k2 - 
       8*delta^2*ep^4*K^2*k1*k2 - 3*K^2*k2^2 + 14*ep*K^2*k2^2 - 
       20*ep^2*K^2*k2^2 + 6*delta*ep^2*K^2*k2^2 + 3*delta^2*ep^2*K^2*k2^2 + 
       8*ep^3*K^2*k2^2 - 16*delta*ep^3*K^2*k2^2 - 8*delta^2*ep^3*K^2*k2^2 + 
       8*delta*ep^4*K^2*k2^2 + 4*delta^2*ep^4*K^2*k2^2 + 9*k1^2*k2^2 - 
       48*ep*k1^2*k2^2 + 88*ep^2*k1^2*k2^2 - 64*ep^3*k1^2*k2^2 + 
       16*ep^4*k1^2*k2^2)*BTop[0, 0, 0, 1])/(ep^2*(-3 + 2*ep)*(1 + delta*ep)*
      K^3*(k1 - k2)), (-2*(-k1 + 2*ep*k1 - delta*ep*k1 + 2*delta*ep^2*k1 - 
       delta*ep*k2 + 2*delta*ep^2*k2)*BDelta[0, 1, 1])/
     (ep*(1 + delta*ep)*(k1 - k2)) - 
    (8*(-3*delta*k2 + 11*delta*ep*k2 + 3*delta^2*ep*k2 - 12*delta*ep^2*k2 - 
       8*delta^2*ep^2*k2 + 4*delta*ep^3*k2 + 4*delta^2*ep^3*k2)*
      BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*K^2*(k1 - k2)) + 
    (4*(-6*k1*k2 + 22*ep*k1*k2 + 3*delta*ep*k1*k2 - 24*ep^2*k1*k2 - 
       8*delta*ep^2*k1*k2 + 8*ep^3*k1*k2 + 4*delta*ep^3*k1*k2 + 
       3*delta*ep*k2^2 - 8*delta*ep^2*k2^2 + 4*delta*ep^3*k2^2)*
      BTop[0, 0, 0, 0])/((-1 + ep)*ep*(1 + delta*ep)*K^2*(k1 - k2)) + 
    (4*(-(K^2*k1) + 2*ep*K^2*k1 - delta*ep*K^2*k1 + 2*delta*ep^2*K^2*k1 - 
       delta*ep*K^2*k2 + 2*delta*ep^2*K^2*k2 + 3*k1*k2^2 - 8*ep*k1*k2^2 + 
       4*ep^2*k1*k2^2)*BTop[0, 0, 0, 1])/(ep*(1 + delta*ep)*K^2*(k1 - k2)), 
   (-2*(-(delta*ep*k1) + 2*delta*ep^2*k1 - k2 + 2*ep*k2 - delta*ep*k2 + 
       2*delta*ep^2*k2)*BDelta[0, 1, 1])/(ep*(1 + delta*ep)*(k1 - k2)) - 
    (8*(-3*delta*k1 + 11*delta*ep*k1 + 3*delta^2*ep*k1 - 12*delta*ep^2*k1 - 
       8*delta^2*ep^2*k1 + 4*delta*ep^3*k1 + 4*delta^2*ep^3*k1)*
      BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*K^2*(k1 - k2)) + 
    (4*(-6*k1^2 + 22*ep*k1^2 + 3*delta*ep*k1^2 - 24*ep^2*k1^2 - 
       8*delta*ep^2*k1^2 + 8*ep^3*k1^2 + 4*delta*ep^3*k1^2 + 
       3*delta*ep*k1*k2 - 8*delta*ep^2*k1*k2 + 4*delta*ep^3*k1*k2)*
      BTop[0, 0, 0, 0])/((-1 + ep)*ep*(1 + delta*ep)*K^2*(k1 - k2)) + 
    (4*(-(delta*ep*K^2*k1) + 2*delta*ep^2*K^2*k1 - K^2*k2 + 2*ep*K^2*k2 - 
       delta*ep*K^2*k2 + 2*delta*ep^2*K^2*k2 + 3*k1^2*k2 - 8*ep*k1^2*k2 + 
       4*ep^2*k1^2*k2)*BTop[0, 0, 0, 1])/(ep*(1 + delta*ep)*K^2*(k1 - k2)), 
   ((K + 2*delta*ep*K)*BDelta[0, 1, 1])/((1 + delta*ep)*(k1 - k2)) + 
    K*BDelta[0, 1, 2] + (4*(3*delta*ep - 5*delta*ep^2 - 3*delta^2*ep^2 + 
       2*delta*ep^3 + 2*delta^2*ep^3)*BTop[0, -1, 0, 0])/
     ((-1 + ep)*(1 + delta*ep)*K*(k1 - k2)) - 
    (2*(6*k1 - 10*ep*k1 - 3*delta*ep*k1 + 4*ep^2*k1 + 2*delta*ep^2*k1 - 
       3*delta*ep*k2 + 2*delta*ep^2*k2)*BTop[0, 0, 0, 0])/
     ((-1 + ep)*(1 + delta*ep)*K*(k1 - k2)) - 
    (2*(K^2 + 2*delta*ep*K^2 - 3*k1*k2 + 2*ep*k1*k2)*BTop[0, 0, 0, 1])/
     ((1 + delta*ep)*K*(k1 - k2)) - K*BTop[0, 0, 0, 2] - 
    K*k2*BTop[0, 0, 1, 2], ((K + 2*delta*ep*K)*BDelta[0, 1, 1])/
     ((1 + delta*ep)*(k1 - k2)) + K*BDelta[0, 1, 2] + 
    (4*(3*delta*ep - 5*delta*ep^2 - 3*delta^2*ep^2 + 2*delta*ep^3 + 
       2*delta^2*ep^3)*BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*K*
      (k1 - k2)) - (2*(6*k1 - 10*ep*k1 - 3*delta*ep*k1 + 4*ep^2*k1 + 
       2*delta*ep^2*k1 - 3*delta*ep*k2 + 2*delta*ep^2*k2)*BTop[0, 0, 0, 0])/
     ((-1 + ep)*(1 + delta*ep)*K*(k1 - k2)) - 
    (2*(K^2 + 2*delta*ep*K^2 - 3*k1*k2 + 2*ep*k1*k2)*BTop[0, 0, 0, 1])/
     ((1 + delta*ep)*K*(k1 - k2)) - K*BTop[0, 0, 0, 2] + 
    K*k1*BTop[0, 0, 1, 2], 
   ((-2*K^2 - 2*ep*K^2 - 3*delta*ep*K^2 + 4*ep^2*K^2 - 8*delta*ep^2*K^2 - 
       4*delta^2*ep^2*K^2 - 4*delta^2*ep^3*K^2 + 8*delta*ep^4*K^2 + 
       8*delta^2*ep^4*K^2 - 3*delta*ep*k1*k2 + 2*delta*ep^2*k1*k2 + 
       12*delta*ep^3*k1*k2 - 8*delta*ep^4*k1*k2)*BDelta[0, 1, 1])/
     (ep^2*(-3 + 2*ep)*(1 + delta*ep)*(-K^2 + k1*k2)) + 
    ((-(K^2*k1) - 4*ep*K^2*k1 - 4*delta*ep*K^2*k1 + K^2*k2 + 4*ep*K^2*k2 + 
       4*delta*ep*K^2*k2 - k1^2*k2 + 4*ep*k1^2*k2 + k1*k2^2 - 4*ep*k1*k2^2)*
      BDelta[0, 1, 2])/(2*ep*(K^2 - k1*k2)) - 
    (4*(-(delta*K^2) + 5*delta*ep*K^2 + 3*delta^2*ep*K^2 + 4*delta*ep^2*K^2 - 
       4*delta^2*ep^2*K^2 - 2*delta^3*ep^2*K^2 - 16*delta*ep^3*K^2 - 
       14*delta^2*ep^3*K^2 - 2*delta^3*ep^3*K^2 + 8*delta*ep^4*K^2 + 
       12*delta^2*ep^4*K^2 + 4*delta^3*ep^4*K^2 + 3*delta*k1*k2 - 
       5*delta*ep*k1*k2 - 3*delta^2*ep*k1*k2 - 10*delta*ep^2*k1*k2 + 
       2*delta^2*ep^2*k1*k2 + 20*delta*ep^3*k1*k2 + 12*delta^2*ep^3*k1*k2 - 
       8*delta*ep^4*k1*k2 - 8*delta^2*ep^4*k1*k2)*BTop[0, -1, 0, 0])/
     ((-1 + ep)*ep*(1 + delta*ep)*K^2*(K^2 - k1*k2)) - 
    (2*(-3*delta*ep*K^2*k1 - 24*ep^2*K^2*k1 + 2*delta*ep^2*K^2*k1 + 
       6*delta^2*ep^2*K^2*k1 + 40*ep^3*K^2*k1 + 12*delta*ep^3*K^2*k1 - 
       10*delta^2*ep^3*K^2*k1 - 16*ep^4*K^2*k1 - 8*delta*ep^4*K^2*k1 + 
       4*delta^2*ep^4*K^2*k1 + 2*K^2*k2 - 10*ep*K^2*k2 - 3*delta*ep*K^2*k2 + 
       16*ep^2*K^2*k2 + 6*delta*ep^2*K^2*k2 - 2*delta^2*ep^2*K^2*k2 - 
       8*ep^3*K^2*k2 + 16*delta*ep^3*K^2*k2 + 14*delta^2*ep^3*K^2*k2 - 
       16*delta*ep^4*K^2*k2 - 12*delta^2*ep^4*K^2*k2 - 6*k1^2*k2 + 
       10*ep*k1^2*k2 + 3*delta*ep*k1^2*k2 + 20*ep^2*k1^2*k2 - 
       2*delta*ep^2*k1^2*k2 - 40*ep^3*k1^2*k2 - 12*delta*ep^3*k1^2*k2 + 
       16*ep^4*k1^2*k2 + 8*delta*ep^4*k1^2*k2 + 3*delta*ep*k1*k2^2 - 
       2*delta*ep^2*k1*k2^2 - 12*delta*ep^3*k1*k2^2 + 8*delta*ep^4*k1*k2^2)*
      BTop[0, 0, 0, 0])/((-1 + ep)*ep^2*(1 + delta*ep)*K^2*(K^2 - k1*k2)) - 
    (2*(K^4 - 16*ep*K^4 + 24*ep^2*K^4 - 22*delta*ep^2*K^4 - 
       4*delta^2*ep^2*K^4 - 8*ep^3*K^4 + 20*delta*ep^3*K^4 - 
       4*delta^2*ep^3*K^4 + 8*delta^2*ep^4*K^4 - 3*K^2*k1^2 + 
       14*ep*K^2*k1^2 - 20*ep^2*K^2*k1^2 + 6*delta*ep^2*K^2*k1^2 + 
       3*delta^2*ep^2*K^2*k1^2 + 8*ep^3*K^2*k1^2 - 16*delta*ep^3*K^2*k1^2 - 
       8*delta^2*ep^3*K^2*k1^2 + 8*delta*ep^4*K^2*k1^2 + 
       4*delta^2*ep^4*K^2*k1^2 + 36*ep^2*K^2*k1*k2 + 6*delta*ep^2*K^2*k1*k2 - 
       6*delta^2*ep^2*K^2*k1*k2 - 48*ep^3*K^2*k1*k2 + 
       8*delta*ep^3*K^2*k1*k2 + 16*delta^2*ep^3*K^2*k1*k2 + 
       16*ep^4*K^2*k1*k2 - 8*delta*ep^4*K^2*k1*k2 - 8*delta^2*ep^4*K^2*k1*
        k2 - 3*K^2*k2^2 + 14*ep*K^2*k2^2 - 20*ep^2*K^2*k2^2 + 
       6*delta*ep^2*K^2*k2^2 + 3*delta^2*ep^2*K^2*k2^2 + 8*ep^3*K^2*k2^2 - 
       16*delta*ep^3*K^2*k2^2 - 8*delta^2*ep^3*K^2*k2^2 + 
       8*delta*ep^4*K^2*k2^2 + 4*delta^2*ep^4*K^2*k2^2 + 9*k1^2*k2^2 - 
       12*ep*k1^2*k2^2 - 32*ep^2*k1^2*k2^2 + 48*ep^3*k1^2*k2^2 - 
       16*ep^4*k1^2*k2^2)*BTop[0, 0, 0, 1])/(ep^2*(-3 + 2*ep)*(1 + delta*ep)*
      K^2*(-K^2 + k1*k2)) + (2*(2*K^2*k1 + delta*K^2*k1 - 2*K^2*k2 - 
       delta*K^2*k2)*BTop[0, 0, 0, 2])/(K^2 - k1*k2) + 
    ((K^4 - K^2*k1^2 - K^2*k2^2 + k1^2*k2^2)*BTop[0, 0, 0, 3])/
     (ep*(K^2 - k1*k2)) + ((K^4 - K^2*k1^2 - delta*ep*K^2*k1^2 + 
       4*ep*K^2*k1*k2 + 2*delta*ep*K^2*k1*k2 - K^2*k2^2 - delta*ep*K^2*k2^2 + 
       k1^2*k2^2 - 4*ep*k1^2*k2^2)*BTop[0, 0, 1, 2])/(ep*(K^2 - k1*k2)), 
   (2*(K + 2*delta*ep*K)*BDelta[0, 1, 1])/((1 + delta*ep)*(k1 - k2)) + 
    2*K*BDelta[0, 1, 2] + ((-(K*k1) + K*k2)*BDelta[0, 2, 2])/2 + 
    (8*(3*delta*ep - 5*delta*ep^2 - 3*delta^2*ep^2 + 2*delta*ep^3 + 
       2*delta^2*ep^3)*BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*K*
      (k1 - k2)) - (4*(6*k1 - 10*ep*k1 - 3*delta*ep*k1 + 4*ep^2*k1 + 
       2*delta*ep^2*k1 - 3*delta*ep*k2 + 2*delta*ep^2*k2)*BTop[0, 0, 0, 0])/
     ((-1 + ep)*(1 + delta*ep)*K*(k1 - k2)) - 
    (4*(K^2 + 2*delta*ep*K^2 - 3*k1*k2 + 2*ep*k1*k2)*BTop[0, 0, 0, 1])/
     ((1 + delta*ep)*K*(k1 - k2)) - 2*K*BTop[0, 0, 0, 2] + 
    2*(K*k1 - K*k2)*BTop[0, 0, 1, 2] + K*k1*k2*BTop[0, 0, 2, 2]}, 
 "BasisTransform" -> {{((1 - 4*ep + 4*ep^2)*(k1 + k2))/(ep^2*K), 0, 0, 0, 0, 
    0, 0, 0, 0, 0}, {0, ((-1 + 4*ep)*(k1 + k2))/ep, 0, 0, 0, 0, 0, 0, 0, 0}, 
   {0, 0, K*k1 + K*k2, 0, 0, 0, 0, 0, 0, 0}, 
   {(2*K^2 - 8*ep*K^2 + 8*ep^2*K^2 - 8*delta*ep^2*K^2 - 8*delta^2*ep^2*K^2 + 
      16*delta*ep^3*K^2 + 16*delta^2*ep^3*K^2 - 3*k1^2 + 14*ep*k1^2 - 
      3*delta*ep*k1^2 - 20*ep^2*k1^2 + 14*delta*ep^2*k1^2 + 8*ep^3*k1^2 - 
      20*delta*ep^3*k1^2 + 8*delta*ep^4*k1^2 - 6*delta*ep*k1*k2 + 
      28*delta*ep^2*k1*k2 - 40*delta*ep^3*k1*k2 + 16*delta*ep^4*k1*k2 - 
      3*k2^2 + 14*ep*k2^2 - 3*delta*ep*k2^2 - 20*ep^2*k2^2 + 
      14*delta*ep^2*k2^2 + 8*ep^3*k2^2 - 20*delta*ep^3*k2^2 + 
      8*delta*ep^4*k2^2)/(2*ep^2*(-3 + 2*ep)*(1 + delta*ep)*K*(k1 - k2)), 0, 
    0, (2*(-3*delta*ep*K^2*k1 + 14*delta*ep^2*K^2*k1 + 
       6*delta^2*ep^2*K^2*k1 - 20*delta*ep^3*K^2*k1 - 
       16*delta^2*ep^3*K^2*k1 + 8*delta*ep^4*K^2*k1 + 8*delta^2*ep^4*K^2*k1 + 
       2*K^2*k2 - 10*ep*K^2*k2 - 3*delta*ep*K^2*k2 + 16*ep^2*K^2*k2 + 
       6*delta*ep^2*K^2*k2 - 2*delta^2*ep^2*K^2*k2 - 8*ep^3*K^2*k2 + 
       4*delta*ep^3*K^2*k2 + 8*delta^2*ep^3*K^2*k2 - 8*delta*ep^4*K^2*k2 - 
       8*delta^2*ep^4*K^2*k2 - 6*k1^2*k2 + 34*ep*k1^2*k2 + 
       3*delta*ep*k1^2*k2 - 68*ep^2*k1^2*k2 - 14*delta*ep^2*k1^2*k2 + 
       56*ep^3*k1^2*k2 + 20*delta*ep^3*k1^2*k2 - 16*ep^4*k1^2*k2 - 
       8*delta*ep^4*k1^2*k2 + 3*delta*ep*k1*k2^2 - 14*delta*ep^2*k1*k2^2 + 
       20*delta*ep^3*k1*k2^2 - 8*delta*ep^4*k1*k2^2))/
     ((-1 + ep)*ep^2*(1 + delta*ep)*K^3*(k1 - k2)), 
    (-2*(K^4 - 4*ep*K^4 + 4*ep^2*K^4 - 4*delta*ep^2*K^4 - 
       4*delta^2*ep^2*K^4 + 8*delta*ep^3*K^4 + 8*delta^2*ep^3*K^4 - 
       3*K^2*k1^2 + 14*ep*K^2*k1^2 - 20*ep^2*K^2*k1^2 + 
       6*delta*ep^2*K^2*k1^2 + 3*delta^2*ep^2*K^2*k1^2 + 8*ep^3*K^2*k1^2 - 
       16*delta*ep^3*K^2*k1^2 - 8*delta^2*ep^3*K^2*k1^2 + 
       8*delta*ep^4*K^2*k1^2 + 4*delta^2*ep^4*K^2*k1^2 - 
       6*delta^2*ep^2*K^2*k1*k2 + 16*delta^2*ep^3*K^2*k1*k2 - 
       8*delta^2*ep^4*K^2*k1*k2 - 3*K^2*k2^2 + 14*ep*K^2*k2^2 - 
       20*ep^2*K^2*k2^2 + 6*delta*ep^2*K^2*k2^2 + 3*delta^2*ep^2*K^2*k2^2 + 
       8*ep^3*K^2*k2^2 - 16*delta*ep^3*K^2*k2^2 - 8*delta^2*ep^3*K^2*k2^2 + 
       8*delta*ep^4*K^2*k2^2 + 4*delta^2*ep^4*K^2*k2^2 + 9*k1^2*k2^2 - 
       48*ep*k1^2*k2^2 + 88*ep^2*k1^2*k2^2 - 64*ep^3*k1^2*k2^2 + 
       16*ep^4*k1^2*k2^2))/(ep^2*(-3 + 2*ep)*(1 + delta*ep)*K^3*(k1 - k2)), 
    (4*(-(delta*K^2) + 5*delta*ep*K^2 + 3*delta^2*ep*K^2 - 8*delta*ep^2*K^2 - 
       10*delta^2*ep^2*K^2 - 2*delta^3*ep^2*K^2 + 4*delta*ep^3*K^2 + 
       8*delta^2*ep^3*K^2 + 4*delta^3*ep^3*K^2 + 3*delta*k1*k2 - 
       17*delta*ep*k1*k2 - 3*delta^2*ep*k1*k2 + 34*delta*ep^2*k1*k2 + 
       14*delta^2*ep^2*k1*k2 - 28*delta*ep^3*k1*k2 - 20*delta^2*ep^3*k1*k2 + 
       8*delta*ep^4*k1*k2 + 8*delta^2*ep^4*k1*k2))/
     ((-1 + ep)*ep*(1 + delta*ep)*K^3*(k1 - k2)), 0, 0, 0, 0}, 
   {(-2*(-k1 + 2*ep*k1 - delta*ep*k1 + 2*delta*ep^2*k1 - delta*ep*k2 + 
       2*delta*ep^2*k2))/(ep*(1 + delta*ep)*(k1 - k2)), 0, 0, 
    (4*(-6*k1*k2 + 22*ep*k1*k2 + 3*delta*ep*k1*k2 - 24*ep^2*k1*k2 - 
       8*delta*ep^2*k1*k2 + 8*ep^3*k1*k2 + 4*delta*ep^3*k1*k2 + 
       3*delta*ep*k2^2 - 8*delta*ep^2*k2^2 + 4*delta*ep^3*k2^2))/
     ((-1 + ep)*ep*(1 + delta*ep)*K^2*(k1 - k2)), 
    (4*(-(K^2*k1) + 2*ep*K^2*k1 - delta*ep*K^2*k1 + 2*delta*ep^2*K^2*k1 - 
       delta*ep*K^2*k2 + 2*delta*ep^2*K^2*k2 + 3*k1*k2^2 - 8*ep*k1*k2^2 + 
       4*ep^2*k1*k2^2))/(ep*(1 + delta*ep)*K^2*(k1 - k2)), 
    (-8*(-3*delta*k2 + 11*delta*ep*k2 + 3*delta^2*ep*k2 - 12*delta*ep^2*k2 - 
       8*delta^2*ep^2*k2 + 4*delta*ep^3*k2 + 4*delta^2*ep^3*k2))/
     ((-1 + ep)*(1 + delta*ep)*K^2*(k1 - k2)), 0, 0, 0, 0}, 
   {(-2*(-(delta*ep*k1) + 2*delta*ep^2*k1 - k2 + 2*ep*k2 - delta*ep*k2 + 
       2*delta*ep^2*k2))/(ep*(1 + delta*ep)*(k1 - k2)), 0, 0, 
    (4*(-6*k1^2 + 22*ep*k1^2 + 3*delta*ep*k1^2 - 24*ep^2*k1^2 - 
       8*delta*ep^2*k1^2 + 8*ep^3*k1^2 + 4*delta*ep^3*k1^2 + 
       3*delta*ep*k1*k2 - 8*delta*ep^2*k1*k2 + 4*delta*ep^3*k1*k2))/
     ((-1 + ep)*ep*(1 + delta*ep)*K^2*(k1 - k2)), 
    (4*(-(delta*ep*K^2*k1) + 2*delta*ep^2*K^2*k1 - K^2*k2 + 2*ep*K^2*k2 - 
       delta*ep*K^2*k2 + 2*delta*ep^2*K^2*k2 + 3*k1^2*k2 - 8*ep*k1^2*k2 + 
       4*ep^2*k1^2*k2))/(ep*(1 + delta*ep)*K^2*(k1 - k2)), 
    (-8*(-3*delta*k1 + 11*delta*ep*k1 + 3*delta^2*ep*k1 - 12*delta*ep^2*k1 - 
       8*delta^2*ep^2*k1 + 4*delta*ep^3*k1 + 4*delta^2*ep^3*k1))/
     ((-1 + ep)*(1 + delta*ep)*K^2*(k1 - k2)), 0, 0, 0, 0}, 
   {(K + 2*delta*ep*K)/((1 + delta*ep)*(k1 - k2)), K, 0, 
    (-2*(6*k1 - 10*ep*k1 - 3*delta*ep*k1 + 4*ep^2*k1 + 2*delta*ep^2*k1 - 
       3*delta*ep*k2 + 2*delta*ep^2*k2))/((-1 + ep)*(1 + delta*ep)*K*
      (k1 - k2)), (-2*(K^2 + 2*delta*ep*K^2 - 3*k1*k2 + 2*ep*k1*k2))/
     ((1 + delta*ep)*K*(k1 - k2)), 
    (4*(3*delta*ep - 5*delta*ep^2 - 3*delta^2*ep^2 + 2*delta*ep^3 + 
       2*delta^2*ep^3))/((-1 + ep)*(1 + delta*ep)*K*(k1 - k2)), -K, 0, 
    -(K*k2), 0}, {(K + 2*delta*ep*K)/((1 + delta*ep)*(k1 - k2)), K, 0, 
    (-2*(6*k1 - 10*ep*k1 - 3*delta*ep*k1 + 4*ep^2*k1 + 2*delta*ep^2*k1 - 
       3*delta*ep*k2 + 2*delta*ep^2*k2))/((-1 + ep)*(1 + delta*ep)*K*
      (k1 - k2)), (-2*(K^2 + 2*delta*ep*K^2 - 3*k1*k2 + 2*ep*k1*k2))/
     ((1 + delta*ep)*K*(k1 - k2)), 
    (4*(3*delta*ep - 5*delta*ep^2 - 3*delta^2*ep^2 + 2*delta*ep^3 + 
       2*delta^2*ep^3))/((-1 + ep)*(1 + delta*ep)*K*(k1 - k2)), -K, 0, K*k1, 
    0}, {(2*K^2 + 2*ep*K^2 + 3*delta*ep*K^2 - 4*ep^2*K^2 + 8*delta*ep^2*K^2 + 
      4*delta^2*ep^2*K^2 + 4*delta^2*ep^3*K^2 - 8*delta*ep^4*K^2 - 
      8*delta^2*ep^4*K^2 + 3*delta*ep*k1*k2 - 2*delta*ep^2*k1*k2 - 
      12*delta*ep^3*k1*k2 + 8*delta*ep^4*k1*k2)/(ep^2*(-3 + 2*ep)*
      (1 + delta*ep)*(K^2 - k1*k2)), (-(K^2*k1) - 4*ep*K^2*k1 - 
      4*delta*ep*K^2*k1 + K^2*k2 + 4*ep*K^2*k2 + 4*delta*ep*K^2*k2 - 
      k1^2*k2 + 4*ep*k1^2*k2 + k1*k2^2 - 4*ep*k1*k2^2)/(2*ep*(K^2 - k1*k2)), 
    0, (-2*(-3*delta*ep*K^2*k1 - 24*ep^2*K^2*k1 + 2*delta*ep^2*K^2*k1 + 
       6*delta^2*ep^2*K^2*k1 + 40*ep^3*K^2*k1 + 12*delta*ep^3*K^2*k1 - 
       10*delta^2*ep^3*K^2*k1 - 16*ep^4*K^2*k1 - 8*delta*ep^4*K^2*k1 + 
       4*delta^2*ep^4*K^2*k1 + 2*K^2*k2 - 10*ep*K^2*k2 - 3*delta*ep*K^2*k2 + 
       16*ep^2*K^2*k2 + 6*delta*ep^2*K^2*k2 - 2*delta^2*ep^2*K^2*k2 - 
       8*ep^3*K^2*k2 + 16*delta*ep^3*K^2*k2 + 14*delta^2*ep^3*K^2*k2 - 
       16*delta*ep^4*K^2*k2 - 12*delta^2*ep^4*K^2*k2 - 6*k1^2*k2 + 
       10*ep*k1^2*k2 + 3*delta*ep*k1^2*k2 + 20*ep^2*k1^2*k2 - 
       2*delta*ep^2*k1^2*k2 - 40*ep^3*k1^2*k2 - 12*delta*ep^3*k1^2*k2 + 
       16*ep^4*k1^2*k2 + 8*delta*ep^4*k1^2*k2 + 3*delta*ep*k1*k2^2 - 
       2*delta*ep^2*k1*k2^2 - 12*delta*ep^3*k1*k2^2 + 8*delta*ep^4*k1*k2^2))/
     ((-1 + ep)*ep^2*(1 + delta*ep)*K^2*(K^2 - k1*k2)), 
    (2*(K^4 - 16*ep*K^4 + 24*ep^2*K^4 - 22*delta*ep^2*K^4 - 
       4*delta^2*ep^2*K^4 - 8*ep^3*K^4 + 20*delta*ep^3*K^4 - 
       4*delta^2*ep^3*K^4 + 8*delta^2*ep^4*K^4 - 3*K^2*k1^2 + 
       14*ep*K^2*k1^2 - 20*ep^2*K^2*k1^2 + 6*delta*ep^2*K^2*k1^2 + 
       3*delta^2*ep^2*K^2*k1^2 + 8*ep^3*K^2*k1^2 - 16*delta*ep^3*K^2*k1^2 - 
       8*delta^2*ep^3*K^2*k1^2 + 8*delta*ep^4*K^2*k1^2 + 
       4*delta^2*ep^4*K^2*k1^2 + 36*ep^2*K^2*k1*k2 + 6*delta*ep^2*K^2*k1*k2 - 
       6*delta^2*ep^2*K^2*k1*k2 - 48*ep^3*K^2*k1*k2 + 
       8*delta*ep^3*K^2*k1*k2 + 16*delta^2*ep^3*K^2*k1*k2 + 
       16*ep^4*K^2*k1*k2 - 8*delta*ep^4*K^2*k1*k2 - 8*delta^2*ep^4*K^2*k1*
        k2 - 3*K^2*k2^2 + 14*ep*K^2*k2^2 - 20*ep^2*K^2*k2^2 + 
       6*delta*ep^2*K^2*k2^2 + 3*delta^2*ep^2*K^2*k2^2 + 8*ep^3*K^2*k2^2 - 
       16*delta*ep^3*K^2*k2^2 - 8*delta^2*ep^3*K^2*k2^2 + 
       8*delta*ep^4*K^2*k2^2 + 4*delta^2*ep^4*K^2*k2^2 + 9*k1^2*k2^2 - 
       12*ep*k1^2*k2^2 - 32*ep^2*k1^2*k2^2 + 48*ep^3*k1^2*k2^2 - 
       16*ep^4*k1^2*k2^2))/(ep^2*(-3 + 2*ep)*(1 + delta*ep)*K^2*
      (K^2 - k1*k2)), (-4*(-(delta*K^2) + 5*delta*ep*K^2 + 3*delta^2*ep*K^2 + 
       4*delta*ep^2*K^2 - 4*delta^2*ep^2*K^2 - 2*delta^3*ep^2*K^2 - 
       16*delta*ep^3*K^2 - 14*delta^2*ep^3*K^2 - 2*delta^3*ep^3*K^2 + 
       8*delta*ep^4*K^2 + 12*delta^2*ep^4*K^2 + 4*delta^3*ep^4*K^2 + 
       3*delta*k1*k2 - 5*delta*ep*k1*k2 - 3*delta^2*ep*k1*k2 - 
       10*delta*ep^2*k1*k2 + 2*delta^2*ep^2*k1*k2 + 20*delta*ep^3*k1*k2 + 
       12*delta^2*ep^3*k1*k2 - 8*delta*ep^4*k1*k2 - 8*delta^2*ep^4*k1*k2))/
     ((-1 + ep)*ep*(1 + delta*ep)*K^2*(K^2 - k1*k2)), 
    (2*(2*K^2*k1 + delta*K^2*k1 - 2*K^2*k2 - delta*K^2*k2))/(K^2 - k1*k2), 
    (K^4 - K^2*k1^2 - K^2*k2^2 + k1^2*k2^2)/(ep*(K^2 - k1*k2)), 
    (K^4 - K^2*k1^2 - delta*ep*K^2*k1^2 + 4*ep*K^2*k1*k2 + 
      2*delta*ep*K^2*k1*k2 - K^2*k2^2 - delta*ep*K^2*k2^2 + k1^2*k2^2 - 
      4*ep*k1^2*k2^2)/(ep*(K^2 - k1*k2)), 0}, 
   {(2*(K + 2*delta*ep*K))/((1 + delta*ep)*(k1 - k2)), 2*K, 
    (-(K*k1) + K*k2)/2, (-4*(6*k1 - 10*ep*k1 - 3*delta*ep*k1 + 4*ep^2*k1 + 
       2*delta*ep^2*k1 - 3*delta*ep*k2 + 2*delta*ep^2*k2))/
     ((-1 + ep)*(1 + delta*ep)*K*(k1 - k2)), 
    (-4*(K^2 + 2*delta*ep*K^2 - 3*k1*k2 + 2*ep*k1*k2))/
     ((1 + delta*ep)*K*(k1 - k2)), 
    (8*(3*delta*ep - 5*delta*ep^2 - 3*delta^2*ep^2 + 2*delta*ep^3 + 
       2*delta^2*ep^3))/((-1 + ep)*(1 + delta*ep)*K*(k1 - k2)), -2*K, 0, 
    2*(K*k1 - K*k2), K*k1*k2}}, "Determinant" -> 
  (128*delta*(-3 + 2*ep)*(-1 + 2*ep)^5*(-1 + 4*ep)*(-1 + ep + delta*ep)*
    (-1 + 2*ep + 2*delta*ep)*k1*(-K + k1)*(K + k1)*k2*(-K + k2)*(K + k2)*
    (k1 + k2)^5)/((-1 + ep)*ep^7*(1 + delta*ep)*(k1 - k2)*(-K^2 + k1*k2)), 
 "RawMatrices" -> <|k1 -> {{(-1 - 2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0, 
      0, 0}, {0, (-1 - 2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, (-1 - 2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0}, 
     {(-K^4 + ep*K^4 - 2*delta*ep*K^4 + 2*delta*ep^2*K^4)/
       ((-3 + 2*ep)^2*(K^2 - k1^2)*(k1^2 - k2^2)), 0, 0, 
      (3*K^2*k1 - 2*ep*K^2*k1 - 3*k1^3 + 2*ep*k1^3 - 3*delta*ep*k1^3 + 
        2*delta*ep^2*k1^3 + K^2*k2 - 2*ep*K^2*k2 - 4*delta*ep*K^2*k2 + 
        3*k1^2*k2 - 2*ep*k1^2*k2 + 6*delta*ep*k1^2*k2 - 
        4*delta*ep^2*k1^2*k2 - 3*delta*ep*k1*k2^2 + 2*delta*ep^2*k1*k2^2)/
       ((-3 + 2*ep)*(K^2 - k1^2)*(k1^2 - k2^2)), 
      (2*K^4 - 2*ep*K^4 + 4*delta*ep*K^4 - 4*delta*ep^2*K^4 - 
        3*delta*ep*K^2*k1^2 + 5*delta*ep^2*K^2*k1^2 - 2*delta*ep^3*K^2*k1^2 + 
        6*delta*ep*K^2*k1*k2 - 10*delta*ep^2*K^2*k1*k2 + 
        4*delta*ep^3*K^2*k1*k2 - 6*K^2*k2^2 + 10*ep*K^2*k2^2 - 
        3*delta*ep*K^2*k2^2 - 4*ep^2*K^2*k2^2 + 5*delta*ep^2*K^2*k2^2 - 
        2*delta*ep^3*K^2*k2^2)/((-3 + 2*ep)^2*(K^2 - k1^2)*(k1^2 - k2^2)), 
      (2*(-2*delta*ep*K^2 + 2*delta*ep^2*K^2 + 2*delta^2*ep^2*K^2 + 
         3*delta*ep*k1^2 - 5*delta*ep^2*k1^2 - 3*delta^2*ep^2*k1^2 + 
         2*delta*ep^3*k1^2 + 2*delta^2*ep^3*k1^2 - 3*delta*ep*k1*k2 + 
         5*delta*ep^2*k1*k2 + 3*delta^2*ep^2*k1*k2 - 2*delta*ep^3*k1*k2 - 
         2*delta^2*ep^3*k1*k2))/((-3 + 2*ep)*(K^2 - k1^2)*(k1^2 - k2^2)), 0, 
      0, 0, 0}, {(K^2*k1 + 2*delta*ep*K^2*k1)/((-3 + 2*ep)*(K^2 - k1^2)*
        (k1^2 - k2^2)), 0, 0, (3*delta*ep*k1^2 - 2*delta*ep^2*k1^2 - 
        4*k1*k2 + 4*ep*k1*k2 - 2*delta*ep*k1*k2 + 4*delta*ep^2*k1*k2 + 
        3*delta*ep*k2^2 - 2*delta*ep^2*k2^2)/((-1 + ep)*(-K^2 + k1^2)*
        (k1^2 - k2^2)), (K^2*k1 - 2*ep*K^2*k1 + 2*delta*ep*K^2*k1 - 
        4*delta*ep^2*K^2*k1 - 3*k1^3 + 2*ep*k1^3 - 3*delta*ep*k1^3 + 
        2*delta*ep^2*k1^3 - 3*K^2*k2 + 2*ep*K^2*k2 - 6*delta*ep*K^2*k2 + 
        4*delta*ep^2*K^2*k2 + 3*k1^2*k2 - 2*ep*k1^2*k2 + 6*k1*k2^2 - 
        4*ep*k1*k2^2 + 3*delta*ep*k1*k2^2 - 2*delta*ep^2*k1*k2^2)/
       ((-3 + 2*ep)*(K^2 - k1^2)*(k1^2 - k2^2)), 
      (-2*(delta*ep*k1 - 3*delta*ep^2*k1 - delta^2*ep^2*k1 + 
         2*delta*ep^3*k1 + 2*delta^2*ep^3*k1 - 3*delta*ep*k2 + 
         5*delta*ep^2*k2 + 3*delta^2*ep^2*k2 - 2*delta*ep^3*k2 - 
         2*delta^2*ep^3*k2))/((-1 + ep)*(-K^2 + k1^2)*(k1^2 - k2^2)), 0, 0, 
      0, 0}, {(-K^4 + ep*K^4 - 2*delta*ep*K^4 + 2*delta*ep^2*K^4)/
       (delta*ep*(-3 + 2*ep)^2*(K^2 - k1^2)*(k1 - k2)), 0, 0, 
      (-3*delta*ep*K^2*k1 + 2*delta*ep^2*K^2*k1 + 4*K^2*k2 - 4*ep*K^2*k2 - 
        delta*ep*K^2*k2 - 2*delta*ep^2*K^2*k2 + 3*delta*ep*k1^2*k2 - 
        2*delta*ep^2*k1^2*k2 - 3*delta*ep*k1*k2^2 + 2*delta*ep^2*k1*k2^2)/
       (delta*ep*(-3 + 2*ep)*(K^2 - k1^2)*(k1 - k2)), 
      (2*K^4 - 2*ep*K^4 + 4*delta*ep*K^4 - 4*delta*ep^2*K^4 - 
        3*delta*ep*K^2*k1^2 + 5*delta*ep^2*K^2*k1^2 - 2*delta*ep^3*K^2*k1^2 + 
        6*delta*ep*K^2*k1*k2 - 10*delta*ep^2*K^2*k1*k2 + 
        4*delta*ep^3*K^2*k1*k2 - 6*K^2*k2^2 + 10*ep*K^2*k2^2 - 
        3*delta*ep*K^2*k2^2 - 4*ep^2*K^2*k2^2 + 5*delta*ep^2*K^2*k2^2 - 
        2*delta*ep^3*K^2*k2^2)/(delta*ep*(-3 + 2*ep)^2*(K^2 - k1^2)*
        (k1 - k2)), (2*(-2*K^2 + 2*ep*K^2 + 2*delta*ep*K^2 + 3*k1^2 - 
         5*ep*k1^2 - 3*delta*ep*k1^2 + 2*ep^2*k1^2 + 2*delta*ep^2*k1^2 - 
         3*k1*k2 + 5*ep*k1*k2 + 3*delta*ep*k1*k2 - 2*ep^2*k1*k2 - 
         2*delta*ep^2*k1*k2))/((-3 + 2*ep)*(K^2 - k1^2)*(k1 - k2)), 0, 0, 0, 
      0}, {(-2*(-2*ep*K^4 + 2*ep^2*K^4 - 4*delta*ep^2*K^4 + 
         4*delta*ep^3*K^4 + K^2*k1^2 + ep*K^2*k1^2 + 2*delta*ep*K^2*k1^2 - 
         2*ep^2*K^2*k1^2 + 2*delta*ep^2*K^2*k1^2 - 4*delta*ep^3*K^2*k1^2 - 
         K^2*k1*k2 + ep*K^2*k1*k2 - 2*delta*ep*K^2*k1*k2 + 
         2*delta*ep^2*K^2*k1*k2))/(ep*(-3 + 2*ep)*(K^2 - k1^2)*(k1 - k2)*
        (k1 + k2)*(K^2 - k1*k2)), -((-K^2 - 2*delta*ep*K^2)/
        ((k1 + k2)*(-K^2 + k1*k2))), 0, 
      (2*(-6*ep*K^4*k1 + 4*ep^2*K^4*k1 + 6*ep*K^2*k1^3 - 
         3*delta*ep*K^2*k1^3 - 4*ep^2*K^2*k1^3 + 2*delta*ep^2*K^2*k1^3 - 
         2*ep*K^4*k2 + 4*ep^2*K^4*k2 + 8*delta*ep^2*K^4*k2 - 2*K^2*k1^2*k2 + 
         8*ep*K^2*k1^2*k2 + 8*delta*ep*K^2*k1^2*k2 - 8*ep^2*K^2*k1^2*k2 - 
         16*delta*ep^2*K^2*k1^2*k2 + 6*k1^4*k2 - 10*ep*k1^4*k2 - 
         3*delta*ep*k1^4*k2 + 4*ep^2*k1^4*k2 + 2*delta*ep^2*k1^4*k2 + 
         2*K^2*k1*k2^2 - 6*ep*K^2*k1*k2^2 - 5*delta*ep*K^2*k1*k2^2 + 
         4*ep^2*K^2*k1*k2^2 + 6*delta*ep^2*K^2*k1*k2^2 - 6*k1^3*k2^2 + 
         10*ep*k1^3*k2^2 - 4*ep^2*k1^3*k2^2 + 3*delta*ep*k1^2*k2^3 - 
         2*delta*ep^2*k1^2*k2^3))/(ep*K^2*(K^2 - k1^2)*(k1 - k2)*(k1 + k2)*
        (K^2 - k1*k2)), (2*(-4*ep*K^6 + 4*ep^2*K^6 - 8*delta*ep^2*K^6 + 
         8*delta*ep^3*K^6 - K^4*k1^2 + 16*ep*K^4*k1^2 + 4*delta*ep*K^4*k1^2 - 
         24*ep^2*K^4*k1^2 + delta*ep^2*K^4*k1^2 + 8*ep^3*K^4*k1^2 - 
         6*delta*ep^3*K^4*k1^2 + 3*K^2*k1^4 - 14*ep*K^2*k1^4 - 
         3*delta*ep*K^2*k1^4 + 20*ep^2*K^2*k1^4 + 8*delta*ep^2*K^2*k1^4 - 
         8*ep^3*K^2*k1^4 - 4*delta*ep^3*K^2*k1^4 + K^4*k1*k2 - 
         3*ep*K^4*k1*k2 - 4*delta*ep*K^4*k1*k2 + 8*ep^2*K^4*k1*k2 + 
         10*delta*ep^2*K^4*k1*k2 - 4*ep^3*K^4*k1*k2 - 4*delta*ep^3*K^4*k1*
          k2 - 3*K^2*k1^3*k2 + 5*ep*K^2*k1^3*k2 + 9*delta*ep*K^2*k1^3*k2 - 
         8*ep^2*K^2*k1^3*k2 - 21*delta*ep^2*K^2*k1^3*k2 + 
         4*ep^3*K^2*k1^3*k2 + 10*delta*ep^3*K^2*k1^3*k2 + 3*ep*K^4*k2^2 - 
         8*ep^2*K^4*k2^2 - 3*delta*ep^2*K^4*k2^2 + 4*ep^3*K^4*k2^2 + 
         2*delta*ep^3*K^4*k2^2 + 3*K^2*k1^2*k2^2 - 14*ep*K^2*k1^2*k2^2 - 
         9*delta*ep*K^2*k1^2*k2^2 + 20*ep^2*K^2*k1^2*k2^2 + 
         18*delta*ep^2*K^2*k1^2*k2^2 - 8*ep^3*K^2*k1^2*k2^2 - 
         8*delta*ep^3*K^2*k1^2*k2^2 - 9*k1^4*k2^2 + 21*ep*k1^4*k2^2 - 
         16*ep^2*k1^4*k2^2 + 4*ep^3*k1^4*k2^2 - 3*K^2*k1*k2^3 + 
         11*ep*K^2*k1*k2^3 + 3*delta*ep*K^2*k1*k2^3 - 12*ep^2*K^2*k1*k2^3 - 
         5*delta*ep^2*K^2*k1*k2^3 + 4*ep^3*K^2*k1*k2^3 + 
         2*delta*ep^3*K^2*k1*k2^3 + 9*k1^3*k2^3 - 21*ep*k1^3*k2^3 + 
         16*ep^2*k1^3*k2^3 - 4*ep^3*k1^3*k2^3))/(ep*(-3 + 2*ep)*K^2*
        (K^2 - k1^2)*(k1 - k2)*(k1 + k2)*(K^2 - k1*k2)), 
      (-4*(-4*delta*ep*K^4 + 4*delta*ep^2*K^4 + 4*delta^2*ep^2*K^4 - 
         delta*K^2*k1^2 + 7*delta*ep*K^2*k1^2 + delta^2*ep*K^2*k1^2 - 
         6*delta*ep^2*K^2*k1^2 - 6*delta^2*ep^2*K^2*k1^2 + delta*K^2*k1*k2 - 
         3*delta*ep*K^2*k1*k2 - delta^2*ep*K^2*k1*k2 + 2*delta*ep^2*K^2*k1*
          k2 + 2*delta^2*ep^2*K^2*k1*k2 + 3*delta*k1^3*k2 - 
         5*delta*ep*k1^3*k2 - 3*delta^2*ep*k1^3*k2 + 2*delta*ep^2*k1^3*k2 + 
         2*delta^2*ep^2*k1^3*k2 - 3*delta*k1^2*k2^2 + 5*delta*ep*k1^2*k2^2 + 
         3*delta^2*ep*k1^2*k2^2 - 2*delta*ep^2*k1^2*k2^2 - 
         2*delta^2*ep^2*k1^2*k2^2))/(K^2*(K^2 - k1^2)*(k1 - k2)*(k1 + k2)*
        (K^2 - k1*k2)), (-2*(2*ep*k1*k2 + delta*ep*k1*k2))/
       ((k1 + k2)*(-K^2 + k1*k2)), -((-(K^2*k1) + k1*k2^2)/
        ((k1 + k2)*(-K^2 + k1*k2))), 
      -((-(K^2*k1) - delta*ep*K^2*k1 + K^2*k2 + delta*ep*K^2*k2)/
        ((k1 + k2)*(-K^2 + k1*k2))), 0}, 
     {(2*(3*K^2*k1 - 9*ep*K^2*k1 + 5*delta*ep*K^2*k1 - 2*ep^2*K^2*k1 - 
         19*delta*ep^2*K^2*k1 - 2*delta^2*ep^2*K^2*k1 + 8*ep^3*K^2*k1 - 
         2*delta*ep^3*K^2*k1 - 2*delta^2*ep^3*K^2*k1 + 16*delta*ep^4*K^2*k1 + 
         4*delta^2*ep^4*K^2*k1 - 2*K^2*k2 - 2*ep*K^2*k2 - 5*delta*ep*K^2*k2 + 
         4*ep^2*K^2*k2 - 5*delta*ep^2*K^2*k2 - 2*delta^2*ep^2*K^2*k2 + 
         10*delta*ep^3*K^2*k2 - 2*delta^2*ep^3*K^2*k2 + 4*delta^2*ep^4*K^2*
          k2 - 3*k1^2*k2 + 5*ep*k1^2*k2 - 6*delta*ep*k1^2*k2 - 
         2*ep^2*k1^2*k2 + 10*delta*ep^2*k1^2*k2 - 4*delta*ep^3*k1^2*k2))/
       (ep*(-3 + 2*ep)*(K^2 - k1^2)*(K^2 - k1*k2)*(k1^2 - k2^2)), 
      (4*ep*K^2*k1 + delta*ep*K^2*k1 + 8*delta*ep^2*K^2*k1 + 
        2*delta^2*ep^2*K^2*k1 + 2*K^2*k2 + 5*delta*ep*K^2*k2 + 
        2*delta^2*ep^2*K^2*k2)/((K^2 - k1^2)*(k1 + k2)*(K^2 - k1*k2)), 0, 
      (4*(3*delta*ep*K^2*k1^2 + 12*ep^2*K^2*k1^2 - 8*delta*ep^2*K^2*k1^2 - 
         3*delta^2*ep^2*K^2*k1^2 - 8*ep^3*K^2*k1^2 + 4*delta*ep^3*K^2*k1^2 + 
         2*delta^2*ep^3*K^2*k1^2 + 14*ep*K^2*k1*k2 - delta*ep*K^2*k1*k2 - 
         8*ep^2*K^2*k1*k2 + 8*delta*ep^2*K^2*k1*k2 - 2*delta^2*ep^2*K^2*k1*
          k2 - 8*ep^3*K^2*k1*k2 - 28*delta*ep^3*K^2*k1*k2 - 
         4*delta^2*ep^3*K^2*k1*k2 + 12*ep*k1^3*k2 - 20*ep^2*k1^3*k2 - 
         6*delta*ep^2*k1^3*k2 + 8*ep^3*k1^3*k2 + 4*delta*ep^3*k1^3*k2 - 
         2*K^2*k2^2 + 8*ep*K^2*k2^2 + 4*delta*ep*K^2*k2^2 - 8*ep^2*K^2*k2^2 - 
         16*delta*ep^2*K^2*k2^2 + delta^2*ep^2*K^2*k2^2 - 
         6*delta^2*ep^3*K^2*k2^2 + 6*k1^2*k2^2 - 22*ep*k1^2*k2^2 - 
         3*delta*ep*k1^2*k2^2 + 24*ep^2*k1^2*k2^2 + 2*delta*ep^2*k1^2*k2^2 - 
         8*ep^3*k1^2*k2^2 - 3*delta*ep*k1*k2^3 + 8*delta*ep^2*k1*k2^3 - 
         4*delta*ep^3*k1*k2^3))/(ep*K^2*(-K^2 + k1^2)*(-K^2 + k1*k2)*
        (k1^2 - k2^2)), (-2*(10*ep*K^4*k1 + 4*delta*ep*K^4*k1 - 
         44*ep^2*K^4*k1 - 10*delta*ep^2*K^4*k1 - 4*delta^2*ep^2*K^4*k1 + 
         32*ep^3*K^4*k1 - 44*delta*ep^3*K^4*k1 - 4*delta^2*ep^3*K^4*k1 + 
         48*delta*ep^4*K^4*k1 + 8*delta^2*ep^4*K^4*k1 - 12*ep*K^2*k1^3 - 
         3*delta*ep*K^2*k1^3 + 56*ep^2*K^2*k1^3 + 26*delta*ep^2*K^2*k1^3 + 
         3*delta^2*ep^2*K^2*k1^3 - 80*ep^3*K^2*k1^3 - 52*delta*ep^3*K^2*
          k1^3 - 8*delta^2*ep^3*K^2*k1^3 + 32*ep^4*K^2*k1^3 + 
         24*delta*ep^4*K^2*k1^3 + 4*delta^2*ep^4*K^2*k1^3 + 2*K^4*k2 - 
         32*ep*K^4*k2 - 4*delta*ep*K^4*k2 + 48*ep^2*K^4*k2 - 
         38*delta*ep^2*K^4*k2 - 4*delta^2*ep^2*K^4*k2 - 16*ep^3*K^4*k2 + 
         60*delta*ep^3*K^4*k2 - 4*delta^2*ep^3*K^4*k2 - 
         16*delta*ep^4*K^4*k2 + 8*delta^2*ep^4*K^4*k2 - 6*K^2*k1^2*k2 + 
         22*ep*K^2*k1^2*k2 + 9*delta*ep*K^2*k1^2*k2 - 24*ep^2*K^2*k1^2*k2 - 
         60*delta*ep^2*K^2*k1^2*k2 - 3*delta^2*ep^2*K^2*k1^2*k2 + 
         32*ep^3*K^2*k1^2*k2 + 108*delta*ep^3*K^2*k1^2*k2 + 
         8*delta^2*ep^3*K^2*k1^2*k2 - 16*ep^4*K^2*k1^2*k2 - 
         48*delta*ep^4*K^2*k1^2*k2 - 4*delta^2*ep^4*K^2*k1^2*k2 + 
         42*ep*K^2*k1*k2^2 - 9*delta*ep*K^2*k1*k2^2 - 52*ep^2*K^2*k1*k2^2 + 
         60*delta*ep^2*K^2*k1*k2^2 - 3*delta^2*ep^2*K^2*k1*k2^2 - 
         8*ep^3*K^2*k1*k2^2 - 84*delta*ep^3*K^2*k1*k2^2 + 
         8*delta^2*ep^3*K^2*k1*k2^2 + 16*ep^4*K^2*k1*k2^2 + 
         32*delta*ep^4*K^2*k1*k2^2 - 4*delta^2*ep^4*K^2*k1*k2^2 + 
         36*ep*k1^3*k2^2 - 84*ep^2*k1^3*k2^2 + 64*ep^3*k1^3*k2^2 - 
         16*ep^4*k1^3*k2^2 - 6*K^2*k2^3 + 28*ep*K^2*k2^3 + 
         3*delta*ep*K^2*k2^3 - 40*ep^2*K^2*k2^3 - 2*delta*ep^2*K^2*k2^3 + 
         3*delta^2*ep^2*K^2*k2^3 + 16*ep^3*K^2*k2^3 - 12*delta*ep^3*K^2*
          k2^3 - 8*delta^2*ep^3*K^2*k2^3 + 8*delta*ep^4*K^2*k2^3 + 
         4*delta^2*ep^4*K^2*k2^3 + 18*k1^2*k2^3 - 78*ep*k1^2*k2^3 + 
         116*ep^2*k1^2*k2^3 - 72*ep^3*k1^2*k2^3 + 16*ep^4*k1^2*k2^3))/
       (ep*(-3 + 2*ep)*K^2*(K^2 - k1^2)*(K^2 - k1*k2)*(k1^2 - k2^2)), 
      (8*(2*delta*ep*K^2*k1 - delta^2*ep*K^2*k1 - 14*delta*ep^2*K^2*k1 - 
         3*delta^2*ep^2*K^2*k1 + delta^3*ep^2*K^2*k1 + 12*delta*ep^3*K^2*k1 + 
         14*delta^2*ep^3*K^2*k1 + 2*delta^3*ep^3*K^2*k1 + delta*K^2*k2 - 
         13*delta*ep*K^2*k2 - 2*delta^2*ep*K^2*k2 + 16*delta*ep^2*K^2*k2 + 
         11*delta^2*ep^2*K^2*k2 + delta^3*ep^2*K^2*k2 - 4*delta*ep^3*K^2*k2 - 
         2*delta^2*ep^3*K^2*k2 + 2*delta^3*ep^3*K^2*k2 - 6*delta*ep*k1^2*k2 + 
         10*delta*ep^2*k1^2*k2 + 6*delta^2*ep^2*k1^2*k2 - 
         4*delta*ep^3*k1^2*k2 - 4*delta^2*ep^3*k1^2*k2 - 3*delta*k1*k2^2 + 
         11*delta*ep*k1*k2^2 + 3*delta^2*ep*k1*k2^2 - 12*delta*ep^2*k1*k2^2 - 
         8*delta^2*ep^2*k1*k2^2 + 4*delta*ep^3*k1*k2^2 + 
         4*delta^2*ep^3*k1*k2^2))/(K^2*(-K^2 + k1^2)*(-K^2 + k1*k2)*
        (k1^2 - k2^2)), (-2*(2*ep*K^2*k1 + delta*ep*K^2*k1 + 
         2*delta*ep^2*K^2*k1 + delta^2*ep^2*K^2*k1 + 4*ep*K^2*k2 + 
         2*delta*ep*K^2*k2 + 2*delta*ep^2*K^2*k2 + delta^2*ep^2*K^2*k2 - 
         2*ep*k1^2*k2 - delta*ep*k1^2*k2 + 8*ep^2*k1^2*k2 + 
         4*delta*ep^2*k1^2*k2))/((K^2 - k1^2)*(k1 + k2)*(K^2 - k1*k2)), 
      (K^4 + K^2*k1^2 + 4*ep*K^2*k1^2 + 2*delta*ep*K^2*k1^2 + K^2*k1*k2 + 
        delta*ep*K^2*k1*k2 - k1^3*k2 - delta*ep*k1^3*k2 - 2*K^2*k2^2 - 
        delta*ep*K^2*k2^2 - 4*ep*k1^2*k2^2 - delta*ep*k1^2*k2^2)/
       ((K^2 - k1^2)*(k1 + k2)*(K^2 - k1*k2)), 
      (2*K^4 + 2*delta*ep*K^4 + 4*ep*K^2*k1^2 + delta*ep*K^2*k1^2 + 
        4*delta*ep^2*K^2*k1^2 + delta^2*ep^2*K^2*k1^2 - 4*ep*K^2*k1*k2 - 
        4*delta*ep^2*K^2*k1*k2 - 2*K^2*k2^2 - 3*delta*ep*K^2*k2^2 - 
        delta^2*ep^2*K^2*k2^2)/((K^2 - k1^2)*(k1 + k2)*(K^2 - k1*k2)), 0}, 
     {(-2*(K^2*k1 - 2*ep*K^2*k1 + 2*delta*ep*K^2*k1 - 4*delta*ep^2*K^2*k1 - 
         K^2*k2 - ep*K^2*k2 - 2*delta*ep*K^2*k2 + 2*ep^2*K^2*k2 - 
         2*delta*ep^2*K^2*k2 + 4*delta*ep^3*K^2*k2 + 3*ep*k1^2*k2 - 
         2*ep^2*k1^2*k2 + 6*delta*ep^2*k1^2*k2 - 4*delta*ep^3*k1^2*k2))/
       (ep*(-3 + 2*ep)*(K^2 - k1^2)*(k1 - k2)*(k1 + k2)*(K^2 - k1*k2)), 
      (k2 + 2*delta*ep*k2)/((k1 + k2)*(-K^2 + k1*k2)), 0, 
      (2*(3*delta*ep*K^2*k1^2 - 8*delta*ep^2*K^2*k1^2 + 
         4*delta*ep^3*K^2*k1^2 + 2*K^2*k1*k2 + 2*ep*K^2*k1*k2 - 
         8*delta*ep*K^2*k1*k2 - 4*ep^2*K^2*k1*k2 + 18*delta*ep^2*K^2*k1*k2 - 
         12*delta*ep^3*K^2*k1*k2 - 6*k1^3*k2 + 10*ep*k1^3*k2 + 
         3*delta*ep*k1^3*k2 - 4*ep^2*k1^3*k2 - 2*delta*ep^2*k1^3*k2 - 
         2*K^2*k2^2 + 10*ep*K^2*k2^2 + 5*delta*ep*K^2*k2^2 - 
         16*ep^2*K^2*k2^2 - 22*delta*ep^2*K^2*k2^2 + 8*ep^3*K^2*k2^2 + 
         16*delta*ep^3*K^2*k2^2 + 6*k1^2*k2^2 - 22*ep*k1^2*k2^2 + 
         24*ep^2*k1^2*k2^2 + 6*delta*ep^2*k1^2*k2^2 - 8*ep^3*k1^2*k2^2 - 
         4*delta*ep^3*k1^2*k2^2 - 3*delta*ep*k1*k2^3 + 8*delta*ep^2*k1*k2^3 - 
         4*delta*ep^3*k1*k2^3))/((-1 + ep)*ep*K^2*(-K^2 + k1^2)*(k1 - k2)*
        (k1 + k2)*(-K^2 + k1*k2)), 
      (2*(-(K^4*k1) + 10*ep*K^4*k1 + 4*delta*ep*K^4*k1 - 20*ep^2*K^4*k1 - 
         8*delta*ep^2*K^4*k1 + 8*ep^3*K^4*k1 + 3*K^2*k1^3 - 14*ep*K^2*k1^3 - 
         3*delta*ep*K^2*k1^3 + 20*ep^2*K^2*k1^3 + 8*delta*ep^2*K^2*k1^3 - 
         8*ep^3*K^2*k1^3 - 4*delta*ep^3*K^2*k1^3 + K^4*k2 - 16*ep*K^4*k2 - 
         4*delta*ep*K^4*k2 + 24*ep^2*K^4*k2 - 4*delta*ep^2*K^4*k2 - 
         8*ep^3*K^4*k2 + 8*delta*ep^3*K^4*k2 - 3*K^2*k1^2*k2 + 
         20*ep*K^2*k1^2*k2 + 9*delta*ep*K^2*k1^2*k2 - 24*ep^2*K^2*k1^2*k2 - 
         12*delta*ep^2*K^2*k1^2*k2 + 8*ep^3*K^2*k1^2*k2 + 
         4*delta*ep^3*K^2*k1^2*k2 + 3*K^2*k1*k2^2 + 4*ep*K^2*k1*k2^2 - 
         9*delta*ep*K^2*k1*k2^2 - 4*ep^2*K^2*k1*k2^2 + 24*delta*ep^2*K^2*k1*
          k2^2 - 12*delta*ep^3*K^2*k1*k2^2 - 9*k1^3*k2^2 + 12*ep*k1^3*k2^2 - 
         4*ep^2*k1^3*k2^2 - 3*K^2*k2^3 + 14*ep*K^2*k2^3 + 
         3*delta*ep*K^2*k2^3 - 20*ep^2*K^2*k2^3 - 8*delta*ep^2*K^2*k2^3 + 
         8*ep^3*K^2*k2^3 + 4*delta*ep^3*K^2*k2^3 + 9*k1^2*k2^3 - 
         30*ep*k1^2*k2^3 + 28*ep^2*k1^2*k2^3 - 8*ep^3*k1^2*k2^3))/
       (ep*(-3 + 2*ep)*K^2*(K^2 - k1^2)*(k1 - k2)*(k1 + k2)*(K^2 - k1*k2)), 
      (4*(-(delta*K^2*k1) + 5*delta*ep*K^2*k1 + delta^2*ep*K^2*k1 - 
         8*delta*ep^2*K^2*k1 - 4*delta^2*ep^2*K^2*k1 + 4*delta*ep^3*K^2*k1 + 
         4*delta^2*ep^3*K^2*k1 + delta*K^2*k2 - 11*delta*ep*K^2*k2 - 
         delta^2*ep*K^2*k2 + 18*delta*ep^2*K^2*k2 + 10*delta^2*ep^2*K^2*k2 - 
         8*delta*ep^3*K^2*k2 - 8*delta^2*ep^3*K^2*k2 + 3*delta*k1^2*k2 - 
         5*delta*ep*k1^2*k2 - 3*delta^2*ep*k1^2*k2 + 2*delta*ep^2*k1^2*k2 + 
         2*delta^2*ep^2*k1^2*k2 - 3*delta*k1*k2^2 + 11*delta*ep*k1*k2^2 + 
         3*delta^2*ep*k1*k2^2 - 12*delta*ep^2*k1*k2^2 - 
         8*delta^2*ep^2*k1*k2^2 + 4*delta*ep^3*k1*k2^2 + 
         4*delta^2*ep^3*k1*k2^2))/((-1 + ep)*K^2*(-K^2 + k1^2)*(-K^2 + k1*k2)*
        (k1^2 - k2^2)), (-2*(2*ep*k2 + delta*ep*k2))/
       ((k1 + k2)*(-K^2 + k1*k2)), 
      -((-K^2 + k2^2)/((k1 + k2)*(-K^2 + k1*k2))), 
      -((-2*K^2 - 2*delta*ep*K^2 + k1*k2 + delta*ep*k1*k2 + k2^2 + 
         delta*ep*k2^2)/((k1 + k2)*(-K^2 + k1*k2))), 0}, 
     {(-4*(K^2*k1 - 2*ep*K^2*k1 + 2*delta*ep*K^2*k1 - 4*delta*ep^2*K^2*k1 - 
         K^2*k2 - ep*K^2*k2 - 2*delta*ep*K^2*k2 + 2*ep^2*K^2*k2 - 
         2*delta*ep^2*K^2*k2 + 4*delta*ep^3*K^2*k2 + 3*ep*k1^2*k2 - 
         2*ep^2*k1^2*k2 + 6*delta*ep^2*k1^2*k2 - 4*delta*ep^3*k1^2*k2))/
       (ep*(-3 + 2*ep)*k1*(-K^2 + k1^2)*(k1 - k2)*(k1 + k2)*(-K^2 + k1*k2)), 
      (2*(k2 + 2*delta*ep*k2))/(k1*(k1 + k2)*(-K^2 + k1*k2)), 
      (1 + 2*delta*ep)/(k1*(k1 + k2)), 
      (4*(3*delta*ep*K^2*k1^2 - 8*delta*ep^2*K^2*k1^2 + 
         4*delta*ep^3*K^2*k1^2 + 2*K^2*k1*k2 + 2*ep*K^2*k1*k2 - 
         8*delta*ep*K^2*k1*k2 - 4*ep^2*K^2*k1*k2 + 18*delta*ep^2*K^2*k1*k2 - 
         12*delta*ep^3*K^2*k1*k2 - 6*k1^3*k2 + 10*ep*k1^3*k2 + 
         3*delta*ep*k1^3*k2 - 4*ep^2*k1^3*k2 - 2*delta*ep^2*k1^3*k2 - 
         2*K^2*k2^2 + 10*ep*K^2*k2^2 + 5*delta*ep*K^2*k2^2 - 
         16*ep^2*K^2*k2^2 - 22*delta*ep^2*K^2*k2^2 + 8*ep^3*K^2*k2^2 + 
         16*delta*ep^3*K^2*k2^2 + 6*k1^2*k2^2 - 22*ep*k1^2*k2^2 + 
         24*ep^2*k1^2*k2^2 + 6*delta*ep^2*k1^2*k2^2 - 8*ep^3*k1^2*k2^2 - 
         4*delta*ep^3*k1^2*k2^2 - 3*delta*ep*k1*k2^3 + 8*delta*ep^2*k1*k2^3 - 
         4*delta*ep^3*k1*k2^3))/((-1 + ep)*ep*K^2*k1*(-K^2 + k1^2)*(k1 - k2)*
        (k1 + k2)*(-K^2 + k1*k2)), 
      (4*(-(K^4*k1) + 10*ep*K^4*k1 + 4*delta*ep*K^4*k1 - 20*ep^2*K^4*k1 - 
         8*delta*ep^2*K^4*k1 + 8*ep^3*K^4*k1 + 3*K^2*k1^3 - 14*ep*K^2*k1^3 - 
         3*delta*ep*K^2*k1^3 + 20*ep^2*K^2*k1^3 + 8*delta*ep^2*K^2*k1^3 - 
         8*ep^3*K^2*k1^3 - 4*delta*ep^3*K^2*k1^3 + K^4*k2 - 16*ep*K^4*k2 - 
         4*delta*ep*K^4*k2 + 24*ep^2*K^4*k2 - 4*delta*ep^2*K^4*k2 - 
         8*ep^3*K^4*k2 + 8*delta*ep^3*K^4*k2 - 3*K^2*k1^2*k2 + 
         20*ep*K^2*k1^2*k2 + 9*delta*ep*K^2*k1^2*k2 - 24*ep^2*K^2*k1^2*k2 - 
         12*delta*ep^2*K^2*k1^2*k2 + 8*ep^3*K^2*k1^2*k2 + 
         4*delta*ep^3*K^2*k1^2*k2 + 3*K^2*k1*k2^2 + 4*ep*K^2*k1*k2^2 - 
         9*delta*ep*K^2*k1*k2^2 - 4*ep^2*K^2*k1*k2^2 + 24*delta*ep^2*K^2*k1*
          k2^2 - 12*delta*ep^3*K^2*k1*k2^2 - 9*k1^3*k2^2 + 12*ep*k1^3*k2^2 - 
         4*ep^2*k1^3*k2^2 - 3*K^2*k2^3 + 14*ep*K^2*k2^3 + 
         3*delta*ep*K^2*k2^3 - 20*ep^2*K^2*k2^3 - 8*delta*ep^2*K^2*k2^3 + 
         8*ep^3*K^2*k2^3 + 4*delta*ep^3*K^2*k2^3 + 9*k1^2*k2^3 - 
         30*ep*k1^2*k2^3 + 28*ep^2*k1^2*k2^3 - 8*ep^3*k1^2*k2^3))/
       (ep*(-3 + 2*ep)*K^2*k1*(K^2 - k1^2)*(k1 - k2)*(k1 + k2)*
        (K^2 - k1*k2)), (8*(-(delta*K^2*k1) + 5*delta*ep*K^2*k1 + 
         delta^2*ep*K^2*k1 - 8*delta*ep^2*K^2*k1 - 4*delta^2*ep^2*K^2*k1 + 
         4*delta*ep^3*K^2*k1 + 4*delta^2*ep^3*K^2*k1 + delta*K^2*k2 - 
         11*delta*ep*K^2*k2 - delta^2*ep*K^2*k2 + 18*delta*ep^2*K^2*k2 + 
         10*delta^2*ep^2*K^2*k2 - 8*delta*ep^3*K^2*k2 - 8*delta^2*ep^3*K^2*
          k2 + 3*delta*k1^2*k2 - 5*delta*ep*k1^2*k2 - 3*delta^2*ep*k1^2*k2 + 
         2*delta*ep^2*k1^2*k2 + 2*delta^2*ep^2*k1^2*k2 - 3*delta*k1*k2^2 + 
         11*delta*ep*k1*k2^2 + 3*delta^2*ep*k1*k2^2 - 12*delta*ep^2*k1*k2^2 - 
         8*delta^2*ep^2*k1*k2^2 + 4*delta*ep^3*k1*k2^2 + 
         4*delta^2*ep^3*k1*k2^2))/((-1 + ep)*K^2*k1*(K^2 - k1^2)*
        (K^2 - k1*k2)*(k1^2 - k2^2)), (-4*(2*ep*k2 + delta*ep*k2))/
       (k1*(k1 + k2)*(-K^2 + k1*k2)), (2*(K^2 - k2^2))/
       (k1*(k1 + k2)*(-K^2 + k1*k2)), 
      (2*(2*K^2 + 2*delta*ep*K^2 - k1*k2 - delta*ep*k1*k2 - k2^2 - 
         delta*ep*k2^2))/(k1*(k1 + k2)*(-K^2 + k1*k2)), (-1 - delta*ep)/k1}}, 
   k2 -> {{(-1 - 2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, (-1 - 2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, (-1 - 2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0}, 
     {(K^4 - ep*K^4 + 2*delta*ep*K^4 - 2*delta*ep^2*K^4)/
       ((-3 + 2*ep)^2*(K^2 - k2^2)*(-k1^2 + k2^2)), 0, 0, 
      -((3*K^2*k1 - 2*ep*K^2*k1 + K^2*k2 - 2*ep*K^2*k2 - 4*delta*ep*K^2*k2 + 
         6*k1^2*k2 - 10*ep*k1^2*k2 - 3*delta*ep*k1^2*k2 + 4*ep^2*k1^2*k2 + 
         2*delta*ep^2*k1^2*k2 - 3*k1*k2^2 + 2*ep*k1*k2^2 - 
         6*delta*ep*k1*k2^2 + 4*delta*ep^2*k1*k2^2 - 3*k2^3 + 8*ep*k2^3 + 
         9*delta*ep*k2^3 - 4*ep^2*k2^3 - 6*delta*ep^2*k2^3)/
        ((-3 + 2*ep)*(K^2 - k2^2)*(-k1^2 + k2^2))), 
      (-2*K^4 + 2*ep*K^4 - 4*delta*ep*K^4 + 4*delta*ep^2*K^4 + 6*K^2*k1^2 - 
        10*ep*K^2*k1^2 + 3*delta*ep*K^2*k1^2 + 4*ep^2*K^2*k1^2 - 
        5*delta*ep^2*K^2*k1^2 + 2*delta*ep^3*K^2*k1^2 - 
        6*delta*ep*K^2*k1*k2 + 10*delta*ep^2*K^2*k1*k2 - 
        4*delta*ep^3*K^2*k1*k2 + 3*delta*ep*K^2*k2^2 - 
        5*delta*ep^2*K^2*k2^2 + 2*delta*ep^3*K^2*k2^2)/
       ((-3 + 2*ep)^2*(K^2 - k2^2)*(-k1^2 + k2^2)), 
      (-2*(-2*delta*ep*K^2 + 2*delta*ep^2*K^2 + 2*delta^2*ep^2*K^2 - 
         3*delta*ep*k1*k2 + 5*delta*ep^2*k1*k2 + 3*delta^2*ep^2*k1*k2 - 
         2*delta*ep^3*k1*k2 - 2*delta^2*ep^3*k1*k2 + 3*delta*ep*k2^2 - 
         5*delta*ep^2*k2^2 - 3*delta^2*ep^2*k2^2 + 2*delta*ep^3*k2^2 + 
         2*delta^2*ep^3*k2^2))/((-3 + 2*ep)*(K^2 - k2^2)*(-k1^2 + k2^2)), 0, 
      0, 0, 0}, {(K^2*k2 + 2*delta*ep*K^2*k2)/((-3 + 2*ep)*(K^2 - k2^2)*
        (-k1^2 + k2^2)), 0, 0, (6*k1^2 - 10*ep*k1^2 - 3*delta*ep*k1^2 + 
        4*ep^2*k1^2 + 2*delta*ep^2*k1^2 - 6*delta*ep*k1*k2 + 
        4*delta*ep^2*k1*k2 - 2*k2^2 + 6*ep*k2^2 + 5*delta*ep*k2^2 - 
        4*ep^2*k2^2 - 6*delta*ep^2*k2^2)/((-1 + ep)*(k1^2 - k2^2)*
        (-K^2 + k2^2)), -((3*K^2*k1 - 2*ep*K^2*k1 + 6*delta*ep*K^2*k1 - 
         4*delta*ep^2*K^2*k1 - K^2*k2 + 2*ep*K^2*k2 - 2*delta*ep*K^2*k2 + 
         4*delta*ep^2*K^2*k2 - 6*k1^2*k2 + 4*ep*k1^2*k2 - 
         3*delta*ep*k1^2*k2 + 2*delta*ep^2*k1^2*k2 - 3*k1*k2^2 + 
         2*ep*k1*k2^2 + 3*k2^3 - 2*ep*k2^3 + 3*delta*ep*k2^3 - 
         2*delta*ep^2*k2^3)/((-3 + 2*ep)*(K^2 - k2^2)*(-k1^2 + k2^2))), 
      (-2*(3*delta*ep*k1 - 5*delta*ep^2*k1 - 3*delta^2*ep^2*k1 + 
         2*delta*ep^3*k1 + 2*delta^2*ep^3*k1 - delta*ep*k2 + 
         3*delta*ep^2*k2 + delta^2*ep^2*k2 - 2*delta*ep^3*k2 - 
         2*delta^2*ep^3*k2))/((-1 + ep)*(k1^2 - k2^2)*(-K^2 + k2^2)), 0, 0, 
      0, 0}, {0, 0, 0, -1, 0, 0, 0, 0, 0, 0}, 
     {(-2*(-2*ep*K^4 + 2*ep^2*K^4 - 4*delta*ep^2*K^4 + 4*delta*ep^3*K^4 - 
         K^2*k1*k2 + ep*K^2*k1*k2 - 2*delta*ep*K^2*k1*k2 + 
         2*delta*ep^2*K^2*k1*k2 + K^2*k2^2 + ep*K^2*k2^2 + 
         2*delta*ep*K^2*k2^2 - 2*ep^2*K^2*k2^2 + 2*delta*ep^2*K^2*k2^2 - 
         4*delta*ep^3*K^2*k2^2))/(ep*(-3 + 2*ep)*(k1 - k2)*(k1 + k2)*
        (-K^2 + k1*k2)*(-K^2 + k2^2)), -((-K^2 - 2*delta*ep*K^2)/
        ((k1 + k2)*(-K^2 + k1*k2))), 0, 
      (2*(-6*ep*K^4*k1 + 4*ep^2*K^4*k1 - 2*ep*K^4*k2 + 4*ep^2*K^4*k2 + 
         8*delta*ep^2*K^4*k2 + 3*delta*ep*K^2*k1^2*k2 - 2*delta*ep^2*K^2*k1^2*
          k2 + 2*K^2*k1*k2^2 - 8*delta*ep*K^2*k1*k2^2 + 8*delta*ep^2*K^2*k1*
          k2^2 - 6*k1^3*k2^2 + 10*ep*k1^3*k2^2 + 3*delta*ep*k1^3*k2^2 - 
         4*ep^2*k1^3*k2^2 - 2*delta*ep^2*k1^3*k2^2 - 2*K^2*k2^3 + 
         8*ep*K^2*k2^3 + 5*delta*ep*K^2*k2^3 - 8*ep^2*K^2*k2^3 - 
         14*delta*ep^2*K^2*k2^3 + 6*k1^2*k2^3 - 10*ep*k1^2*k2^3 + 
         4*ep^2*k1^2*k2^3 - 3*delta*ep*k1*k2^4 + 2*delta*ep^2*k1*k2^4))/
       (ep*K^2*(k1 - k2)*(k1 + k2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (2*(-4*ep*K^6 + 4*ep^2*K^6 - 8*delta*ep^2*K^6 + 8*delta*ep^3*K^6 + 
         3*ep*K^4*k1^2 - 8*ep^2*K^4*k1^2 - 3*delta*ep^2*K^4*k1^2 + 
         4*ep^3*K^4*k1^2 + 2*delta*ep^3*K^4*k1^2 + K^4*k1*k2 - 
         3*ep*K^4*k1*k2 - 4*delta*ep*K^4*k1*k2 + 8*ep^2*K^4*k1*k2 + 
         10*delta*ep^2*K^4*k1*k2 - 4*ep^3*K^4*k1*k2 - 4*delta*ep^3*K^4*k1*
          k2 - 3*K^2*k1^3*k2 + 11*ep*K^2*k1^3*k2 + 3*delta*ep*K^2*k1^3*k2 - 
         12*ep^2*K^2*k1^3*k2 - 5*delta*ep^2*K^2*k1^3*k2 + 
         4*ep^3*K^2*k1^3*k2 + 2*delta*ep^3*K^2*k1^3*k2 - K^4*k2^2 + 
         16*ep*K^4*k2^2 + 4*delta*ep*K^4*k2^2 - 24*ep^2*K^4*k2^2 + 
         delta*ep^2*K^4*k2^2 + 8*ep^3*K^4*k2^2 - 6*delta*ep^3*K^4*k2^2 + 
         3*K^2*k1^2*k2^2 - 14*ep*K^2*k1^2*k2^2 - 9*delta*ep*K^2*k1^2*k2^2 + 
         20*ep^2*K^2*k1^2*k2^2 + 18*delta*ep^2*K^2*k1^2*k2^2 - 
         8*ep^3*K^2*k1^2*k2^2 - 8*delta*ep^3*K^2*k1^2*k2^2 - 3*K^2*k1*k2^3 + 
         5*ep*K^2*k1*k2^3 + 9*delta*ep*K^2*k1*k2^3 - 8*ep^2*K^2*k1*k2^3 - 
         21*delta*ep^2*K^2*k1*k2^3 + 4*ep^3*K^2*k1*k2^3 + 
         10*delta*ep^3*K^2*k1*k2^3 + 9*k1^3*k2^3 - 21*ep*k1^3*k2^3 + 
         16*ep^2*k1^3*k2^3 - 4*ep^3*k1^3*k2^3 + 3*K^2*k2^4 - 14*ep*K^2*k2^4 - 
         3*delta*ep*K^2*k2^4 + 20*ep^2*K^2*k2^4 + 8*delta*ep^2*K^2*k2^4 - 
         8*ep^3*K^2*k2^4 - 4*delta*ep^3*K^2*k2^4 - 9*k1^2*k2^4 + 
         21*ep*k1^2*k2^4 - 16*ep^2*k1^2*k2^4 + 4*ep^3*k1^2*k2^4))/
       (ep*(-3 + 2*ep)*K^2*(k1 - k2)*(k1 + k2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (-4*(-4*delta*ep*K^4 + 4*delta*ep^2*K^4 + 4*delta^2*ep^2*K^4 + 
         delta*K^2*k1*k2 - 3*delta*ep*K^2*k1*k2 - delta^2*ep*K^2*k1*k2 + 
         2*delta*ep^2*K^2*k1*k2 + 2*delta^2*ep^2*K^2*k1*k2 - delta*K^2*k2^2 + 
         7*delta*ep*K^2*k2^2 + delta^2*ep*K^2*k2^2 - 6*delta*ep^2*K^2*k2^2 - 
         6*delta^2*ep^2*K^2*k2^2 - 3*delta*k1^2*k2^2 + 5*delta*ep*k1^2*k2^2 + 
         3*delta^2*ep*k1^2*k2^2 - 2*delta*ep^2*k1^2*k2^2 - 
         2*delta^2*ep^2*k1^2*k2^2 + 3*delta*k1*k2^3 - 5*delta*ep*k1*k2^3 - 
         3*delta^2*ep*k1*k2^3 + 2*delta*ep^2*k1*k2^3 + 2*delta^2*ep^2*k1*
          k2^3))/(K^2*(k1 - k2)*(k1 + k2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (-2*(2*ep*k1*k2 + delta*ep*k1*k2))/((k1 + k2)*(-K^2 + k1*k2)), 
      -((K^2*k2 - k1^2*k2)/((k1 + k2)*(-K^2 + k1*k2))), 
      -((-(K^2*k1) - delta*ep*K^2*k1 + K^2*k2 + delta*ep*K^2*k2)/
        ((k1 + k2)*(-K^2 + k1*k2))), 0}, 
     {(-2*(-2*K^2*k1 - 2*ep*K^2*k1 - 5*delta*ep*K^2*k1 + 4*ep^2*K^2*k1 - 
         5*delta*ep^2*K^2*k1 - 2*delta^2*ep^2*K^2*k1 + 10*delta*ep^3*K^2*k1 - 
         2*delta^2*ep^3*K^2*k1 + 4*delta^2*ep^4*K^2*k1 + 3*K^2*k2 - 
         9*ep*K^2*k2 + 5*delta*ep*K^2*k2 - 2*ep^2*K^2*k2 - 
         19*delta*ep^2*K^2*k2 - 2*delta^2*ep^2*K^2*k2 + 8*ep^3*K^2*k2 - 
         2*delta*ep^3*K^2*k2 - 2*delta^2*ep^3*K^2*k2 + 16*delta*ep^4*K^2*k2 + 
         4*delta^2*ep^4*K^2*k2 - 3*k1*k2^2 + 5*ep*k1*k2^2 - 
         6*delta*ep*k1*k2^2 - 2*ep^2*k1*k2^2 + 10*delta*ep^2*k1*k2^2 - 
         4*delta*ep^3*k1*k2^2))/(ep*(-3 + 2*ep)*(K^2 - k1*k2)*(K^2 - k2^2)*
        (k1^2 - k2^2)), (-2*K^2*k1 - 5*delta*ep*K^2*k1 - 
        2*delta^2*ep^2*K^2*k1 - 4*ep*K^2*k2 - delta*ep*K^2*k2 - 
        8*delta*ep^2*K^2*k2 - 2*delta^2*ep^2*K^2*k2)/
       ((k1 + k2)*(-K^2 + k1*k2)*(-K^2 + k2^2)), 0, 
      (4*(-18*ep*K^2*k1^2 + 24*ep^2*K^2*k1^2 + 6*delta*ep^2*K^2*k1^2 + 
         3*delta^2*ep^2*K^2*k1^2 - 8*ep^3*K^2*k1^2 - 4*delta*ep^3*K^2*k1^2 - 
         2*delta^2*ep^3*K^2*k1^2 + 2*K^2*k1*k2 - 8*ep*K^2*k1*k2 - 
         7*delta*ep*K^2*k1*k2 - 4*ep^2*K^2*k1*k2 + 24*delta*ep^2*K^2*k1*k2 + 
         2*delta^2*ep^2*K^2*k1*k2 + 8*ep^3*K^2*k1*k2 - 4*delta*ep^3*K^2*k1*
          k2 + 4*delta^2*ep^3*K^2*k1*k2 - 6*k1^3*k2 + 22*ep*k1^3*k2 + 
         3*delta*ep*k1^3*k2 - 24*ep^2*k1^3*k2 - 8*delta*ep^2*k1^3*k2 + 
         8*ep^3*k1^3*k2 + 4*delta*ep^3*k1^3*k2 + 4*ep*K^2*k2^2 + 
         delta*ep*K^2*k2^2 - 16*ep^2*K^2*k2^2 - 14*delta*ep^2*K^2*k2^2 - 
         delta^2*ep^2*K^2*k2^2 + 16*ep^3*K^2*k2^2 + 32*delta*ep^3*K^2*k2^2 + 
         6*delta^2*ep^3*K^2*k2^2 - 12*ep*k1^2*k2^2 + 3*delta*ep*k1^2*k2^2 + 
         20*ep^2*k1^2*k2^2 - 2*delta*ep^2*k1^2*k2^2 - 8*ep^3*k1^2*k2^2 + 
         6*delta*ep^2*k1*k2^3 - 4*delta*ep^3*k1*k2^3))/
       (ep*K^2*(K^2 - k1*k2)*(K^2 - k2^2)*(k1^2 - k2^2)), 
      (2*(2*K^4*k1 - 32*ep*K^4*k1 - 4*delta*ep*K^4*k1 + 48*ep^2*K^4*k1 - 
         38*delta*ep^2*K^4*k1 - 4*delta^2*ep^2*K^4*k1 - 16*ep^3*K^4*k1 + 
         60*delta*ep^3*K^4*k1 - 4*delta^2*ep^3*K^4*k1 - 
         16*delta*ep^4*K^4*k1 + 8*delta^2*ep^4*K^4*k1 - 6*K^2*k1^3 + 
         28*ep*K^2*k1^3 + 3*delta*ep*K^2*k1^3 - 40*ep^2*K^2*k1^3 - 
         2*delta*ep^2*K^2*k1^3 + 3*delta^2*ep^2*K^2*k1^3 + 16*ep^3*K^2*k1^3 - 
         12*delta*ep^3*K^2*k1^3 - 8*delta^2*ep^3*K^2*k1^3 + 
         8*delta*ep^4*K^2*k1^3 + 4*delta^2*ep^4*K^2*k1^3 + 10*ep*K^4*k2 + 
         4*delta*ep*K^4*k2 - 44*ep^2*K^4*k2 - 10*delta*ep^2*K^4*k2 - 
         4*delta^2*ep^2*K^4*k2 + 32*ep^3*K^4*k2 - 44*delta*ep^3*K^4*k2 - 
         4*delta^2*ep^3*K^4*k2 + 48*delta*ep^4*K^4*k2 + 8*delta^2*ep^4*K^4*
          k2 + 42*ep*K^2*k1^2*k2 - 9*delta*ep*K^2*k1^2*k2 - 
         52*ep^2*K^2*k1^2*k2 + 60*delta*ep^2*K^2*k1^2*k2 - 
         3*delta^2*ep^2*K^2*k1^2*k2 - 8*ep^3*K^2*k1^2*k2 - 
         84*delta*ep^3*K^2*k1^2*k2 + 8*delta^2*ep^3*K^2*k1^2*k2 + 
         16*ep^4*K^2*k1^2*k2 + 32*delta*ep^4*K^2*k1^2*k2 - 
         4*delta^2*ep^4*K^2*k1^2*k2 - 6*K^2*k1*k2^2 + 22*ep*K^2*k1*k2^2 + 
         9*delta*ep*K^2*k1*k2^2 - 24*ep^2*K^2*k1*k2^2 - 60*delta*ep^2*K^2*k1*
          k2^2 - 3*delta^2*ep^2*K^2*k1*k2^2 + 32*ep^3*K^2*k1*k2^2 + 
         108*delta*ep^3*K^2*k1*k2^2 + 8*delta^2*ep^3*K^2*k1*k2^2 - 
         16*ep^4*K^2*k1*k2^2 - 48*delta*ep^4*K^2*k1*k2^2 - 
         4*delta^2*ep^4*K^2*k1*k2^2 + 18*k1^3*k2^2 - 78*ep*k1^3*k2^2 + 
         116*ep^2*k1^3*k2^2 - 72*ep^3*k1^3*k2^2 + 16*ep^4*k1^3*k2^2 - 
         12*ep*K^2*k2^3 - 3*delta*ep*K^2*k2^3 + 56*ep^2*K^2*k2^3 + 
         26*delta*ep^2*K^2*k2^3 + 3*delta^2*ep^2*K^2*k2^3 - 
         80*ep^3*K^2*k2^3 - 52*delta*ep^3*K^2*k2^3 - 8*delta^2*ep^3*K^2*
          k2^3 + 32*ep^4*K^2*k2^3 + 24*delta*ep^4*K^2*k2^3 + 
         4*delta^2*ep^4*K^2*k2^3 + 36*ep*k1^2*k2^3 - 84*ep^2*k1^2*k2^3 + 
         64*ep^3*k1^2*k2^3 - 16*ep^4*k1^2*k2^3))/(ep*(-3 + 2*ep)*K^2*
        (K^2 - k1*k2)*(K^2 - k2^2)*(k1^2 - k2^2)), 
      (-8*(delta*K^2*k1 - 13*delta*ep*K^2*k1 - 2*delta^2*ep*K^2*k1 + 
         16*delta*ep^2*K^2*k1 + 11*delta^2*ep^2*K^2*k1 + 
         delta^3*ep^2*K^2*k1 - 4*delta*ep^3*K^2*k1 - 2*delta^2*ep^3*K^2*k1 + 
         2*delta^3*ep^3*K^2*k1 + 2*delta*ep*K^2*k2 - delta^2*ep*K^2*k2 - 
         14*delta*ep^2*K^2*k2 - 3*delta^2*ep^2*K^2*k2 + delta^3*ep^2*K^2*k2 + 
         12*delta*ep^3*K^2*k2 + 14*delta^2*ep^3*K^2*k2 + 
         2*delta^3*ep^3*K^2*k2 - 3*delta*k1^2*k2 + 11*delta*ep*k1^2*k2 + 
         3*delta^2*ep*k1^2*k2 - 12*delta*ep^2*k1^2*k2 - 8*delta^2*ep^2*k1^2*
          k2 + 4*delta*ep^3*k1^2*k2 + 4*delta^2*ep^3*k1^2*k2 - 
         6*delta*ep*k1*k2^2 + 10*delta*ep^2*k1*k2^2 + 6*delta^2*ep^2*k1*
          k2^2 - 4*delta*ep^3*k1*k2^2 - 4*delta^2*ep^3*k1*k2^2))/
       (K^2*(K^2 - k1*k2)*(K^2 - k2^2)*(k1^2 - k2^2)), 
      (2*(4*ep*K^2*k1 + 2*delta*ep*K^2*k1 + 2*delta*ep^2*K^2*k1 + 
         delta^2*ep^2*K^2*k1 + 2*ep*K^2*k2 + delta*ep*K^2*k2 + 
         2*delta*ep^2*K^2*k2 + delta^2*ep^2*K^2*k2 - 2*ep*k1*k2^2 - 
         delta*ep*k1*k2^2 + 8*ep^2*k1*k2^2 + 4*delta*ep^2*k1*k2^2))/
       ((k1 + k2)*(-K^2 + k1*k2)*(-K^2 + k2^2)), 
      (K^4 - 2*K^2*k1^2 - delta*ep*K^2*k1^2 + K^2*k1*k2 + 
        delta*ep*K^2*k1*k2 + K^2*k2^2 + 4*ep*K^2*k2^2 + 2*delta*ep*K^2*k2^2 - 
        4*ep*k1^2*k2^2 - delta*ep*k1^2*k2^2 - k1*k2^3 - delta*ep*k1*k2^3)/
       ((k1 + k2)*(-K^2 + k1*k2)*(-K^2 + k2^2)), 
      (2*K^4 + 2*delta*ep*K^4 - 2*K^2*k1^2 - 3*delta*ep*K^2*k1^2 - 
        delta^2*ep^2*K^2*k1^2 - 4*ep*K^2*k1*k2 - 4*delta*ep^2*K^2*k1*k2 + 
        4*ep*K^2*k2^2 + delta*ep*K^2*k2^2 + 4*delta*ep^2*K^2*k2^2 + 
        delta^2*ep^2*K^2*k2^2)/((k1 + k2)*(-K^2 + k1*k2)*(-K^2 + k2^2)), 0}, 
     {(2*(-(K^2*k1) - ep*K^2*k1 - 2*delta*ep*K^2*k1 + 2*ep^2*K^2*k1 - 
         2*delta*ep^2*K^2*k1 + 4*delta*ep^3*K^2*k1 + K^2*k2 - 2*ep*K^2*k2 + 
         2*delta*ep*K^2*k2 - 4*delta*ep^2*K^2*k2 + 3*ep*k1*k2^2 - 
         2*ep^2*k1*k2^2 + 6*delta*ep^2*k1*k2^2 - 4*delta*ep^3*k1*k2^2))/
       (ep*(-3 + 2*ep)*(k1 - k2)*(k1 + k2)*(-K^2 + k1*k2)*(-K^2 + k2^2)), 
      (-k1 - 2*delta*ep*k1)/((k1 + k2)*(-K^2 + k1*k2)), 0, 
      (2*(-12*ep*K^2*k1^2 + 3*delta*ep*K^2*k1^2 + 20*ep^2*K^2*k1^2 - 
         2*delta*ep^2*K^2*k1^2 - 8*ep^3*K^2*k1^2 + 2*K^2*k1*k2 - 
         10*ep*K^2*k1*k2 - 8*delta*ep*K^2*k1*k2 + 16*ep^2*K^2*k1*k2 + 
         30*delta*ep^2*K^2*k1*k2 - 8*ep^3*K^2*k1*k2 - 20*delta*ep^3*K^2*k1*
          k2 - 6*k1^3*k2 + 22*ep*k1^3*k2 + 3*delta*ep*k1^3*k2 - 
         24*ep^2*k1^3*k2 - 8*delta*ep^2*k1^3*k2 + 8*ep^3*k1^3*k2 + 
         4*delta*ep^3*k1^3*k2 - 2*K^2*k2^2 + 10*ep*K^2*k2^2 + 
         5*delta*ep*K^2*k2^2 - 16*ep^2*K^2*k2^2 - 16*delta*ep^2*K^2*k2^2 + 
         8*ep^3*K^2*k2^2 + 12*delta*ep^3*K^2*k2^2 + 6*k1^2*k2^2 - 
         10*ep*k1^2*k2^2 + 4*ep^2*k1^2*k2^2 - 6*delta*ep^2*k1^2*k2^2 + 
         4*delta*ep^3*k1^2*k2^2 - 3*delta*ep*k1*k2^3 + 2*delta*ep^2*k1*k2^3))/
       ((-1 + ep)*ep*K^2*(k1 - k2)*(k1 + k2)*(-K^2 + k1*k2)*(-K^2 + k2^2)), 
      (-2*(K^4*k1 - 16*ep*K^4*k1 - 4*delta*ep*K^4*k1 + 24*ep^2*K^4*k1 - 
         4*delta*ep^2*K^4*k1 - 8*ep^3*K^4*k1 + 8*delta*ep^3*K^4*k1 - 
         3*K^2*k1^3 + 14*ep*K^2*k1^3 + 3*delta*ep*K^2*k1^3 - 
         20*ep^2*K^2*k1^3 - 8*delta*ep^2*K^2*k1^3 + 8*ep^3*K^2*k1^3 + 
         4*delta*ep^3*K^2*k1^3 - K^4*k2 + 10*ep*K^4*k2 + 4*delta*ep*K^4*k2 - 
         20*ep^2*K^4*k2 - 8*delta*ep^2*K^4*k2 + 8*ep^3*K^4*k2 + 
         3*K^2*k1^2*k2 + 4*ep*K^2*k1^2*k2 - 9*delta*ep*K^2*k1^2*k2 - 
         4*ep^2*K^2*k1^2*k2 + 24*delta*ep^2*K^2*k1^2*k2 - 
         12*delta*ep^3*K^2*k1^2*k2 - 3*K^2*k1*k2^2 + 20*ep*K^2*k1*k2^2 + 
         9*delta*ep*K^2*k1*k2^2 - 24*ep^2*K^2*k1*k2^2 - 12*delta*ep^2*K^2*k1*
          k2^2 + 8*ep^3*K^2*k1*k2^2 + 4*delta*ep^3*K^2*k1*k2^2 + 
         9*k1^3*k2^2 - 30*ep*k1^3*k2^2 + 28*ep^2*k1^3*k2^2 - 
         8*ep^3*k1^3*k2^2 + 3*K^2*k2^3 - 14*ep*K^2*k2^3 - 
         3*delta*ep*K^2*k2^3 + 20*ep^2*K^2*k2^3 + 8*delta*ep^2*K^2*k2^3 - 
         8*ep^3*K^2*k2^3 - 4*delta*ep^3*K^2*k2^3 - 9*k1^2*k2^3 + 
         12*ep*k1^2*k2^3 - 4*ep^2*k1^2*k2^3))/(ep*(-3 + 2*ep)*K^2*(k1 - k2)*
        (k1 + k2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (-4*(delta*K^2*k1 - 11*delta*ep*K^2*k1 - delta^2*ep*K^2*k1 + 
         18*delta*ep^2*K^2*k1 + 10*delta^2*ep^2*K^2*k1 - 
         8*delta*ep^3*K^2*k1 - 8*delta^2*ep^3*K^2*k1 - delta*K^2*k2 + 
         5*delta*ep*K^2*k2 + delta^2*ep*K^2*k2 - 8*delta*ep^2*K^2*k2 - 
         4*delta^2*ep^2*K^2*k2 + 4*delta*ep^3*K^2*k2 + 4*delta^2*ep^3*K^2*
          k2 - 3*delta*k1^2*k2 + 11*delta*ep*k1^2*k2 + 3*delta^2*ep*k1^2*k2 - 
         12*delta*ep^2*k1^2*k2 - 8*delta^2*ep^2*k1^2*k2 + 
         4*delta*ep^3*k1^2*k2 + 4*delta^2*ep^3*k1^2*k2 + 3*delta*k1*k2^2 - 
         5*delta*ep*k1*k2^2 - 3*delta^2*ep*k1*k2^2 + 2*delta*ep^2*k1*k2^2 + 
         2*delta^2*ep^2*k1*k2^2))/((-1 + ep)*K^2*(K^2 - k1*k2)*(K^2 - k2^2)*
        (k1^2 - k2^2)), (2*(2*ep*k1 + delta*ep*k1))/
       ((k1 + k2)*(-K^2 + k1*k2)), 
      -((-K^2 + k1^2)/((k1 + k2)*(-K^2 + k1*k2))), 
      -((-2*K^2 - 2*delta*ep*K^2 + k1^2 + delta*ep*k1^2 + k1*k2 + 
         delta*ep*k1*k2)/((k1 + k2)*(-K^2 + k1*k2))), 0}, 
     {(-4*(-(K^2*k1) - ep*K^2*k1 - 2*delta*ep*K^2*k1 + 2*ep^2*K^2*k1 - 
         2*delta*ep^2*K^2*k1 + 4*delta*ep^3*K^2*k1 + K^2*k2 - 2*ep*K^2*k2 + 
         2*delta*ep*K^2*k2 - 4*delta*ep^2*K^2*k2 + 3*ep*k1*k2^2 - 
         2*ep^2*k1*k2^2 + 6*delta*ep^2*k1*k2^2 - 4*delta*ep^3*k1*k2^2))/
       (ep*(-3 + 2*ep)*(k1 - k2)*k2*(k1 + k2)*(-K^2 + k1*k2)*(-K^2 + k2^2)), 
      (2*(k1 + 2*delta*ep*k1))/(k2*(k1 + k2)*(-K^2 + k1*k2)), 
      (-1 - 2*delta*ep)/(k2*(k1 + k2)), 
      (-4*(-12*ep*K^2*k1^2 + 3*delta*ep*K^2*k1^2 + 20*ep^2*K^2*k1^2 - 
         2*delta*ep^2*K^2*k1^2 - 8*ep^3*K^2*k1^2 + 2*K^2*k1*k2 - 
         10*ep*K^2*k1*k2 - 8*delta*ep*K^2*k1*k2 + 16*ep^2*K^2*k1*k2 + 
         30*delta*ep^2*K^2*k1*k2 - 8*ep^3*K^2*k1*k2 - 20*delta*ep^3*K^2*k1*
          k2 - 6*k1^3*k2 + 22*ep*k1^3*k2 + 3*delta*ep*k1^3*k2 - 
         24*ep^2*k1^3*k2 - 8*delta*ep^2*k1^3*k2 + 8*ep^3*k1^3*k2 + 
         4*delta*ep^3*k1^3*k2 - 2*K^2*k2^2 + 10*ep*K^2*k2^2 + 
         5*delta*ep*K^2*k2^2 - 16*ep^2*K^2*k2^2 - 16*delta*ep^2*K^2*k2^2 + 
         8*ep^3*K^2*k2^2 + 12*delta*ep^3*K^2*k2^2 + 6*k1^2*k2^2 - 
         10*ep*k1^2*k2^2 + 4*ep^2*k1^2*k2^2 - 6*delta*ep^2*k1^2*k2^2 + 
         4*delta*ep^3*k1^2*k2^2 - 3*delta*ep*k1*k2^3 + 2*delta*ep^2*k1*k2^3))/
       ((-1 + ep)*ep*K^2*(k1 - k2)*k2*(k1 + k2)*(-K^2 + k1*k2)*
        (-K^2 + k2^2)), (4*(K^4*k1 - 16*ep*K^4*k1 - 4*delta*ep*K^4*k1 + 
         24*ep^2*K^4*k1 - 4*delta*ep^2*K^4*k1 - 8*ep^3*K^4*k1 + 
         8*delta*ep^3*K^4*k1 - 3*K^2*k1^3 + 14*ep*K^2*k1^3 + 
         3*delta*ep*K^2*k1^3 - 20*ep^2*K^2*k1^3 - 8*delta*ep^2*K^2*k1^3 + 
         8*ep^3*K^2*k1^3 + 4*delta*ep^3*K^2*k1^3 - K^4*k2 + 10*ep*K^4*k2 + 
         4*delta*ep*K^4*k2 - 20*ep^2*K^4*k2 - 8*delta*ep^2*K^4*k2 + 
         8*ep^3*K^4*k2 + 3*K^2*k1^2*k2 + 4*ep*K^2*k1^2*k2 - 
         9*delta*ep*K^2*k1^2*k2 - 4*ep^2*K^2*k1^2*k2 + 24*delta*ep^2*K^2*k1^2*
          k2 - 12*delta*ep^3*K^2*k1^2*k2 - 3*K^2*k1*k2^2 + 
         20*ep*K^2*k1*k2^2 + 9*delta*ep*K^2*k1*k2^2 - 24*ep^2*K^2*k1*k2^2 - 
         12*delta*ep^2*K^2*k1*k2^2 + 8*ep^3*K^2*k1*k2^2 + 
         4*delta*ep^3*K^2*k1*k2^2 + 9*k1^3*k2^2 - 30*ep*k1^3*k2^2 + 
         28*ep^2*k1^3*k2^2 - 8*ep^3*k1^3*k2^2 + 3*K^2*k2^3 - 14*ep*K^2*k2^3 - 
         3*delta*ep*K^2*k2^3 + 20*ep^2*K^2*k2^3 + 8*delta*ep^2*K^2*k2^3 - 
         8*ep^3*K^2*k2^3 - 4*delta*ep^3*K^2*k2^3 - 9*k1^2*k2^3 + 
         12*ep*k1^2*k2^3 - 4*ep^2*k1^2*k2^3))/(ep*(-3 + 2*ep)*K^2*(k1 - k2)*
        k2*(k1 + k2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (8*(-(delta*K^2*k1) + 11*delta*ep*K^2*k1 + delta^2*ep*K^2*k1 - 
         18*delta*ep^2*K^2*k1 - 10*delta^2*ep^2*K^2*k1 + 
         8*delta*ep^3*K^2*k1 + 8*delta^2*ep^3*K^2*k1 + delta*K^2*k2 - 
         5*delta*ep*K^2*k2 - delta^2*ep*K^2*k2 + 8*delta*ep^2*K^2*k2 + 
         4*delta^2*ep^2*K^2*k2 - 4*delta*ep^3*K^2*k2 - 4*delta^2*ep^3*K^2*
          k2 + 3*delta*k1^2*k2 - 11*delta*ep*k1^2*k2 - 3*delta^2*ep*k1^2*k2 + 
         12*delta*ep^2*k1^2*k2 + 8*delta^2*ep^2*k1^2*k2 - 
         4*delta*ep^3*k1^2*k2 - 4*delta^2*ep^3*k1^2*k2 - 3*delta*k1*k2^2 + 
         5*delta*ep*k1*k2^2 + 3*delta^2*ep*k1*k2^2 - 2*delta*ep^2*k1*k2^2 - 
         2*delta^2*ep^2*k1*k2^2))/((-1 + ep)*K^2*k2*(K^2 - k1*k2)*
        (K^2 - k2^2)*(-k1^2 + k2^2)), (-4*(2*ep*k1 + delta*ep*k1))/
       (k2*(k1 + k2)*(-K^2 + k1*k2)), (-2*(K^2 - k1^2))/
       (k2*(k1 + k2)*(-K^2 + k1*k2)), 
      (2*(-2*K^2 - 2*delta*ep*K^2 + k1^2 + delta*ep*k1^2 + k1*k2 + 
         delta*ep*k1*k2))/(k2*(k1 + k2)*(-K^2 + k1*k2)), 
      (-1 - delta*ep)/k2}}, K -> {{(1 - 2*ep)/K, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, (-2*ep)/K, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, (-1 - 2*ep)/K, 0, 0, 0, 
      0, 0, 0, 0}, {(K^5 - ep*K^5 + 2*delta*ep*K^5 - 2*delta*ep^2*K^5 - 
        K^3*k1*k2 + ep*K^3*k1*k2 - 2*delta*ep*K^3*k1*k2 + 
        2*delta*ep^2*K^3*k1*k2)/((-3 + 2*ep)^2*(K^2 - k1^2)*(k1 - k2)*
        (K^2 - k2^2)), 0, 0, (-6*K^3*k1 + 10*ep*K^3*k1 + 6*delta*ep*K^3*k1 - 
        4*ep^2*K^3*k1 - 4*delta*ep^2*K^3*k1 + 6*K*k1^3 - 10*ep*K*k1^3 - 
        3*delta*ep*K*k1^3 + 4*ep^2*K*k1^3 + 2*delta*ep^2*K*k1^3 + 2*K^3*k2 - 
        6*ep*K^3*k2 - 2*delta*ep*K^3*k2 + 4*ep^2*K^3*k2 + 
        4*delta*ep^2*K^3*k2 - 6*K*k1^2*k2 + 10*ep*K*k1^2*k2 - 
        3*delta*ep*K*k1^2*k2 - 4*ep^2*K*k1^2*k2 + 2*delta*ep^2*K*k1^2*k2 + 
        4*K*k1*k2^2 - 4*ep*K*k1*k2^2 + 5*delta*ep*K*k1*k2^2 - 
        6*delta*ep^2*K*k1*k2^2 - 3*delta*ep*K*k2^3 + 2*delta*ep^2*K*k2^3)/
       ((-3 + 2*ep)*(K^2 - k1^2)*(k1 - k2)*(K^2 - k2^2)), 
      (-2*K^5 + 2*ep*K^5 - 4*delta*ep*K^5 + 4*delta*ep^2*K^5 + 
        3*delta*ep*K^3*k1^2 - 5*delta*ep^2*K^3*k1^2 + 2*delta*ep^3*K^3*k1^2 + 
        8*K^3*k1*k2 - 12*ep*K^3*k1*k2 - 2*delta*ep*K^3*k1*k2 + 
        4*ep^2*K^3*k1*k2 + 6*delta*ep^2*K^3*k1*k2 - 4*delta*ep^3*K^3*k1*k2 - 
        6*K*k1^3*k2 + 10*ep*K*k1^3*k2 - 3*delta*ep*K*k1^3*k2 - 
        4*ep^2*K*k1^3*k2 + 5*delta*ep^2*K*k1^3*k2 - 2*delta*ep^3*K*k1^3*k2 + 
        3*delta*ep*K^3*k2^2 - 5*delta*ep^2*K^3*k2^2 + 2*delta*ep^3*K^3*k2^2 + 
        6*K*k1^2*k2^2 - 10*ep*K*k1^2*k2^2 + 6*delta*ep*K*k1^2*k2^2 + 
        4*ep^2*K*k1^2*k2^2 - 10*delta*ep^2*K*k1^2*k2^2 + 
        4*delta*ep^3*K*k1^2*k2^2 - 6*K*k1*k2^3 + 10*ep*K*k1*k2^3 - 
        3*delta*ep*K*k1*k2^3 - 4*ep^2*K*k1*k2^3 + 5*delta*ep^2*K*k1*k2^3 - 
        2*delta*ep^3*K*k1*k2^3)/((-3 + 2*ep)^2*(K^2 - k1^2)*(k1 - k2)*
        (K^2 - k2^2)), (-2*(-2*delta*ep*K^3 + 2*delta*ep^2*K^3 + 
         2*delta^2*ep^2*K^3 + 3*delta*ep*K*k1^2 - 5*delta*ep^2*K*k1^2 - 
         3*delta^2*ep^2*K*k1^2 + 2*delta*ep^3*K*k1^2 + 2*delta^2*ep^3*K*
          k1^2 - 4*delta*ep*K*k1*k2 + 8*delta*ep^2*K*k1*k2 + 
         4*delta^2*ep^2*K*k1*k2 - 4*delta*ep^3*K*k1*k2 - 
         4*delta^2*ep^3*K*k1*k2 + 3*delta*ep*K*k2^2 - 5*delta*ep^2*K*k2^2 - 
         3*delta^2*ep^2*K*k2^2 + 2*delta*ep^3*K*k2^2 + 2*delta^2*ep^3*K*
          k2^2))/((-3 + 2*ep)*(K^2 - k1^2)*(k1 - k2)*(K^2 - k2^2)), 0, 0, 0, 
      0}, {(-K^3 - 2*delta*ep*K^3)/((-3 + 2*ep)*(K^2 - k1^2)*(K^2 - k2^2)), 
      0, 0, (3*delta*ep*K^2*k1 - 2*delta*ep^2*K^2*k1 + 2*K^2*k2 - 
        6*ep*K^2*k2 - 5*delta*ep*K^2*k2 + 4*ep^2*K^2*k2 + 
        6*delta*ep^2*K^2*k2 - 6*k1^2*k2 + 10*ep*k1^2*k2 + 
        3*delta*ep*k1^2*k2 - 4*ep^2*k1^2*k2 - 2*delta*ep^2*k1^2*k2 + 
        3*delta*ep*k1*k2^2 - 2*delta*ep^2*k1*k2^2)/((-1 + ep)*K*(K^2 - k1^2)*
        (K^2 - k2^2)), (-K^4 + 8*ep*K^4 + 4*delta*ep*K^4 - 4*ep^2*K^4 + 
        3*K^2*k1^2 - 8*ep*K^2*k1^2 - 3*delta*ep*K^2*k1^2 + 4*ep^2*K^2*k1^2 + 
        2*delta*ep^2*K^2*k1^2 + 6*delta*ep*K^2*k1*k2 - 4*delta*ep^2*K^2*k1*
         k2 + 3*K^2*k2^2 - 8*ep*K^2*k2^2 - 3*delta*ep*K^2*k2^2 + 
        4*ep^2*K^2*k2^2 + 2*delta*ep^2*K^2*k2^2 - 9*k1^2*k2^2 + 
        12*ep*k1^2*k2^2 - 4*ep^2*k1^2*k2^2)/((-3 + 2*ep)*K*(K^2 - k1^2)*
        (K^2 - k2^2)), (-2*(delta*ep*K^2 - 3*delta*ep^2*K^2 - 
         delta^2*ep^2*K^2 + 2*delta*ep^3*K^2 + 2*delta^2*ep^3*K^2 - 
         3*delta*ep*k1*k2 + 5*delta*ep^2*k1*k2 + 3*delta^2*ep^2*k1*k2 - 
         2*delta*ep^3*k1*k2 - 2*delta^2*ep^3*k1*k2))/
       ((-1 + ep)*K*(K^2 - k1^2)*(K^2 - k2^2)), 0, 0, 0, 0}, 
     {(K^3*k1 - ep*K^3*k1 + 2*delta*ep*K^3*k1 - 2*delta*ep^2*K^3*k1)/
       (delta*ep*(-3 + 2*ep)^2*(K^2 - k1^2)*(k1 - k2)), 0, 0, 
      (3*delta*ep*K*k1^2 - 2*delta*ep^2*K*k1^2 - 4*K*k1*k2 + 4*ep*K*k1*k2 - 
        2*delta*ep*K*k1*k2 + 4*delta*ep^2*K*k1*k2 + 3*delta*ep*K*k2^2 - 
        2*delta*ep^2*K*k2^2)/(delta*ep*(-3 + 2*ep)*(K^2 - k1^2)*(k1 - k2)), 
      (-2*K^3*k1 + 2*ep*K^3*k1 - 4*delta*ep*K^3*k1 + 4*delta*ep^2*K^3*k1 + 
        3*delta*ep*K*k1^3 - 5*delta*ep^2*K*k1^3 + 2*delta*ep^3*K*k1^3 - 
        6*delta*ep*K*k1^2*k2 + 10*delta*ep^2*K*k1^2*k2 - 
        4*delta*ep^3*K*k1^2*k2 + 6*K*k1*k2^2 - 10*ep*K*k1*k2^2 + 
        3*delta*ep*K*k1*k2^2 + 4*ep^2*K*k1*k2^2 - 5*delta*ep^2*K*k1*k2^2 + 
        2*delta*ep^3*K*k1*k2^2)/(delta*ep*(-3 + 2*ep)^2*(K^2 - k1^2)*
        (k1 - k2)), (-2*(K*k1 - 3*ep*K*k1 - delta*ep*K*k1 + 2*ep^2*K*k1 + 
         2*delta*ep^2*K*k1 - 3*K*k2 + 5*ep*K*k2 + 3*delta*ep*K*k2 - 
         2*ep^2*K*k2 - 2*delta*ep^2*K*k2))/((-3 + 2*ep)*(K^2 - k1^2)*
        (k1 - k2)), 0, 0, 0, 0}, 
     {(2*(-2*ep*K^5 + 2*ep^2*K^5 - 4*delta*ep^2*K^5 + 4*delta*ep^3*K^5 + 
         K^3*k1^2 + ep*K^3*k1^2 + 2*delta*ep*K^3*k1^2 - 2*ep^2*K^3*k1^2 + 
         2*delta*ep^2*K^3*k1^2 - 4*delta*ep^3*K^3*k1^2 - 2*K^3*k1*k2 + 
         2*ep*K^3*k1*k2 - 4*delta*ep*K^3*k1*k2 + 4*delta*ep^2*K^3*k1*k2 + 
         K^3*k2^2 + ep*K^3*k2^2 + 2*delta*ep*K^3*k2^2 - 2*ep^2*K^3*k2^2 + 
         2*delta*ep^2*K^3*k2^2 - 4*delta*ep^3*K^3*k2^2 - 2*ep*K*k1^2*k2^2 + 
         2*ep^2*K*k1^2*k2^2 - 4*delta*ep^2*K*k1^2*k2^2 + 
         4*delta*ep^3*K*k1^2*k2^2))/(ep*(-3 + 2*ep)*(K^2 - k1^2)*(k1 - k2)*
        (K^2 - k1*k2)*(K^2 - k2^2)), (K + 2*delta*ep*K)/(K^2 - k1*k2), 0, 
      (-2*(-6*ep*K^4*k1 + 4*ep^2*K^4*k1 + 6*ep*K^2*k1^3 - 
         3*delta*ep*K^2*k1^3 - 4*ep^2*K^2*k1^3 + 2*delta*ep^2*K^2*k1^3 - 
         2*ep*K^4*k2 + 4*ep^2*K^4*k2 + 8*delta*ep^2*K^4*k2 - 2*K^2*k1^2*k2 + 
         8*ep*K^2*k1^2*k2 + 11*delta*ep*K^2*k1^2*k2 - 8*ep^2*K^2*k1^2*k2 - 
         18*delta*ep^2*K^2*k1^2*k2 + 6*k1^4*k2 - 10*ep*k1^4*k2 - 
         3*delta*ep*k1^4*k2 + 4*ep^2*k1^4*k2 + 2*delta*ep^2*k1^4*k2 + 
         4*K^2*k1*k2^2 - 6*ep*K^2*k1*k2^2 - 13*delta*ep*K^2*k1*k2^2 + 
         4*ep^2*K^2*k1*k2^2 + 14*delta*ep^2*K^2*k1*k2^2 - 12*k1^3*k2^2 + 
         14*ep*k1^3*k2^2 + 3*delta*ep*k1^3*k2^2 - 4*ep^2*k1^3*k2^2 - 
         2*delta*ep^2*k1^3*k2^2 - 2*K^2*k2^3 + 8*ep*K^2*k2^3 + 
         5*delta*ep*K^2*k2^3 - 8*ep^2*K^2*k2^3 - 14*delta*ep^2*K^2*k2^3 + 
         6*k1^2*k2^3 - 12*ep*k1^2*k2^3 + 3*delta*ep*k1^2*k2^3 + 
         8*ep^2*k1^2*k2^3 + 6*delta*ep^2*k1^2*k2^3 - 3*delta*ep*k1*k2^4 + 
         2*delta*ep^2*k1*k2^4))/(ep*K*(K^2 - k1^2)*(k1 - k2)*(K^2 - k1*k2)*
        (K^2 - k2^2)), (-2*(-4*ep*K^6 + 4*ep^2*K^6 - 8*delta*ep^2*K^6 + 
         8*delta*ep^3*K^6 - K^4*k1^2 + 16*ep*K^4*k1^2 + 4*delta*ep*K^4*k1^2 - 
         24*ep^2*K^4*k1^2 + delta*ep^2*K^4*k1^2 + 8*ep^3*K^4*k1^2 - 
         6*delta*ep^3*K^4*k1^2 + 3*K^2*k1^4 - 14*ep*K^2*k1^4 - 
         3*delta*ep*K^2*k1^4 + 20*ep^2*K^2*k1^4 + 8*delta*ep^2*K^2*k1^4 - 
         8*ep^3*K^2*k1^4 - 4*delta*ep^3*K^2*k1^4 + 2*K^4*k1*k2 - 
         12*ep*K^4*k1*k2 - 8*delta*ep*K^4*k1*k2 + 20*ep^2*K^4*k1*k2 + 
         14*delta*ep^2*K^4*k1*k2 - 8*ep^3*K^4*k1*k2 - 4*delta*ep^3*K^4*k1*
          k2 - 6*K^2*k1^3*k2 + 16*ep*K^2*k1^3*k2 + 12*delta*ep*K^2*k1^3*k2 - 
         20*ep^2*K^2*k1^3*k2 - 26*delta*ep^2*K^2*k1^3*k2 + 
         8*ep^3*K^2*k1^3*k2 + 12*delta*ep^3*K^2*k1^3*k2 - K^4*k2^2 + 
         16*ep*K^4*k2^2 + 4*delta*ep*K^4*k2^2 - 24*ep^2*K^4*k2^2 + 
         delta*ep^2*K^4*k2^2 + 8*ep^3*K^4*k2^2 - 6*delta*ep^3*K^4*k2^2 + 
         6*K^2*k1^2*k2^2 - 32*ep*K^2*k1^2*k2^2 - 18*delta*ep*K^2*k1^2*k2^2 + 
         44*ep^2*K^2*k1^2*k2^2 + 28*delta*ep^2*K^2*k1^2*k2^2 - 
         16*ep^3*K^2*k1^2*k2^2 - 8*delta*ep^3*K^2*k1^2*k2^2 - 9*k1^4*k2^2 + 
         24*ep*k1^4*k2^2 - 24*ep^2*k1^4*k2^2 - 3*delta*ep^2*k1^4*k2^2 + 
         8*ep^3*k1^4*k2^2 + 2*delta*ep^3*k1^4*k2^2 - 6*K^2*k1*k2^3 + 
         16*ep*K^2*k1*k2^3 + 12*delta*ep*K^2*k1*k2^3 - 20*ep^2*K^2*k1*k2^3 - 
         26*delta*ep^2*K^2*k1*k2^3 + 8*ep^3*K^2*k1*k2^3 + 
         12*delta*ep^3*K^2*k1*k2^3 + 18*k1^3*k2^3 - 36*ep*k1^3*k2^3 + 
         28*ep^2*k1^3*k2^3 + 6*delta*ep^2*k1^3*k2^3 - 8*ep^3*k1^3*k2^3 - 
         4*delta*ep^3*k1^3*k2^3 + 3*K^2*k2^4 - 14*ep*K^2*k2^4 - 
         3*delta*ep*K^2*k2^4 + 20*ep^2*K^2*k2^4 + 8*delta*ep^2*K^2*k2^4 - 
         8*ep^3*K^2*k2^4 - 4*delta*ep^3*K^2*k2^4 - 9*k1^2*k2^4 + 
         24*ep*k1^2*k2^4 - 24*ep^2*k1^2*k2^4 - 3*delta*ep^2*k1^2*k2^4 + 
         8*ep^3*k1^2*k2^4 + 2*delta*ep^3*k1^2*k2^4))/(ep*(-3 + 2*ep)*K*
        (K^2 - k1^2)*(k1 - k2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (4*(-4*delta*ep*K^4 + 4*delta*ep^2*K^4 + 4*delta^2*ep^2*K^4 - 
         delta*K^2*k1^2 + 7*delta*ep*K^2*k1^2 + delta^2*ep*K^2*k1^2 - 
         6*delta*ep^2*K^2*k1^2 - 6*delta^2*ep^2*K^2*k1^2 + 
         2*delta*K^2*k1*k2 - 6*delta*ep*K^2*k1*k2 - 2*delta^2*ep*K^2*k1*k2 + 
         4*delta*ep^2*K^2*k1*k2 + 4*delta^2*ep^2*K^2*k1*k2 + 
         3*delta*k1^3*k2 - 5*delta*ep*k1^3*k2 - 3*delta^2*ep*k1^3*k2 + 
         2*delta*ep^2*k1^3*k2 + 2*delta^2*ep^2*k1^3*k2 - delta*K^2*k2^2 + 
         7*delta*ep*K^2*k2^2 + delta^2*ep*K^2*k2^2 - 6*delta*ep^2*K^2*k2^2 - 
         6*delta^2*ep^2*K^2*k2^2 - 6*delta*k1^2*k2^2 + 6*delta*ep*k1^2*k2^2 + 
         6*delta^2*ep*k1^2*k2^2 + 3*delta*k1*k2^3 - 5*delta*ep*k1*k2^3 - 
         3*delta^2*ep*k1*k2^3 + 2*delta*ep^2*k1*k2^3 + 2*delta^2*ep^2*k1*
          k2^3))/(K*(K^2 - k1^2)*(k1 - k2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (-K^2 - 2*ep*K^2 - 2*delta*ep*K^2 + k1*k2 - 2*ep*k1*k2)/
       (K*(K^2 - k1*k2)), (K*k1 - K*k2)/(K^2 - k1*k2), 
      (K*k1 + delta*ep*K*k1 - K*k2 - delta*ep*K*k2)/(K^2 - k1*k2), 0}, 
     {(-2*(3*K^3 - 9*ep*K^3 + 5*delta*ep*K^3 - 2*ep^2*K^3 - 
         19*delta*ep^2*K^3 - 2*delta^2*ep^2*K^3 + 8*ep^3*K^3 - 
         2*delta*ep^3*K^3 - 2*delta^2*ep^3*K^3 + 16*delta*ep^4*K^3 + 
         4*delta^2*ep^4*K^3 - 5*K*k1*k2 + 3*ep*K*k1*k2 - 
         11*delta*ep*K*k1*k2 + 2*ep^2*K*k1*k2 + 5*delta*ep^2*K*k1*k2 - 
         2*delta^2*ep^2*K*k1*k2 + 6*delta*ep^3*K*k1*k2 - 
         2*delta^2*ep^3*K*k1*k2 + 4*delta^2*ep^4*K*k1*k2))/
       (ep*(-3 + 2*ep)*(K^2 - k1^2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (-4*ep*K^3*k1 - delta*ep*K^3*k1 - 8*delta*ep^2*K^3*k1 - 
        2*delta^2*ep^2*K^3*k1 + 4*ep*K^3*k2 + delta*ep*K^3*k2 + 
        8*delta*ep^2*K^3*k2 + 2*delta^2*ep^2*K^3*k2 - 2*K*k1^2*k2 - 
        5*delta*ep*K*k1^2*k2 - 2*delta^2*ep^2*K*k1^2*k2 + 2*K*k1*k2^2 + 
        5*delta*ep*K*k1*k2^2 + 2*delta^2*ep^2*K*k1*k2^2)/
       ((K^2 - k1^2)*(K^2 - k1*k2)*(K^2 - k2^2)), 0, 
      (-4*(3*delta*ep*K^4*k1 + 12*ep^2*K^4*k1 - 8*delta*ep^2*K^4*k1 - 
         3*delta^2*ep^2*K^4*k1 - 8*ep^3*K^4*k1 + 4*delta*ep^3*K^4*k1 + 
         2*delta^2*ep^3*K^4*k1 - 4*ep*K^4*k2 - delta*ep*K^4*k2 + 
         16*ep^2*K^4*k2 + 14*delta*ep^2*K^4*k2 + delta^2*ep^2*K^4*k2 - 
         16*ep^3*K^4*k2 - 32*delta*ep^3*K^4*k2 - 6*delta^2*ep^3*K^4*k2 + 
         30*ep*K^2*k1^2*k2 - 44*ep^2*K^2*k1^2*k2 - 12*delta*ep^2*K^2*k1^2*
          k2 - 3*delta^2*ep^2*K^2*k1^2*k2 + 16*ep^3*K^2*k1^2*k2 + 
         8*delta*ep^3*K^2*k1^2*k2 + 2*delta^2*ep^3*K^2*k1^2*k2 - 
         2*K^2*k1*k2^2 + 8*ep*K^2*k1*k2^2 + 4*delta*ep*K^2*k1*k2^2 - 
         8*ep^2*K^2*k1*k2^2 - 22*delta*ep^2*K^2*k1*k2^2 + 
         delta^2*ep^2*K^2*k1*k2^2 + 4*delta*ep^3*K^2*k1*k2^2 - 
         6*delta^2*ep^3*K^2*k1*k2^2 + 6*k1^3*k2^2 - 22*ep*k1^3*k2^2 - 
         3*delta*ep*k1^3*k2^2 + 24*ep^2*k1^3*k2^2 + 8*delta*ep^2*k1^3*k2^2 - 
         8*ep^3*k1^3*k2^2 - 4*delta*ep^3*k1^3*k2^2 - 3*delta*ep*k1^2*k2^3 + 
         8*delta*ep^2*k1^2*k2^3 - 4*delta*ep^3*k1^2*k2^3))/
       (ep*K^3*(K^2 - k1^2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (2*(10*ep*K^6 + 4*delta*ep*K^6 - 44*ep^2*K^6 - 10*delta*ep^2*K^6 - 
         4*delta^2*ep^2*K^6 + 32*ep^3*K^6 - 44*delta*ep^3*K^6 - 
         4*delta^2*ep^3*K^6 + 48*delta*ep^4*K^6 + 8*delta^2*ep^4*K^6 - 
         12*ep*K^4*k1^2 - 3*delta*ep*K^4*k1^2 + 56*ep^2*K^4*k1^2 + 
         26*delta*ep^2*K^4*k1^2 + 3*delta^2*ep^2*K^4*k1^2 - 
         80*ep^3*K^4*k1^2 - 52*delta*ep^3*K^4*k1^2 - 8*delta^2*ep^3*K^4*
          k1^2 + 32*ep^4*K^4*k1^2 + 24*delta*ep^4*K^4*k1^2 + 
         4*delta^2*ep^4*K^4*k1^2 + 2*K^4*k1*k2 - 38*ep*K^4*k1*k2 + 
         2*delta*ep*K^4*k1*k2 + 64*ep^2*K^4*k1*k2 - 96*delta*ep^2*K^4*k1*k2 - 
         10*delta^2*ep^2*K^4*k1*k2 + 180*delta*ep^3*K^4*k1*k2 + 
         12*delta^2*ep^3*K^4*k1*k2 - 16*ep^4*K^4*k1*k2 - 
         72*delta*ep^4*K^4*k1*k2 - 6*K^2*k1^3*k2 + 28*ep*K^2*k1^3*k2 + 
         3*delta*ep*K^2*k1^3*k2 - 40*ep^2*K^2*k1^3*k2 - 2*delta*ep^2*K^2*k1^3*
          k2 + 3*delta^2*ep^2*K^2*k1^3*k2 + 16*ep^3*K^2*k1^3*k2 - 
         12*delta*ep^3*K^2*k1^3*k2 - 8*delta^2*ep^3*K^2*k1^3*k2 + 
         8*delta*ep^4*K^2*k1^3*k2 + 4*delta^2*ep^4*K^2*k1^3*k2 - 
         12*ep*K^4*k2^2 - 3*delta*ep*K^4*k2^2 + 56*ep^2*K^4*k2^2 + 
         26*delta*ep^2*K^4*k2^2 + 3*delta^2*ep^2*K^4*k2^2 - 
         80*ep^3*K^4*k2^2 - 52*delta*ep^3*K^4*k2^2 - 8*delta^2*ep^3*K^4*
          k2^2 + 32*ep^4*K^4*k2^2 + 24*delta*ep^4*K^4*k2^2 + 
         4*delta^2*ep^4*K^4*k2^2 + 90*ep*K^2*k1^2*k2^2 - 
         6*delta*ep*K^2*k1^2*k2^2 - 192*ep^2*K^2*k1^2*k2^2 + 
         34*delta*ep^2*K^2*k1^2*k2^2 - 6*delta^2*ep^2*K^2*k1^2*k2^2 + 
         136*ep^3*K^2*k1^2*k2^2 - 32*delta*ep^3*K^2*k1^2*k2^2 + 
         16*delta^2*ep^3*K^2*k1^2*k2^2 - 32*ep^4*K^2*k1^2*k2^2 + 
         8*delta*ep^4*K^2*k1^2*k2^2 - 8*delta^2*ep^4*K^2*k1^2*k2^2 - 
         6*K^2*k1*k2^3 + 28*ep*K^2*k1*k2^3 + 3*delta*ep*K^2*k1*k2^3 - 
         40*ep^2*K^2*k1*k2^3 - 2*delta*ep^2*K^2*k1*k2^3 + 
         3*delta^2*ep^2*K^2*k1*k2^3 + 16*ep^3*K^2*k1*k2^3 - 
         12*delta*ep^3*K^2*k1*k2^3 - 8*delta^2*ep^3*K^2*k1*k2^3 + 
         8*delta*ep^4*K^2*k1*k2^3 + 4*delta^2*ep^4*K^2*k1*k2^3 + 
         18*k1^3*k2^3 - 78*ep*k1^3*k2^3 + 116*ep^2*k1^3*k2^3 - 
         72*ep^3*k1^3*k2^3 + 16*ep^4*k1^3*k2^3))/(ep*(-3 + 2*ep)*K^3*
        (K^2 - k1^2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (-8*(2*delta*ep*K^4 - delta^2*ep*K^4 - 14*delta*ep^2*K^4 - 
         3*delta^2*ep^2*K^4 + delta^3*ep^2*K^4 + 12*delta*ep^3*K^4 + 
         14*delta^2*ep^3*K^4 + 2*delta^3*ep^3*K^4 + delta*K^2*k1*k2 - 
         19*delta*ep*K^2*k1*k2 - 2*delta^2*ep*K^2*k1*k2 + 
         26*delta*ep^2*K^2*k1*k2 + 17*delta^2*ep^2*K^2*k1*k2 + 
         delta^3*ep^2*K^2*k1*k2 - 8*delta*ep^3*K^2*k1*k2 - 
         6*delta^2*ep^3*K^2*k1*k2 + 2*delta^3*ep^3*K^2*k1*k2 - 
         3*delta*k1^2*k2^2 + 11*delta*ep*k1^2*k2^2 + 3*delta^2*ep*k1^2*k2^2 - 
         12*delta*ep^2*k1^2*k2^2 - 8*delta^2*ep^2*k1^2*k2^2 + 
         4*delta*ep^3*k1^2*k2^2 + 4*delta^2*ep^3*k1^2*k2^2))/
       (K^3*(K^2 - k1^2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (2*(2*ep*K^3*k1 + delta*ep*K^3*k1 + 2*delta*ep^2*K^3*k1 + 
         delta^2*ep^2*K^3*k1 - 2*ep*K^3*k2 - delta*ep*K^3*k2 - 
         2*delta*ep^2*K^3*k2 - delta^2*ep^2*K^3*k2 + 2*ep*K*k1^2*k2 + 
         delta*ep*K*k1^2*k2 + 8*ep^2*K*k1^2*k2 + 6*delta*ep^2*K*k1^2*k2 + 
         delta^2*ep^2*K*k1^2*k2 - 2*ep*K*k1*k2^2 - delta*ep*K*k1*k2^2 - 
         8*ep^2*K*k1*k2^2 - 6*delta*ep^2*K*k1*k2^2 - delta^2*ep^2*K*k1*k2^2))/
       ((K^2 - k1^2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (-3*K^6 - 2*ep*K^6 - 2*delta*ep*K^6 + K^4*k1^2 - 2*ep*K^4*k1^2 + 
        5*K^4*k1*k2 + 6*ep*K^4*k1*k2 + 4*delta*ep*K^4*k1*k2 - 3*K^2*k1^3*k2 - 
        2*ep*K^2*k1^3*k2 - 2*delta*ep*K^2*k1^3*k2 + K^4*k2^2 - 
        2*ep*K^4*k2^2 + K^2*k1^2*k2^2 + 6*ep*K^2*k1^2*k2^2 + 
        2*delta*ep*K^2*k1^2*k2^2 - 3*K^2*k1*k2^3 - 2*ep*K^2*k1*k2^3 - 
        2*delta*ep*K^2*k1*k2^3 + k1^3*k2^3 - 2*ep*k1^3*k2^3)/
       (K*(K^2 - k1^2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (-2*K^5 - 2*delta*ep*K^5 - 4*ep*K^3*k1^2 - delta*ep*K^3*k1^2 - 
        4*delta*ep^2*K^3*k1^2 - delta^2*ep^2*K^3*k1^2 + 4*K^3*k1*k2 + 
        8*ep*K^3*k1*k2 + 6*delta*ep*K^3*k1*k2 + 8*delta*ep^2*K^3*k1*k2 + 
        2*delta^2*ep^2*K^3*k1*k2 - 2*K*k1^3*k2 - 3*delta*ep*K*k1^3*k2 - 
        delta^2*ep^2*K*k1^3*k2 - 4*ep*K^3*k2^2 - delta*ep*K^3*k2^2 - 
        4*delta*ep^2*K^3*k2^2 - delta^2*ep^2*K^3*k2^2 + 2*K*k1^2*k2^2 + 
        4*delta*ep*K*k1^2*k2^2 + 2*delta^2*ep^2*K*k1^2*k2^2 - 2*K*k1*k2^3 - 
        3*delta*ep*K*k1*k2^3 - delta^2*ep^2*K*k1*k2^3)/
       ((K^2 - k1^2)*(K^2 - k1*k2)*(K^2 - k2^2)), 0}, 
     {(-2*(-K + 2*ep*K - 2*delta*ep*K + 4*delta*ep^2*K))/
       (ep*(-3 + 2*ep)*(K^2 - k1^2)*(K^2 - k2^2)), 0, 0, 
      (-2*(3*delta*ep*K^2*k1 - 8*delta*ep^2*K^2*k1 + 4*delta*ep^3*K^2*k1 + 
         2*K^2*k2 - 10*ep*K^2*k2 - 5*delta*ep*K^2*k2 + 16*ep^2*K^2*k2 + 
         16*delta*ep^2*K^2*k2 - 8*ep^3*K^2*k2 - 12*delta*ep^3*K^2*k2 - 
         6*k1^2*k2 + 22*ep*k1^2*k2 + 3*delta*ep*k1^2*k2 - 24*ep^2*k1^2*k2 - 
         8*delta*ep^2*k1^2*k2 + 8*ep^3*k1^2*k2 + 4*delta*ep^3*k1^2*k2 + 
         3*delta*ep*k1*k2^2 - 8*delta*ep^2*k1*k2^2 + 4*delta*ep^3*k1*k2^2))/
       ((-1 + ep)*ep*K^3*(K^2 - k1^2)*(K^2 - k2^2)), 
      (-2*(-K^4 + 10*ep*K^4 + 4*delta*ep*K^4 - 20*ep^2*K^4 - 
         8*delta*ep^2*K^4 + 8*ep^3*K^4 + 3*K^2*k1^2 - 14*ep*K^2*k1^2 - 
         3*delta*ep*K^2*k1^2 + 20*ep^2*K^2*k1^2 + 8*delta*ep^2*K^2*k1^2 - 
         8*ep^3*K^2*k1^2 - 4*delta*ep^3*K^2*k1^2 + 6*delta*ep*K^2*k1*k2 - 
         16*delta*ep^2*K^2*k1*k2 + 8*delta*ep^3*K^2*k1*k2 + 3*K^2*k2^2 - 
         14*ep*K^2*k2^2 - 3*delta*ep*K^2*k2^2 + 20*ep^2*K^2*k2^2 + 
         8*delta*ep^2*K^2*k2^2 - 8*ep^3*K^2*k2^2 - 4*delta*ep^3*K^2*k2^2 - 
         9*k1^2*k2^2 + 30*ep*k1^2*k2^2 - 28*ep^2*k1^2*k2^2 + 
         8*ep^3*k1^2*k2^2))/(ep*(-3 + 2*ep)*K^3*(K^2 - k1^2)*(K^2 - k2^2)), 
      (-4*(-(delta*K^2) + 5*delta*ep*K^2 + delta^2*ep*K^2 - 
         8*delta*ep^2*K^2 - 4*delta^2*ep^2*K^2 + 4*delta*ep^3*K^2 + 
         4*delta^2*ep^3*K^2 + 3*delta*k1*k2 - 11*delta*ep*k1*k2 - 
         3*delta^2*ep*k1*k2 + 12*delta*ep^2*k1*k2 + 8*delta^2*ep^2*k1*k2 - 
         4*delta*ep^3*k1*k2 - 4*delta^2*ep^3*k1*k2))/
       ((-1 + ep)*K^3*(K^2 - k1^2)*(K^2 - k2^2)), 0, K^(-1), (-2*ep)/K, 0}, 
     {(4*(-3*ep*K^4 + 2*ep^2*K^4 - 6*delta*ep^2*K^4 + 4*delta*ep^3*K^4 + 
         K^2*k1^2 + ep*K^2*k1^2 + 2*delta*ep*K^2*k1^2 - 2*ep^2*K^2*k1^2 + 
         2*delta*ep^2*K^2*k1^2 - 4*delta*ep^3*K^2*k1^2 - 2*K^2*k1*k2 + 
         4*ep*K^2*k1*k2 - 4*delta*ep*K^2*k1*k2 + 8*delta*ep^2*K^2*k1*k2 + 
         K^2*k2^2 + ep*K^2*k2^2 + 2*delta*ep*K^2*k2^2 - 2*ep^2*K^2*k2^2 + 
         2*delta*ep^2*K^2*k2^2 - 4*delta*ep^3*K^2*k2^2 - 3*ep*k1^2*k2^2 + 
         2*ep^2*k1^2*k2^2 - 6*delta*ep^2*k1^2*k2^2 + 4*delta*ep^3*k1^2*k2^2))/
       (ep*(-3 + 2*ep)*K*(K^2 - k1^2)*(k1 - k2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (2*(1 + 2*delta*ep))/(K*(K^2 - k1*k2)), 0, 
      (-4*(12*ep*K^4*k1 - 20*ep^2*K^4*k1 - 6*delta*ep^2*K^4*k1 + 
         8*ep^3*K^4*k1 + 4*delta*ep^3*K^4*k1 - 12*ep*K^2*k1^3 + 
         3*delta*ep*K^2*k1^3 + 20*ep^2*K^2*k1^3 - 2*delta*ep^2*K^2*k1^3 - 
         8*ep^3*K^2*k1^3 - 6*delta*ep^2*K^4*k2 + 4*delta*ep^3*K^4*k2 + 
         2*K^2*k1^2*k2 - 10*ep*K^2*k1^2*k2 - 11*delta*ep*K^2*k1^2*k2 + 
         16*ep^2*K^2*k1^2*k2 + 38*delta*ep^2*K^2*k1^2*k2 - 
         8*ep^3*K^2*k1^2*k2 - 24*delta*ep^3*K^2*k1^2*k2 - 6*k1^4*k2 + 
         22*ep*k1^4*k2 + 3*delta*ep*k1^4*k2 - 24*ep^2*k1^4*k2 - 
         8*delta*ep^2*k1^4*k2 + 8*ep^3*k1^4*k2 + 4*delta*ep^3*k1^4*k2 - 
         4*K^2*k1*k2^2 + 8*ep*K^2*k1*k2^2 + 13*delta*ep*K^2*k1*k2^2 - 
         12*ep^2*K^2*k1*k2^2 - 34*delta*ep^2*K^2*k1*k2^2 + 
         8*ep^3*K^2*k1*k2^2 + 24*delta*ep^3*K^2*k1*k2^2 + 12*k1^3*k2^2 - 
         32*ep*k1^3*k2^2 - 3*delta*ep*k1^3*k2^2 + 28*ep^2*k1^3*k2^2 + 
         2*delta*ep^2*k1^3*k2^2 - 8*ep^3*k1^3*k2^2 + 2*K^2*k2^3 - 
         10*ep*K^2*k2^3 - 5*delta*ep*K^2*k2^3 + 16*ep^2*K^2*k2^3 + 
         22*delta*ep^2*K^2*k2^3 - 8*ep^3*K^2*k2^3 - 16*delta*ep^3*K^2*k2^3 - 
         6*k1^2*k2^3 + 22*ep*k1^2*k2^3 - 3*delta*ep*k1^2*k2^3 - 
         24*ep^2*k1^2*k2^3 + 2*delta*ep^2*k1^2*k2^3 + 8*ep^3*k1^2*k2^3 + 
         3*delta*ep*k1*k2^4 - 8*delta*ep^2*k1*k2^4 + 4*delta*ep^3*k1*k2^4))/
       ((-1 + ep)*ep*K^3*(K^2 - k1^2)*(k1 - k2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (-4*(-6*ep*K^6 + 4*ep^2*K^6 - 12*delta*ep^2*K^6 + 8*delta*ep^3*K^6 - 
         K^4*k1^2 + 16*ep*K^4*k1^2 + 4*delta*ep*K^4*k1^2 - 24*ep^2*K^4*k1^2 + 
         4*delta*ep^2*K^4*k1^2 + 8*ep^3*K^4*k1^2 - 8*delta*ep^3*K^4*k1^2 + 
         3*K^2*k1^4 - 14*ep*K^2*k1^4 - 3*delta*ep*K^2*k1^4 + 
         20*ep^2*K^2*k1^4 + 8*delta*ep^2*K^2*k1^4 - 8*ep^3*K^2*k1^4 - 
         4*delta*ep^3*K^2*k1^4 + 2*K^4*k1*k2 - 2*ep*K^4*k1*k2 - 
         8*delta*ep*K^4*k1*k2 + 16*ep^2*K^4*k1*k2 + 16*delta*ep^2*K^4*k1*k2 - 
         8*ep^3*K^4*k1*k2 - 6*K^2*k1^3*k2 + 10*ep*K^2*k1^3*k2 + 
         12*delta*ep*K^2*k1^3*k2 - 16*ep^2*K^2*k1^3*k2 - 
         32*delta*ep^2*K^2*k1^3*k2 + 8*ep^3*K^2*k1^3*k2 + 
         16*delta*ep^3*K^2*k1^3*k2 - K^4*k2^2 + 16*ep*K^4*k2^2 + 
         4*delta*ep*K^4*k2^2 - 24*ep^2*K^4*k2^2 + 4*delta*ep^2*K^4*k2^2 + 
         8*ep^3*K^4*k2^2 - 8*delta*ep^3*K^4*k2^2 + 6*K^2*k1^2*k2^2 - 
         34*ep*K^2*k1^2*k2^2 - 18*delta*ep*K^2*k1^2*k2^2 + 
         44*ep^2*K^2*k1^2*k2^2 + 36*delta*ep^2*K^2*k1^2*k2^2 - 
         16*ep^3*K^2*k1^2*k2^2 - 16*delta*ep^3*K^2*k1^2*k2^2 - 9*k1^4*k2^2 + 
         30*ep*k1^4*k2^2 - 28*ep^2*k1^4*k2^2 + 8*ep^3*k1^4*k2^2 - 
         6*K^2*k1*k2^3 + 10*ep*K^2*k1*k2^3 + 12*delta*ep*K^2*k1*k2^3 - 
         16*ep^2*K^2*k1*k2^3 - 32*delta*ep^2*K^2*k1*k2^3 + 
         8*ep^3*K^2*k1*k2^3 + 16*delta*ep^3*K^2*k1*k2^3 + 18*k1^3*k2^3 - 
         42*ep*k1^3*k2^3 + 32*ep^2*k1^3*k2^3 - 8*ep^3*k1^3*k2^3 + 
         3*K^2*k2^4 - 14*ep*K^2*k2^4 - 3*delta*ep*K^2*k2^4 + 
         20*ep^2*K^2*k2^4 + 8*delta*ep^2*K^2*k2^4 - 8*ep^3*K^2*k2^4 - 
         4*delta*ep^3*K^2*k2^4 - 9*k1^2*k2^4 + 30*ep*k1^2*k2^4 - 
         28*ep^2*k1^2*k2^4 + 8*ep^3*k1^2*k2^4))/(ep*(-3 + 2*ep)*K^3*
        (K^2 - k1^2)*(k1 - k2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (8*(6*delta*ep*K^4 - 10*delta*ep^2*K^4 - 6*delta^2*ep^2*K^4 + 
         4*delta*ep^3*K^4 + 4*delta^2*ep^3*K^4 + delta*K^2*k1^2 - 
         11*delta*ep*K^2*k1^2 - delta^2*ep*K^2*k1^2 + 18*delta*ep^2*K^2*
          k1^2 + 10*delta^2*ep^2*K^2*k1^2 - 8*delta*ep^3*K^2*k1^2 - 
         8*delta^2*ep^3*K^2*k1^2 - 2*delta*K^2*k1*k2 + 10*delta*ep*K^2*k1*
          k2 + 2*delta^2*ep*K^2*k1*k2 - 16*delta*ep^2*K^2*k1*k2 - 
         8*delta^2*ep^2*K^2*k1*k2 + 8*delta*ep^3*K^2*k1*k2 + 
         8*delta^2*ep^3*K^2*k1*k2 - 3*delta*k1^3*k2 + 11*delta*ep*k1^3*k2 + 
         3*delta^2*ep*k1^3*k2 - 12*delta*ep^2*k1^3*k2 - 8*delta^2*ep^2*k1^3*
          k2 + 4*delta*ep^3*k1^3*k2 + 4*delta^2*ep^3*k1^3*k2 + 
         delta*K^2*k2^2 - 11*delta*ep*K^2*k2^2 - delta^2*ep*K^2*k2^2 + 
         18*delta*ep^2*K^2*k2^2 + 10*delta^2*ep^2*K^2*k2^2 - 
         8*delta*ep^3*K^2*k2^2 - 8*delta^2*ep^3*K^2*k2^2 + 
         6*delta*k1^2*k2^2 - 16*delta*ep*k1^2*k2^2 - 6*delta^2*ep*k1^2*k2^2 + 
         14*delta*ep^2*k1^2*k2^2 + 10*delta^2*ep^2*k1^2*k2^2 - 
         4*delta*ep^3*k1^2*k2^2 - 4*delta^2*ep^3*k1^2*k2^2 - 
         3*delta*k1*k2^3 + 11*delta*ep*k1*k2^3 + 3*delta^2*ep*k1*k2^3 - 
         12*delta*ep^2*k1*k2^3 - 8*delta^2*ep^2*k1*k2^3 + 
         4*delta*ep^3*k1*k2^3 + 4*delta^2*ep^3*k1*k2^3))/
       ((-1 + ep)*K^3*(K^2 - k1^2)*(k1 - k2)*(K^2 - k1*k2)*(K^2 - k2^2)), 
      (-4*(2*ep + delta*ep))/(K*(K^2 - k1*k2)), (2*(k1 - k2))/
       (K*(K^2 - k1*k2)), (2*(k1 + delta*ep*k1 - k2 - delta*ep*k2))/
       (K*(K^2 - k1*k2)), (-1 - 2*ep)/K}}|>, 
 "CanonicalMatrices" -> 
  <|k1 -> {{(-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, (-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, (-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0}, 
     {(delta*ep*k1)/(2*(K^2 - k1^2)), 0, 0, (delta*ep*k1)/(K^2 - k1^2), 
      ((2*delta*ep + delta^2*ep)*K)/(2*(K^2 - k1^2)), 
      -1/2*(delta^2*ep*K)/(K^2 - k1^2), 0, 0, 0, 0}, 
     {(ep*K)/(K^2 - k1^2), 0, 0, (2*ep*K)/(K^2 - k1^2), 
      (-(delta*ep*K^2) + 2*ep*k1^2 + 2*delta*ep*k1^2 + 2*ep*k1*k2 + 
        delta*ep*k1*k2)/((K^2 - k1^2)*(k1 + k2)), 
      (-(delta*ep*K^2) - delta*ep*k1*k2)/((K^2 - k1^2)*(k1 + k2)), 0, 0, 0, 
      0}, {0, 0, 0, 0, -((delta*ep)/(k1 + k2)), -((delta*ep)/(k1 + k2)), 0, 
      0, 0, 0}, {0, (ep*K)/(2*(-K^2 + k1^2)), 0, 0, ((-2*ep + delta*ep)*K)/
       (2*(-K^2 + k1^2)), -1/2*(delta*ep*K)/(-K^2 + k1^2), 
      (-(delta*ep*K^2) + 4*ep*k1^2 + 2*delta*ep*k1^2 + 4*ep*k1*k2 + 
        delta*ep*k1*k2)/((K^2 - k1^2)*(k1 + k2)), 
      -((delta*ep*K^2 + delta*ep*k1*k2)/((-K^2 + k1^2)*(k1 + k2))), 
      (ep*K)/(K^2 - k1^2), 0}, {0, 0, 0, 0, 0, 0, (delta*ep)/(k1 + k2), 
      -((delta*ep)/(k1 + k2)), 0, 0}, {(delta*ep*K)/(2*(K^2 - k1^2)), 
      (delta*ep*k1)/(2*(-K^2 + k1^2)), 0, (delta*ep*K)/(K^2 - k1^2), 
      (-2*delta*ep*k1)/(-K^2 + k1^2), 0, ((4*delta*ep + delta^2*ep)*K)/
       (K^2 - k1^2), (delta^2*ep*K)/(K^2 - k1^2), (delta*ep*k1)/(K^2 - k1^2), 
      0}, {0, 0, (delta*ep)/(2*k1), 0, 0, 0, (2*delta*ep)/k1, 0, 0, 
      -((delta*ep)/k1)}}, k2 -> {{(-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 
      0, 0, 0}, {0, (-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, (-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0}, 
     {-1/2*(delta*ep*k2)/(K^2 - k2^2), 0, 0, (delta*ep*k2)/(K^2 - k2^2), 
      -1/2*(delta^2*ep*K)/(K^2 - k2^2), ((2*delta*ep + delta^2*ep)*K)/
       (2*(K^2 - k2^2)), 0, 0, 0, 0}, {0, 0, 0, 0, -((delta*ep)/(k1 + k2)), 
      -((delta*ep)/(k1 + k2)), 0, 0, 0, 0}, {-((ep*K)/(K^2 - k2^2)), 0, 0, 
      (2*ep*K)/(K^2 - k2^2), -((-(delta*ep*K^2) - delta*ep*k1*k2)/
        ((k1 + k2)*(-K^2 + k2^2))), 
      -((-(delta*ep*K^2) + 2*ep*k1*k2 + delta*ep*k1*k2 + 2*ep*k2^2 + 
         2*delta*ep*k2^2)/((k1 + k2)*(-K^2 + k2^2))), 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, -((delta*ep)/(k1 + k2)), (delta*ep)/(k1 + k2), 0, 0}, 
     {0, (ep*K)/(2*(-K^2 + k2^2)), 0, 0, -1/2*(delta*ep*K)/(-K^2 + k2^2), 
      ((-2*ep + delta*ep)*K)/(2*(-K^2 + k2^2)), 
      -((delta*ep*K^2 + delta*ep*k1*k2)/((k1 + k2)*(-K^2 + k2^2))), 
      -((-(delta*ep*K^2) + 4*ep*k1*k2 + delta*ep*k1*k2 + 4*ep*k2^2 + 
         2*delta*ep*k2^2)/((k1 + k2)*(-K^2 + k2^2))), -((ep*K)/(K^2 - k2^2)), 
      0}, {(delta*ep*K)/(2*(K^2 - k2^2)), -1/2*(delta*ep*k2)/(-K^2 + k2^2), 
      0, -((delta*ep*K)/(K^2 - k2^2)), 0, (2*delta*ep*k2)/(-K^2 + k2^2), 
      -((delta^2*ep*K)/(K^2 - k2^2)), -(((4*delta*ep + delta^2*ep)*K)/
        (K^2 - k2^2)), (delta*ep*k2)/(K^2 - k2^2), 0}, 
     {0, 0, -1/2*(delta*ep)/k2, 0, 0, 0, 0, (2*delta*ep)/k2, 0, 
      -((delta*ep)/k2)}}, K -> {{(-2*ep)/K, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, (-2*ep)/K, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, (-2*ep)/K, 0, 0, 0, 0, 0, 
      0, 0}, {-1/2*(delta*ep*K*(k1 - k2)*(k1 + k2))/((K^2 - k1^2)*
         (K^2 - k2^2)), 0, 0, -((ep*(2*K^4 + 2*delta*K^4 - 2*K^2*k1^2 - 
          delta*K^2*k1^2 - 2*K^2*k2^2 - delta*K^2*k2^2 + 2*k1^2*k2^2))/
        (K*(K^2 - k1^2)*(K^2 - k2^2))), 
      (-2*delta*ep*K^2*k1 - delta^2*ep*K^2*k1 + delta^2*ep*K^2*k2 - 
        delta^2*ep*k1^2*k2 + 2*delta*ep*k1*k2^2 + delta^2*ep*k1*k2^2)/
       (2*(K^2 - k1^2)*(K^2 - k2^2)), (delta^2*ep*K^2*k1 - 
        2*delta*ep*K^2*k2 - delta^2*ep*K^2*k2 + 2*delta*ep*k1^2*k2 + 
        delta^2*ep*k1^2*k2 - delta^2*ep*k1*k2^2)/(2*(K^2 - k1^2)*
        (K^2 - k2^2)), 0, 0, 0, 0}, {-((ep*k1)/(K^2 - k1^2)), 0, 0, 
      (-2*ep*k1)/(K^2 - k1^2), -(((2*ep + delta*ep)*K)/(K^2 - k1^2)), 
      (delta*ep*K)/(K^2 - k1^2), 0, 0, 0, 0}, {(ep*k2)/(K^2 - k2^2), 0, 0, 
      (-2*ep*k2)/(K^2 - k2^2), (delta*ep*K)/(K^2 - k2^2), 
      -(((2*ep + delta*ep)*K)/(K^2 - k2^2)), 0, 0, 0, 0}, 
     {0, -1/2*(ep*k1)/(-K^2 + k1^2), 0, 0, (2*ep*k1 - delta*ep*k1)/
       (2*(-K^2 + k1^2)), (delta*ep*k1)/(2*(-K^2 + k1^2)), 
      (-2*ep*K^2 - delta*ep*K^2 - 2*ep*k1^2)/(K*(K^2 - k1^2)), 
      -((delta*ep*K)/(K^2 - k1^2)), -((ep*k1)/(K^2 - k1^2)), 0}, 
     {0, -1/2*(ep*k2)/(-K^2 + k2^2), 0, 0, -1/2*(delta*ep*k2)/(K^2 - k2^2), 
      (2*ep*k2 - delta*ep*k2)/(2*(-K^2 + k2^2)), 
      -((delta*ep*K)/(K^2 - k2^2)), (-2*ep*K^2 - delta*ep*K^2 - 2*ep*k2^2)/
       (K*(K^2 - k2^2)), (ep*k2)/(K^2 - k2^2), 0}, 
     {-1/2*(ep*(delta*k1 + delta*k2)*(K^2 - k1*k2))/((K^2 - k1^2)*
         (K^2 - k2^2)), -1/2*(ep*K*(k1 + k2)*(delta*k1 - delta*k2))/
        ((-K^2 + k1^2)*(K^2 - k2^2)), 0, 
      -((ep*(delta*K^2*k1 - delta*K^2*k2 + delta*k1^2*k2 - delta*k1*k2^2))/
        ((K^2 - k1^2)*(K^2 - k2^2))), (-2*delta*ep*k1^2)/(K*(K^2 - k1^2)), 
      (2*delta*ep*k2^2)/(K*(K^2 - k2^2)), 
      (-4*delta*ep*K^2*k1 - delta^2*ep*K^2*k1 + delta^2*ep*K^2*k2 - 
        delta^2*ep*k1^2*k2 + 4*delta*ep*k1*k2^2 + delta^2*ep*k1*k2^2)/
       ((K^2 - k1^2)*(K^2 - k2^2)), (-(delta^2*ep*K^2*k1) + 
        4*delta*ep*K^2*k2 + delta^2*ep*K^2*k2 - 4*delta*ep*k1^2*k2 - 
        delta^2*ep*k1^2*k2 + delta^2*ep*k1*k2^2)/((K^2 - k1^2)*(K^2 - k2^2)), 
      -((ep*(2*K^4 + 2*delta*K^4 - 2*K^2*k1^2 - delta*K^2*k1^2 - 2*K^2*k2^2 - 
          delta*K^2*k2^2 + 2*k1^2*k2^2))/(K*(K^2 - k1^2)*(K^2 - k2^2))), 0}, 
     {0, 0, 0, 0, 0, 0, (-2*delta*ep)/K, (-2*delta*ep)/K, 0, (-2*ep)/K}}|>, 
 "DirectDerivatives" -> 
  <|k1 -> {(-2*(delta - 4*delta*ep + 4*delta*ep^2)*BDelta[0, 1, 1])/(ep*K), 
     -2*(-delta + 4*delta*ep)*BDelta[0, 1, 2], -2*delta*ep*K*BDelta[0, 2, 2], 
     ((delta*K^2*k1 - 10*delta*ep*K^2*k1 - 3*delta^2*ep*K^2*k1 + 
         20*delta*ep^2*K^2*k1 - 2*delta^2*ep^2*K^2*k1 - 4*delta^3*ep^2*K^2*
          k1 - 8*delta*ep^3*K^2*k1 + 20*delta^2*ep^3*K^2*k1 + 
         8*delta^3*ep^3*K^2*k1 - 8*delta^2*ep^4*K^2*k1 - 3*delta*k1^3 + 
         14*delta*ep*k1^3 - 3*delta^2*ep*k1^3 - 20*delta*ep^2*k1^3 + 
         14*delta^2*ep^2*k1^3 + 8*delta*ep^3*k1^3 - 20*delta^2*ep^3*k1^3 + 
         8*delta^2*ep^4*k1^3 + 3*delta^2*ep*K^2*k2 - 14*delta^2*ep^2*K^2*k2 + 
         20*delta^2*ep^3*K^2*k2 - 8*delta^2*ep^4*K^2*k2 - 
         3*delta^2*ep*k1^2*k2 + 14*delta^2*ep^2*k1^2*k2 - 
         20*delta^2*ep^3*k1^2*k2 + 8*delta^2*ep^4*k1^2*k2)*BDelta[0, 1, 1])/
       (ep*(-3 + 2*ep)*(1 + delta*ep)*K*(K^2 - k1^2)*(k1 - k2)) + 
      (4*(-(delta^2*K^2*k1) + 5*delta^2*ep*K^2*k1 - 8*delta^2*ep^2*K^2*k1 + 
         delta^3*ep^2*K^2*k1 + delta^4*ep^2*K^2*k1 + 4*delta^2*ep^3*K^2*k1 - 
         4*delta^3*ep^3*K^2*k1 - 4*delta^4*ep^3*K^2*k1 + 
         4*delta^3*ep^4*K^2*k1 + 4*delta^4*ep^4*K^2*k1 + 
         6*delta^2*ep*K^2*k2 + 3*delta^3*ep*K^2*k2 - 22*delta^2*ep^2*K^2*k2 - 
         17*delta^3*ep^2*K^2*k2 - 3*delta^4*ep^2*K^2*k2 + 
         24*delta^2*ep^3*K^2*k2 + 28*delta^3*ep^3*K^2*k2 + 
         8*delta^4*ep^3*K^2*k2 - 8*delta^2*ep^4*K^2*k2 - 
         12*delta^3*ep^4*K^2*k2 - 4*delta^4*ep^4*K^2*k2 + 3*delta^2*k1^2*k2 - 
         17*delta^2*ep*k1^2*k2 - 3*delta^3*ep*k1^2*k2 + 34*delta^2*ep^2*k1^2*
          k2 + 14*delta^3*ep^2*k1^2*k2 - 28*delta^2*ep^3*k1^2*k2 - 
         20*delta^3*ep^3*k1^2*k2 + 8*delta^2*ep^4*k1^2*k2 + 
         8*delta^3*ep^4*k1^2*k2)*BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*
        K^3*(K^2 - k1^2)*(k1 - k2)) + 
      (2*(3*delta^2*ep*K^2*k1^2 - 8*delta^2*ep^2*K^2*k1^2 + 
         3*delta^3*ep^2*K^2*k1^2 + 4*delta^2*ep^3*K^2*k1^2 - 
         8*delta^3*ep^3*K^2*k1^2 + 4*delta^3*ep^4*K^2*k1^2 + 
         2*delta*K^2*k1*k2 - 22*delta*ep*K^2*k1*k2 - 9*delta^2*ep*K^2*k1*k2 + 
         60*delta*ep^2*K^2*k1*k2 + 34*delta^2*ep^2*K^2*k1*k2 - 
         2*delta^3*ep^2*K^2*k1*k2 - 56*delta*ep^3*K^2*k1*k2 - 
         36*delta^2*ep^3*K^2*k1*k2 + 8*delta^3*ep^3*K^2*k1*k2 + 
         16*delta*ep^4*K^2*k1*k2 + 8*delta^2*ep^4*K^2*k1*k2 - 
         8*delta^3*ep^4*K^2*k1*k2 - 6*delta*k1^3*k2 + 34*delta*ep*k1^3*k2 + 
         3*delta^2*ep*k1^3*k2 - 68*delta*ep^2*k1^3*k2 - 14*delta^2*ep^2*k1^3*
          k2 + 56*delta*ep^3*k1^3*k2 + 20*delta^2*ep^3*k1^3*k2 - 
         16*delta*ep^4*k1^3*k2 - 8*delta^2*ep^4*k1^3*k2 + 
         6*delta^2*ep^2*K^2*k2^2 + 3*delta^3*ep^2*K^2*k2^2 - 
         16*delta^2*ep^3*K^2*k2^2 - 8*delta^3*ep^3*K^2*k2^2 + 
         8*delta^2*ep^4*K^2*k2^2 + 4*delta^3*ep^4*K^2*k2^2 + 
         3*delta^2*ep*k1^2*k2^2 - 14*delta^2*ep^2*k1^2*k2^2 + 
         20*delta^2*ep^3*k1^2*k2^2 - 8*delta^2*ep^4*k1^2*k2^2)*
        BTop[0, 0, 0, 0])/((-1 + ep)*ep*(1 + delta*ep)*K^3*(K^2 - k1^2)*
        (k1 - k2)) - (2*(delta*K^4*k1 - 10*delta*ep*K^4*k1 - 
         3*delta^2*ep*K^4*k1 + 20*delta*ep^2*K^4*k1 - 2*delta^2*ep^2*K^4*k1 - 
         4*delta^3*ep^2*K^4*k1 - 8*delta*ep^3*K^4*k1 + 20*delta^2*ep^3*K^4*
          k1 + 8*delta^3*ep^3*K^4*k1 - 8*delta^2*ep^4*K^4*k1 - 
         3*delta*K^2*k1^3 + 14*delta*ep*K^2*k1^3 - 20*delta*ep^2*K^2*k1^3 + 
         6*delta^2*ep^2*K^2*k1^3 + 3*delta^3*ep^2*K^2*k1^3 + 
         8*delta*ep^3*K^2*k1^3 - 16*delta^2*ep^3*K^2*k1^3 - 
         8*delta^3*ep^3*K^2*k1^3 + 8*delta^2*ep^4*K^2*k1^3 + 
         4*delta^3*ep^4*K^2*k1^3 + 3*delta^2*ep*K^4*k2 - 
         14*delta^2*ep^2*K^4*k2 + 20*delta^2*ep^3*K^4*k2 - 
         8*delta^2*ep^4*K^4*k2 - 9*delta^2*ep*K^2*k1^2*k2 + 
         30*delta^2*ep^2*K^2*k1^2*k2 - 6*delta^3*ep^2*K^2*k1^2*k2 - 
         28*delta^2*ep^3*K^2*k1^2*k2 + 16*delta^3*ep^3*K^2*k1^2*k2 + 
         8*delta^2*ep^4*K^2*k1^2*k2 - 8*delta^3*ep^4*K^2*k1^2*k2 - 
         3*delta*K^2*k1*k2^2 + 32*delta*ep*K^2*k1*k2^2 + 
         9*delta^2*ep*K^2*k1*k2^2 - 80*delta*ep^2*K^2*k1*k2^2 - 
         24*delta^2*ep^2*K^2*k1*k2^2 + 3*delta^3*ep^2*K^2*k1*k2^2 + 
         64*delta*ep^3*K^2*k1*k2^2 + 12*delta^2*ep^3*K^2*k1*k2^2 - 
         8*delta^3*ep^3*K^2*k1*k2^2 - 16*delta*ep^4*K^2*k1*k2^2 + 
         4*delta^3*ep^4*K^2*k1*k2^2 + 9*delta*k1^3*k2^2 - 
         48*delta*ep*k1^3*k2^2 + 88*delta*ep^2*k1^3*k2^2 - 
         64*delta*ep^3*k1^3*k2^2 + 16*delta*ep^4*k1^3*k2^2)*BTop[0, 0, 0, 1])/
       (ep*(-3 + 2*ep)*(1 + delta*ep)*K^3*(K^2 - k1^2)*(k1 - k2)), 
     (2*(K^2 - 4*ep*K^2 + 2*delta*ep*K^2 + 4*ep^2*K^2 - 8*delta*ep^2*K^2 + 
         8*delta*ep^3*K^2 - 3*k1^2 + 8*ep*k1^2 - 6*delta*ep*k1^2 - 
         4*ep^2*k1^2 + 16*delta*ep^2*k1^2 - 8*delta*ep^3*k1^2)*
        BDelta[0, 1, 1])/(ep*(-3 + 2*ep)*(K^2 - k1^2)*(k1 - k2)) + 
      (8*(-(delta*K^2) + 5*delta*ep*K^2 + delta^2*ep*K^2 - 8*delta*ep^2*K^2 - 
         4*delta^2*ep^2*K^2 + 4*delta*ep^3*K^2 + 4*delta^2*ep^3*K^2 + 
         3*delta*k1*k2 - 11*delta*ep*k1*k2 - 3*delta^2*ep*k1*k2 + 
         12*delta*ep^2*k1*k2 + 8*delta^2*ep^2*k1*k2 - 4*delta*ep^3*k1*k2 - 
         4*delta^2*ep^3*k1*k2)*BTop[0, -1, 0, 0])/((-1 + ep)*K^2*(K^2 - k1^2)*
        (k1 - k2)) - (4*(3*delta*ep*K^2*k1 - 8*delta*ep^2*K^2*k1 + 
         4*delta*ep^3*K^2*k1 + 2*K^2*k2 - 10*ep*K^2*k2 - 5*delta*ep*K^2*k2 + 
         16*ep^2*K^2*k2 + 16*delta*ep^2*K^2*k2 - 8*ep^3*K^2*k2 - 
         12*delta*ep^3*K^2*k2 - 6*k1^2*k2 + 22*ep*k1^2*k2 + 
         3*delta*ep*k1^2*k2 - 24*ep^2*k1^2*k2 - 8*delta*ep^2*k1^2*k2 + 
         8*ep^3*k1^2*k2 + 4*delta*ep^3*k1^2*k2 + 3*delta*ep*k1*k2^2 - 
         8*delta*ep^2*k1*k2^2 + 4*delta*ep^3*k1*k2^2)*BTop[0, 0, 0, 0])/
       ((-1 + ep)*ep*K^2*(-K^2 + k1^2)*(k1 - k2)) - 
      (4*(K^4 - 4*ep*K^4 + 2*delta*ep*K^4 + 4*ep^2*K^4 - 8*delta*ep^2*K^4 + 
         8*delta*ep^3*K^4 - 3*K^2*k1^2 + 8*ep*K^2*k1^2 - 
         3*delta*ep*K^2*k1^2 - 4*ep^2*K^2*k1^2 + 8*delta*ep^2*K^2*k1^2 - 
         4*delta*ep^3*K^2*k1^2 - 6*delta*ep*K^2*k1*k2 + 16*delta*ep^2*K^2*k1*
          k2 - 8*delta*ep^3*K^2*k1*k2 - 3*K^2*k2^2 + 14*ep*K^2*k2^2 + 
         3*delta*ep*K^2*k2^2 - 20*ep^2*K^2*k2^2 - 8*delta*ep^2*K^2*k2^2 + 
         8*ep^3*K^2*k2^2 + 4*delta*ep^3*K^2*k2^2 + 9*k1^2*k2^2 - 
         30*ep*k1^2*k2^2 + 28*ep^2*k1^2*k2^2 - 8*ep^3*k1^2*k2^2)*
        BTop[0, 0, 0, 1])/(ep*(-3 + 2*ep)*K^2*(K^2 - k1^2)*(k1 - k2)), 
     (2*(-delta + 2*delta*ep - 2*delta^2*ep + 4*delta^2*ep^2)*
        BDelta[0, 1, 1])/((1 + delta*ep)*(k1 - k2)) + 
      (8*(-3*delta^2*ep + 11*delta^2*ep^2 + 3*delta^3*ep^2 - 
         12*delta^2*ep^3 - 8*delta^3*ep^3 + 4*delta^2*ep^4 + 4*delta^3*ep^4)*
        BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*K^2*(k1 - k2)) - 
      (4*(-6*delta*k1 + 22*delta*ep*k1 + 3*delta^2*ep*k1 - 24*delta*ep^2*k1 - 
         8*delta^2*ep^2*k1 + 8*delta*ep^3*k1 + 4*delta^2*ep^3*k1 + 
         3*delta^2*ep*k2 - 8*delta^2*ep^2*k2 + 4*delta^2*ep^3*k2)*
        BTop[0, 0, 0, 0])/((-1 + ep)*(1 + delta*ep)*K^2*(k1 - k2)) - 
      (4*(-(delta*K^2) + 2*delta*ep*K^2 - 2*delta^2*ep*K^2 + 
         4*delta^2*ep^2*K^2 + 3*delta*k1*k2 - 8*delta*ep*k1*k2 + 
         4*delta*ep^2*k1*k2)*BTop[0, 0, 0, 1])/((1 + delta*ep)*K^2*
        (k1 - k2)), (2*(K^3*k1 - 2*ep*K^3*k1 + 2*delta*ep*K^3*k1 - 
         4*delta*ep^2*K^3*k1 - K^3*k2 - ep*K^3*k2 - 2*delta*ep*K^3*k2 + 
         2*ep^2*K^3*k2 - 2*delta*ep^2*K^3*k2 + 4*delta*ep^3*K^3*k2 + 
         3*ep*K*k1^2*k2 - 2*ep^2*K*k1^2*k2 + 6*delta*ep^2*K*k1^2*k2 - 
         4*delta*ep^3*K*k1^2*k2)*BDelta[0, 1, 1])/(ep*(-3 + 2*ep)*
        (K^2 - k1^2)*(k1 - k2)*(K^2 - k1*k2)) + 
      ((K*k2 + 2*delta*ep*K*k2)*BDelta[0, 1, 2])/(K^2 - k1*k2) - 
      (4*(-(delta*K^2*k1) + 5*delta*ep*K^2*k1 + delta^2*ep*K^2*k1 - 
         8*delta*ep^2*K^2*k1 - 4*delta^2*ep^2*K^2*k1 + 4*delta*ep^3*K^2*k1 + 
         4*delta^2*ep^3*K^2*k1 + delta*K^2*k2 - 11*delta*ep*K^2*k2 - 
         delta^2*ep*K^2*k2 + 18*delta*ep^2*K^2*k2 + 10*delta^2*ep^2*K^2*k2 - 
         8*delta*ep^3*K^2*k2 - 8*delta^2*ep^3*K^2*k2 + 3*delta*k1^2*k2 - 
         5*delta*ep*k1^2*k2 - 3*delta^2*ep*k1^2*k2 + 2*delta*ep^2*k1^2*k2 + 
         2*delta^2*ep^2*k1^2*k2 - 3*delta*k1*k2^2 + 11*delta*ep*k1*k2^2 + 
         3*delta^2*ep*k1*k2^2 - 12*delta*ep^2*k1*k2^2 - 
         8*delta^2*ep^2*k1*k2^2 + 4*delta*ep^3*k1*k2^2 + 
         4*delta^2*ep^3*k1*k2^2)*BTop[0, -1, 0, 0])/((-1 + ep)*K*(K^2 - k1^2)*
        (k1 - k2)*(K^2 - k1*k2)) - 
      (2*(3*delta*ep*K^2*k1^2 - 8*delta*ep^2*K^2*k1^2 + 
         4*delta*ep^3*K^2*k1^2 + 2*K^2*k1*k2 + 2*ep*K^2*k1*k2 - 
         8*delta*ep*K^2*k1*k2 - 4*ep^2*K^2*k1*k2 + 18*delta*ep^2*K^2*k1*k2 - 
         12*delta*ep^3*K^2*k1*k2 - 6*k1^3*k2 + 10*ep*k1^3*k2 + 
         3*delta*ep*k1^3*k2 - 4*ep^2*k1^3*k2 - 2*delta*ep^2*k1^3*k2 - 
         2*K^2*k2^2 + 10*ep*K^2*k2^2 + 5*delta*ep*K^2*k2^2 - 
         16*ep^2*K^2*k2^2 - 22*delta*ep^2*K^2*k2^2 + 8*ep^3*K^2*k2^2 + 
         16*delta*ep^3*K^2*k2^2 + 6*k1^2*k2^2 - 22*ep*k1^2*k2^2 + 
         24*ep^2*k1^2*k2^2 + 6*delta*ep^2*k1^2*k2^2 - 8*ep^3*k1^2*k2^2 - 
         4*delta*ep^3*k1^2*k2^2 - 3*delta*ep*k1*k2^3 + 8*delta*ep^2*k1*k2^3 - 
         4*delta*ep^3*k1*k2^3)*BTop[0, 0, 0, 0])/((-1 + ep)*ep*K*(K^2 - k1^2)*
        (k1 - k2)*(K^2 - k1*k2)) - 
      (2*(-(K^4*k1) + 10*ep*K^4*k1 + 4*delta*ep*K^4*k1 - 20*ep^2*K^4*k1 - 
         8*delta*ep^2*K^4*k1 + 8*ep^3*K^4*k1 + 3*K^2*k1^3 - 14*ep*K^2*k1^3 - 
         3*delta*ep*K^2*k1^3 + 20*ep^2*K^2*k1^3 + 8*delta*ep^2*K^2*k1^3 - 
         8*ep^3*K^2*k1^3 - 4*delta*ep^3*K^2*k1^3 + K^4*k2 - 16*ep*K^4*k2 - 
         4*delta*ep*K^4*k2 + 24*ep^2*K^4*k2 - 4*delta*ep^2*K^4*k2 - 
         8*ep^3*K^4*k2 + 8*delta*ep^3*K^4*k2 - 3*K^2*k1^2*k2 + 
         20*ep*K^2*k1^2*k2 + 9*delta*ep*K^2*k1^2*k2 - 24*ep^2*K^2*k1^2*k2 - 
         12*delta*ep^2*K^2*k1^2*k2 + 8*ep^3*K^2*k1^2*k2 + 
         4*delta*ep^3*K^2*k1^2*k2 + 3*K^2*k1*k2^2 + 4*ep*K^2*k1*k2^2 - 
         9*delta*ep*K^2*k1*k2^2 - 4*ep^2*K^2*k1*k2^2 + 24*delta*ep^2*K^2*k1*
          k2^2 - 12*delta*ep^3*K^2*k1*k2^2 - 9*k1^3*k2^2 + 12*ep*k1^3*k2^2 - 
         4*ep^2*k1^3*k2^2 - 3*K^2*k2^3 + 14*ep*K^2*k2^3 + 
         3*delta*ep*K^2*k2^3 - 20*ep^2*K^2*k2^3 - 8*delta*ep^2*K^2*k2^3 + 
         8*ep^3*K^2*k2^3 + 4*delta*ep^3*K^2*k2^3 + 9*k1^2*k2^3 - 
         30*ep*k1^2*k2^3 + 28*ep^2*k1^2*k2^3 - 8*ep^3*k1^2*k2^3)*
        BTop[0, 0, 0, 1])/(ep*(-3 + 2*ep)*K*(K^2 - k1^2)*(k1 - k2)*
        (K^2 - k1*k2)) - (2*(2*ep*K*k2 + delta*ep*K*k2)*BTop[0, 0, 0, 2])/
       (K^2 - k1*k2) + ((K^3 - K*k2^2)*BTop[0, 0, 0, 3])/(K^2 - k1*k2) + 
      ((K^3 + delta*ep*K^3 - K*k2^2 - delta*ep*K*k2^2)*BTop[0, 0, 1, 2])/
       (K^2 - k1*k2), -(delta*ep*K*BTop[0, 0, 1, 2]), 
     ((-(delta*K^2) + 4*delta*ep*K^2 + 8*delta*ep^2*K^2 + 
         10*delta^2*ep^2*K^2 + 4*delta^3*ep^2*K^2 - 8*delta*ep^3*K^2 + 
         12*delta^2*ep^3*K^2 + 4*delta^3*ep^3*K^2 - 16*delta^2*ep^4*K^2 - 
         8*delta^3*ep^4*K^2 + 3*delta*k1*k2 - 2*delta*ep*k1*k2 + 
         6*delta^2*ep*k1*k2 - 12*delta*ep^2*k1*k2 - 4*delta^2*ep^2*k1*k2 + 
         8*delta*ep^3*k1*k2 - 24*delta^2*ep^3*k1*k2 + 16*delta^2*ep^4*k1*k2)*
        BDelta[0, 1, 1])/(ep*(-3 + 2*ep)*(1 + delta*ep)*(k1 - k2)*
        (-K^2 + k1*k2)) + ((4*delta*ep*K^2 + 2*delta^2*ep*K^2 + delta*k1*k2 - 
         4*delta*ep*k1*k2)*BDelta[0, 1, 2])/(K^2 - k1*k2) + 
      (4*(-(delta^2*K^2) + 5*delta^2*ep*K^2 + 3*delta^3*ep*K^2 + 
         4*delta^2*ep^2*K^2 - 4*delta^3*ep^2*K^2 - 2*delta^4*ep^2*K^2 - 
         16*delta^2*ep^3*K^2 - 14*delta^3*ep^3*K^2 - 2*delta^4*ep^3*K^2 + 
         8*delta^2*ep^4*K^2 + 12*delta^3*ep^4*K^2 + 4*delta^4*ep^4*K^2 + 
         3*delta^2*k1*k2 - 5*delta^2*ep*k1*k2 - 3*delta^3*ep*k1*k2 - 
         10*delta^2*ep^2*k1*k2 + 2*delta^3*ep^2*k1*k2 + 20*delta^2*ep^3*k1*
          k2 + 12*delta^3*ep^3*k1*k2 - 8*delta^2*ep^4*k1*k2 - 
         8*delta^3*ep^4*k1*k2)*BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*
        K^2*(k1 - k2)*(K^2 - k1*k2)) + 
      (2*(-3*delta^2*ep*K^2*k1 - 24*delta*ep^2*K^2*k1 + 2*delta^2*ep^2*K^2*
          k1 + 6*delta^3*ep^2*K^2*k1 + 40*delta*ep^3*K^2*k1 + 
         12*delta^2*ep^3*K^2*k1 - 10*delta^3*ep^3*K^2*k1 - 
         16*delta*ep^4*K^2*k1 - 8*delta^2*ep^4*K^2*k1 + 4*delta^3*ep^4*K^2*
          k1 + 2*delta*K^2*k2 - 10*delta*ep*K^2*k2 - 3*delta^2*ep*K^2*k2 + 
         16*delta*ep^2*K^2*k2 + 6*delta^2*ep^2*K^2*k2 - 2*delta^3*ep^2*K^2*
          k2 - 8*delta*ep^3*K^2*k2 + 16*delta^2*ep^3*K^2*k2 + 
         14*delta^3*ep^3*K^2*k2 - 16*delta^2*ep^4*K^2*k2 - 
         12*delta^3*ep^4*K^2*k2 - 6*delta*k1^2*k2 + 10*delta*ep*k1^2*k2 + 
         3*delta^2*ep*k1^2*k2 + 20*delta*ep^2*k1^2*k2 - 2*delta^2*ep^2*k1^2*
          k2 - 40*delta*ep^3*k1^2*k2 - 12*delta^2*ep^3*k1^2*k2 + 
         16*delta*ep^4*k1^2*k2 + 8*delta^2*ep^4*k1^2*k2 + 
         3*delta^2*ep*k1*k2^2 - 2*delta^2*ep^2*k1*k2^2 - 
         12*delta^2*ep^3*k1*k2^2 + 8*delta^2*ep^4*k1*k2^2)*BTop[0, 0, 0, 0])/
       ((-1 + ep)*ep*(1 + delta*ep)*K^2*(k1 - k2)*(K^2 - k1*k2)) + 
      (2*(delta*K^4 - 4*delta*ep*K^4 - 8*delta*ep^2*K^4 - 
         10*delta^2*ep^2*K^4 - 4*delta^3*ep^2*K^4 + 8*delta*ep^3*K^4 - 
         12*delta^2*ep^3*K^4 - 4*delta^3*ep^3*K^4 + 16*delta^2*ep^4*K^4 + 
         8*delta^3*ep^4*K^4 - 3*delta*K^2*k1^2 + 14*delta*ep*K^2*k1^2 - 
         20*delta*ep^2*K^2*k1^2 + 6*delta^2*ep^2*K^2*k1^2 + 
         3*delta^3*ep^2*K^2*k1^2 + 8*delta*ep^3*K^2*k1^2 - 
         16*delta^2*ep^3*K^2*k1^2 - 8*delta^3*ep^3*K^2*k1^2 + 
         8*delta^2*ep^4*K^2*k1^2 + 4*delta^3*ep^4*K^2*k1^2 - 
         12*delta*ep*K^2*k1*k2 + 68*delta*ep^2*K^2*k1*k2 - 
         6*delta^2*ep^2*K^2*k1*k2 - 6*delta^3*ep^2*K^2*k1*k2 - 
         64*delta*ep^3*K^2*k1*k2 + 40*delta^2*ep^3*K^2*k1*k2 + 
         16*delta^3*ep^3*K^2*k1*k2 + 16*delta*ep^4*K^2*k1*k2 - 
         24*delta^2*ep^4*K^2*k1*k2 - 8*delta^3*ep^4*K^2*k1*k2 - 
         3*delta*K^2*k2^2 + 14*delta*ep*K^2*k2^2 - 20*delta*ep^2*K^2*k2^2 + 
         6*delta^2*ep^2*K^2*k2^2 + 3*delta^3*ep^2*K^2*k2^2 + 
         8*delta*ep^3*K^2*k2^2 - 16*delta^2*ep^3*K^2*k2^2 - 
         8*delta^3*ep^3*K^2*k2^2 + 8*delta^2*ep^4*K^2*k2^2 + 
         4*delta^3*ep^4*K^2*k2^2 + 9*delta*k1^2*k2^2 - 12*delta*ep*k1^2*
          k2^2 - 32*delta*ep^2*k1^2*k2^2 + 48*delta*ep^3*k1^2*k2^2 - 
         16*delta*ep^4*k1^2*k2^2)*BTop[0, 0, 0, 1])/(ep*(-3 + 2*ep)*
        (1 + delta*ep)*K^2*(k1 - k2)*(-K^2 + k1*k2)) - 
      (2*(2*delta*ep*K^2 + delta^2*ep*K^2)*BTop[0, 0, 0, 2])/(K^2 - k1*k2) + 
      ((delta*K^2*k1 - delta*k1*k2^2)*BTop[0, 0, 0, 3])/(K^2 - k1*k2) + 
      ((-(delta*K^2*k1) - delta^2*ep*K^2*k1 + 4*delta*ep*K^2*k2 + 
         delta^2*ep*K^2*k2 + delta*k1*k2^2 - 4*delta*ep*k1*k2^2)*
        BTop[0, 0, 1, 2])/(-K^2 + k1*k2), delta*ep*K*BDelta[0, 2, 2] - 
      2*delta*ep*K*BTop[0, 0, 1, 2] - delta*ep*K*k2*BTop[0, 0, 2, 2]}, 
   k2 -> {(-2*(delta - 4*delta*ep + 4*delta*ep^2)*BDelta[0, 1, 1])/(ep*K), 
     -2*(-delta + 4*delta*ep)*BDelta[0, 1, 2], -2*delta*ep*K*BDelta[0, 2, 2], 
     ((3*delta^2*ep*K^2*k1 - 14*delta^2*ep^2*K^2*k1 + 20*delta^2*ep^3*K^2*
          k1 - 8*delta^2*ep^4*K^2*k1 + delta*K^2*k2 - 10*delta*ep*K^2*k2 - 
         3*delta^2*ep*K^2*k2 + 20*delta*ep^2*K^2*k2 - 2*delta^2*ep^2*K^2*k2 - 
         4*delta^3*ep^2*K^2*k2 - 8*delta*ep^3*K^2*k2 + 20*delta^2*ep^3*K^2*
          k2 + 8*delta^3*ep^3*K^2*k2 - 8*delta^2*ep^4*K^2*k2 - 
         3*delta^2*ep*k1*k2^2 + 14*delta^2*ep^2*k1*k2^2 - 
         20*delta^2*ep^3*k1*k2^2 + 8*delta^2*ep^4*k1*k2^2 - 3*delta*k2^3 + 
         14*delta*ep*k2^3 - 3*delta^2*ep*k2^3 - 20*delta*ep^2*k2^3 + 
         14*delta^2*ep^2*k2^3 + 8*delta*ep^3*k2^3 - 20*delta^2*ep^3*k2^3 + 
         8*delta^2*ep^4*k2^3)*BDelta[0, 1, 1])/(ep*(-3 + 2*ep)*(1 + delta*ep)*
        K*(k1 - k2)*(K^2 - k2^2)) - 
      (4*(-6*delta^2*ep*K^2*k1 - 3*delta^3*ep*K^2*k1 + 22*delta^2*ep^2*K^2*
          k1 + 17*delta^3*ep^2*K^2*k1 + 3*delta^4*ep^2*K^2*k1 - 
         24*delta^2*ep^3*K^2*k1 - 28*delta^3*ep^3*K^2*k1 - 
         8*delta^4*ep^3*K^2*k1 + 8*delta^2*ep^4*K^2*k1 + 
         12*delta^3*ep^4*K^2*k1 + 4*delta^4*ep^4*K^2*k1 + delta^2*K^2*k2 - 
         5*delta^2*ep*K^2*k2 + 8*delta^2*ep^2*K^2*k2 - delta^3*ep^2*K^2*k2 - 
         delta^4*ep^2*K^2*k2 - 4*delta^2*ep^3*K^2*k2 + 4*delta^3*ep^3*K^2*
          k2 + 4*delta^4*ep^3*K^2*k2 - 4*delta^3*ep^4*K^2*k2 - 
         4*delta^4*ep^4*K^2*k2 - 3*delta^2*k1*k2^2 + 17*delta^2*ep*k1*k2^2 + 
         3*delta^3*ep*k1*k2^2 - 34*delta^2*ep^2*k1*k2^2 - 
         14*delta^3*ep^2*k1*k2^2 + 28*delta^2*ep^3*k1*k2^2 + 
         20*delta^3*ep^3*k1*k2^2 - 8*delta^2*ep^4*k1*k2^2 - 
         8*delta^3*ep^4*k1*k2^2)*BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*
        K^3*(k1 - k2)*(K^2 - k2^2)) + 
      (2*(-12*delta*ep*K^2*k1^2 - 6*delta^2*ep*K^2*k1^2 + 
         44*delta*ep^2*K^2*k1^2 + 28*delta^2*ep^2*K^2*k1^2 + 
         3*delta^3*ep^2*K^2*k1^2 - 48*delta*ep^3*K^2*k1^2 - 
         40*delta^2*ep^3*K^2*k1^2 - 8*delta^3*ep^3*K^2*k1^2 + 
         16*delta*ep^4*K^2*k1^2 + 16*delta^2*ep^4*K^2*k1^2 + 
         4*delta^3*ep^4*K^2*k1^2 + 3*delta^2*ep*K^2*k1*k2 - 
         2*delta^2*ep^2*K^2*k1*k2 + 6*delta^3*ep^2*K^2*k1*k2 - 
         12*delta^2*ep^3*K^2*k1*k2 - 16*delta^3*ep^3*K^2*k1*k2 + 
         8*delta^2*ep^4*K^2*k1*k2 + 8*delta^3*ep^4*K^2*k1*k2 + 
         2*delta*K^2*k2^2 - 10*delta*ep*K^2*k2^2 - 3*delta^2*ep*K^2*k2^2 + 
         16*delta*ep^2*K^2*k2^2 + 6*delta^2*ep^2*K^2*k2^2 - 
         5*delta^3*ep^2*K^2*k2^2 - 8*delta*ep^3*K^2*k2^2 + 
         4*delta^2*ep^3*K^2*k2^2 + 16*delta^3*ep^3*K^2*k2^2 - 
         8*delta^2*ep^4*K^2*k2^2 - 12*delta^3*ep^4*K^2*k2^2 - 
         6*delta*k1^2*k2^2 + 34*delta*ep*k1^2*k2^2 + 3*delta^2*ep*k1^2*k2^2 - 
         68*delta*ep^2*k1^2*k2^2 - 14*delta^2*ep^2*k1^2*k2^2 + 
         56*delta*ep^3*k1^2*k2^2 + 20*delta^2*ep^3*k1^2*k2^2 - 
         16*delta*ep^4*k1^2*k2^2 - 8*delta^2*ep^4*k1^2*k2^2 + 
         3*delta^2*ep*k1*k2^3 - 14*delta^2*ep^2*k1*k2^3 + 
         20*delta^2*ep^3*k1*k2^3 - 8*delta^2*ep^4*k1*k2^3)*BTop[0, 0, 0, 0])/
       ((-1 + ep)*ep*(1 + delta*ep)*K^3*(k1 - k2)*(K^2 - k2^2)) - 
      (2*(3*delta^2*ep*K^4*k1 - 14*delta^2*ep^2*K^4*k1 + 
         20*delta^2*ep^3*K^4*k1 - 8*delta^2*ep^4*K^4*k1 + delta*K^4*k2 - 
         10*delta*ep*K^4*k2 - 3*delta^2*ep*K^4*k2 + 20*delta*ep^2*K^4*k2 - 
         2*delta^2*ep^2*K^4*k2 - 4*delta^3*ep^2*K^4*k2 - 
         8*delta*ep^3*K^4*k2 + 20*delta^2*ep^3*K^4*k2 + 8*delta^3*ep^3*K^4*
          k2 - 8*delta^2*ep^4*K^4*k2 - 3*delta*K^2*k1^2*k2 + 
         32*delta*ep*K^2*k1^2*k2 + 9*delta^2*ep*K^2*k1^2*k2 - 
         80*delta*ep^2*K^2*k1^2*k2 - 24*delta^2*ep^2*K^2*k1^2*k2 + 
         3*delta^3*ep^2*K^2*k1^2*k2 + 64*delta*ep^3*K^2*k1^2*k2 + 
         12*delta^2*ep^3*K^2*k1^2*k2 - 8*delta^3*ep^3*K^2*k1^2*k2 - 
         16*delta*ep^4*K^2*k1^2*k2 + 4*delta^3*ep^4*K^2*k1^2*k2 - 
         9*delta^2*ep*K^2*k1*k2^2 + 30*delta^2*ep^2*K^2*k1*k2^2 - 
         6*delta^3*ep^2*K^2*k1*k2^2 - 28*delta^2*ep^3*K^2*k1*k2^2 + 
         16*delta^3*ep^3*K^2*k1*k2^2 + 8*delta^2*ep^4*K^2*k1*k2^2 - 
         8*delta^3*ep^4*K^2*k1*k2^2 - 3*delta*K^2*k2^3 + 
         14*delta*ep*K^2*k2^3 - 20*delta*ep^2*K^2*k2^3 + 
         6*delta^2*ep^2*K^2*k2^3 + 3*delta^3*ep^2*K^2*k2^3 + 
         8*delta*ep^3*K^2*k2^3 - 16*delta^2*ep^3*K^2*k2^3 - 
         8*delta^3*ep^3*K^2*k2^3 + 8*delta^2*ep^4*K^2*k2^3 + 
         4*delta^3*ep^4*K^2*k2^3 + 9*delta*k1^2*k2^3 - 48*delta*ep*k1^2*
          k2^3 + 88*delta*ep^2*k1^2*k2^3 - 64*delta*ep^3*k1^2*k2^3 + 
         16*delta*ep^4*k1^2*k2^3)*BTop[0, 0, 0, 1])/(ep*(-3 + 2*ep)*
        (1 + delta*ep)*K^3*(k1 - k2)*(K^2 - k2^2)), 
     (2*(-delta + 2*delta*ep - 2*delta^2*ep + 4*delta^2*ep^2)*
        BDelta[0, 1, 1])/((1 + delta*ep)*(k1 - k2)) + 
      (8*(-3*delta^2*ep + 11*delta^2*ep^2 + 3*delta^3*ep^2 - 
         12*delta^2*ep^3 - 8*delta^3*ep^3 + 4*delta^2*ep^4 + 4*delta^3*ep^4)*
        BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*K^2*(k1 - k2)) - 
      (4*(-6*delta*k1 + 22*delta*ep*k1 + 3*delta^2*ep*k1 - 24*delta*ep^2*k1 - 
         8*delta^2*ep^2*k1 + 8*delta*ep^3*k1 + 4*delta^2*ep^3*k1 + 
         3*delta^2*ep*k2 - 8*delta^2*ep^2*k2 + 4*delta^2*ep^3*k2)*
        BTop[0, 0, 0, 0])/((-1 + ep)*(1 + delta*ep)*K^2*(k1 - k2)) - 
      (4*(-(delta*K^2) + 2*delta*ep*K^2 - 2*delta^2*ep*K^2 + 
         4*delta^2*ep^2*K^2 + 3*delta*k1*k2 - 8*delta*ep*k1*k2 + 
         4*delta*ep^2*k1*k2)*BTop[0, 0, 0, 1])/((1 + delta*ep)*K^2*
        (k1 - k2)), (-2*(K^2 - 4*ep*K^2 + 2*delta*ep*K^2 + 4*ep^2*K^2 - 
         8*delta*ep^2*K^2 + 8*delta*ep^3*K^2 - 3*k2^2 + 8*ep*k2^2 - 
         6*delta*ep*k2^2 - 4*ep^2*k2^2 + 16*delta*ep^2*k2^2 - 
         8*delta*ep^3*k2^2)*BDelta[0, 1, 1])/(ep*(-3 + 2*ep)*(k1 - k2)*
        (-K^2 + k2^2)) + (8*(-(delta*K^2) + 5*delta*ep*K^2 + delta^2*ep*K^2 - 
         8*delta*ep^2*K^2 - 4*delta^2*ep^2*K^2 + 4*delta*ep^3*K^2 + 
         4*delta^2*ep^3*K^2 + 3*delta*k1*k2 - 11*delta*ep*k1*k2 - 
         3*delta^2*ep*k1*k2 + 12*delta*ep^2*k1*k2 + 8*delta^2*ep^2*k1*k2 - 
         4*delta*ep^3*k1*k2 - 4*delta^2*ep^3*k1*k2)*BTop[0, -1, 0, 0])/
       ((-1 + ep)*K^2*(k1 - k2)*(K^2 - k2^2)) + 
      (4*(3*delta*ep*K^2*k1 - 8*delta*ep^2*K^2*k1 + 4*delta*ep^3*K^2*k1 + 
         2*K^2*k2 - 10*ep*K^2*k2 - 5*delta*ep*K^2*k2 + 16*ep^2*K^2*k2 + 
         16*delta*ep^2*K^2*k2 - 8*ep^3*K^2*k2 - 12*delta*ep^3*K^2*k2 - 
         6*k1^2*k2 + 22*ep*k1^2*k2 + 3*delta*ep*k1^2*k2 - 24*ep^2*k1^2*k2 - 
         8*delta*ep^2*k1^2*k2 + 8*ep^3*k1^2*k2 + 4*delta*ep^3*k1^2*k2 + 
         3*delta*ep*k1*k2^2 - 8*delta*ep^2*k1*k2^2 + 4*delta*ep^3*k1*k2^2)*
        BTop[0, 0, 0, 0])/((-1 + ep)*ep*K^2*(k1 - k2)*(K^2 - k2^2)) - 
      (4*(K^4 - 4*ep*K^4 + 2*delta*ep*K^4 + 4*ep^2*K^4 - 8*delta*ep^2*K^4 + 
         8*delta*ep^3*K^4 - 3*K^2*k1^2 + 14*ep*K^2*k1^2 + 
         3*delta*ep*K^2*k1^2 - 20*ep^2*K^2*k1^2 - 8*delta*ep^2*K^2*k1^2 + 
         8*ep^3*K^2*k1^2 + 4*delta*ep^3*K^2*k1^2 - 6*delta*ep*K^2*k1*k2 + 
         16*delta*ep^2*K^2*k1*k2 - 8*delta*ep^3*K^2*k1*k2 - 3*K^2*k2^2 + 
         8*ep*K^2*k2^2 - 3*delta*ep*K^2*k2^2 - 4*ep^2*K^2*k2^2 + 
         8*delta*ep^2*K^2*k2^2 - 4*delta*ep^3*K^2*k2^2 + 9*k1^2*k2^2 - 
         30*ep*k1^2*k2^2 + 28*ep^2*k1^2*k2^2 - 8*ep^3*k1^2*k2^2)*
        BTop[0, 0, 0, 1])/(ep*(-3 + 2*ep)*K^2*(k1 - k2)*(K^2 - k2^2)), 
     delta*ep*K*BTop[0, 0, 1, 2], 
     (2*(-(K^3*k1) - ep*K^3*k1 - 2*delta*ep*K^3*k1 + 2*ep^2*K^3*k1 - 
         2*delta*ep^2*K^3*k1 + 4*delta*ep^3*K^3*k1 + K^3*k2 - 2*ep*K^3*k2 + 
         2*delta*ep*K^3*k2 - 4*delta*ep^2*K^3*k2 + 3*ep*K*k1*k2^2 - 
         2*ep^2*K*k1*k2^2 + 6*delta*ep^2*K*k1*k2^2 - 4*delta*ep^3*K*k1*k2^2)*
        BDelta[0, 1, 1])/(ep*(-3 + 2*ep)*(k1 - k2)*(-K^2 + k1*k2)*
        (-K^2 + k2^2)) + ((K*k1 + 2*delta*ep*K*k1)*BDelta[0, 1, 2])/
       (K^2 - k1*k2) + (4*(-(delta*K^2*k1) + 11*delta*ep*K^2*k1 + 
         delta^2*ep*K^2*k1 - 18*delta*ep^2*K^2*k1 - 10*delta^2*ep^2*K^2*k1 + 
         8*delta*ep^3*K^2*k1 + 8*delta^2*ep^3*K^2*k1 + delta*K^2*k2 - 
         5*delta*ep*K^2*k2 - delta^2*ep*K^2*k2 + 8*delta*ep^2*K^2*k2 + 
         4*delta^2*ep^2*K^2*k2 - 4*delta*ep^3*K^2*k2 - 4*delta^2*ep^3*K^2*
          k2 + 3*delta*k1^2*k2 - 11*delta*ep*k1^2*k2 - 3*delta^2*ep*k1^2*k2 + 
         12*delta*ep^2*k1^2*k2 + 8*delta^2*ep^2*k1^2*k2 - 
         4*delta*ep^3*k1^2*k2 - 4*delta^2*ep^3*k1^2*k2 - 3*delta*k1*k2^2 + 
         5*delta*ep*k1*k2^2 + 3*delta^2*ep*k1*k2^2 - 2*delta*ep^2*k1*k2^2 - 
         2*delta^2*ep^2*k1*k2^2)*BTop[0, -1, 0, 0])/((-1 + ep)*K*(k1 - k2)*
        (K^2 - k1*k2)*(K^2 - k2^2)) - 
      (2*(12*ep*K^2*k1^2 - 3*delta*ep*K^2*k1^2 - 20*ep^2*K^2*k1^2 + 
         2*delta*ep^2*K^2*k1^2 + 8*ep^3*K^2*k1^2 - 2*K^2*k1*k2 + 
         10*ep*K^2*k1*k2 + 8*delta*ep*K^2*k1*k2 - 16*ep^2*K^2*k1*k2 - 
         30*delta*ep^2*K^2*k1*k2 + 8*ep^3*K^2*k1*k2 + 20*delta*ep^3*K^2*k1*
          k2 + 6*k1^3*k2 - 22*ep*k1^3*k2 - 3*delta*ep*k1^3*k2 + 
         24*ep^2*k1^3*k2 + 8*delta*ep^2*k1^3*k2 - 8*ep^3*k1^3*k2 - 
         4*delta*ep^3*k1^3*k2 + 2*K^2*k2^2 - 10*ep*K^2*k2^2 - 
         5*delta*ep*K^2*k2^2 + 16*ep^2*K^2*k2^2 + 16*delta*ep^2*K^2*k2^2 - 
         8*ep^3*K^2*k2^2 - 12*delta*ep^3*K^2*k2^2 - 6*k1^2*k2^2 + 
         10*ep*k1^2*k2^2 - 4*ep^2*k1^2*k2^2 + 6*delta*ep^2*k1^2*k2^2 - 
         4*delta*ep^3*k1^2*k2^2 + 3*delta*ep*k1*k2^3 - 2*delta*ep^2*k1*k2^3)*
        BTop[0, 0, 0, 0])/((-1 + ep)*ep*K*(k1 - k2)*(K^2 - k1*k2)*
        (K^2 - k2^2)) - (2*(K^4*k1 - 16*ep*K^4*k1 - 4*delta*ep*K^4*k1 + 
         24*ep^2*K^4*k1 - 4*delta*ep^2*K^4*k1 - 8*ep^3*K^4*k1 + 
         8*delta*ep^3*K^4*k1 - 3*K^2*k1^3 + 14*ep*K^2*k1^3 + 
         3*delta*ep*K^2*k1^3 - 20*ep^2*K^2*k1^3 - 8*delta*ep^2*K^2*k1^3 + 
         8*ep^3*K^2*k1^3 + 4*delta*ep^3*K^2*k1^3 - K^4*k2 + 10*ep*K^4*k2 + 
         4*delta*ep*K^4*k2 - 20*ep^2*K^4*k2 - 8*delta*ep^2*K^4*k2 + 
         8*ep^3*K^4*k2 + 3*K^2*k1^2*k2 + 4*ep*K^2*k1^2*k2 - 
         9*delta*ep*K^2*k1^2*k2 - 4*ep^2*K^2*k1^2*k2 + 24*delta*ep^2*K^2*k1^2*
          k2 - 12*delta*ep^3*K^2*k1^2*k2 - 3*K^2*k1*k2^2 + 
         20*ep*K^2*k1*k2^2 + 9*delta*ep*K^2*k1*k2^2 - 24*ep^2*K^2*k1*k2^2 - 
         12*delta*ep^2*K^2*k1*k2^2 + 8*ep^3*K^2*k1*k2^2 + 
         4*delta*ep^3*K^2*k1*k2^2 + 9*k1^3*k2^2 - 30*ep*k1^3*k2^2 + 
         28*ep^2*k1^3*k2^2 - 8*ep^3*k1^3*k2^2 + 3*K^2*k2^3 - 14*ep*K^2*k2^3 - 
         3*delta*ep*K^2*k2^3 + 20*ep^2*K^2*k2^3 + 8*delta*ep^2*K^2*k2^3 - 
         8*ep^3*K^2*k2^3 - 4*delta*ep^3*K^2*k2^3 - 9*k1^2*k2^3 + 
         12*ep*k1^2*k2^3 - 4*ep^2*k1^2*k2^3)*BTop[0, 0, 0, 1])/
       (ep*(-3 + 2*ep)*K*(k1 - k2)*(K^2 - k1*k2)*(K^2 - k2^2)) - 
      (2*(2*ep*K*k1 + delta*ep*K*k1)*BTop[0, 0, 0, 2])/(K^2 - k1*k2) + 
      ((-K^3 + K*k1^2)*BTop[0, 0, 0, 3])/(K^2 - k1*k2) + 
      ((-K^3 - delta*ep*K^3 + K*k1^2 + delta*ep*K*k1^2)*BTop[0, 0, 1, 2])/
       (K^2 - k1*k2), ((delta*K^2 - 4*delta*ep*K^2 - 8*delta*ep^2*K^2 - 
         10*delta^2*ep^2*K^2 - 4*delta^3*ep^2*K^2 + 8*delta*ep^3*K^2 - 
         12*delta^2*ep^3*K^2 - 4*delta^3*ep^3*K^2 + 16*delta^2*ep^4*K^2 + 
         8*delta^3*ep^4*K^2 - 3*delta*k1*k2 + 2*delta*ep*k1*k2 - 
         6*delta^2*ep*k1*k2 + 12*delta*ep^2*k1*k2 + 4*delta^2*ep^2*k1*k2 - 
         8*delta*ep^3*k1*k2 + 24*delta^2*ep^3*k1*k2 - 16*delta^2*ep^4*k1*k2)*
        BDelta[0, 1, 1])/(ep*(-3 + 2*ep)*(1 + delta*ep)*(k1 - k2)*
        (-K^2 + k1*k2)) + ((-4*delta*ep*K^2 - 2*delta^2*ep*K^2 - 
         delta*k1*k2 + 4*delta*ep*k1*k2)*BDelta[0, 1, 2])/(K^2 - k1*k2) - 
      (4*(-(delta^2*K^2) + 5*delta^2*ep*K^2 + 3*delta^3*ep*K^2 + 
         4*delta^2*ep^2*K^2 - 4*delta^3*ep^2*K^2 - 2*delta^4*ep^2*K^2 - 
         16*delta^2*ep^3*K^2 - 14*delta^3*ep^3*K^2 - 2*delta^4*ep^3*K^2 + 
         8*delta^2*ep^4*K^2 + 12*delta^3*ep^4*K^2 + 4*delta^4*ep^4*K^2 + 
         3*delta^2*k1*k2 - 5*delta^2*ep*k1*k2 - 3*delta^3*ep*k1*k2 - 
         10*delta^2*ep^2*k1*k2 + 2*delta^3*ep^2*k1*k2 + 20*delta^2*ep^3*k1*
          k2 + 12*delta^3*ep^3*k1*k2 - 8*delta^2*ep^4*k1*k2 - 
         8*delta^3*ep^4*k1*k2)*BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*
        K^2*(k1 - k2)*(K^2 - k1*k2)) - 
      (2*(-3*delta^2*ep*K^2*k1 - 24*delta*ep^2*K^2*k1 + 2*delta^2*ep^2*K^2*
          k1 + 6*delta^3*ep^2*K^2*k1 + 40*delta*ep^3*K^2*k1 + 
         12*delta^2*ep^3*K^2*k1 - 10*delta^3*ep^3*K^2*k1 - 
         16*delta*ep^4*K^2*k1 - 8*delta^2*ep^4*K^2*k1 + 4*delta^3*ep^4*K^2*
          k1 + 2*delta*K^2*k2 - 10*delta*ep*K^2*k2 - 3*delta^2*ep*K^2*k2 + 
         16*delta*ep^2*K^2*k2 + 6*delta^2*ep^2*K^2*k2 - 2*delta^3*ep^2*K^2*
          k2 - 8*delta*ep^3*K^2*k2 + 16*delta^2*ep^3*K^2*k2 + 
         14*delta^3*ep^3*K^2*k2 - 16*delta^2*ep^4*K^2*k2 - 
         12*delta^3*ep^4*K^2*k2 - 6*delta*k1^2*k2 + 10*delta*ep*k1^2*k2 + 
         3*delta^2*ep*k1^2*k2 + 20*delta*ep^2*k1^2*k2 - 2*delta^2*ep^2*k1^2*
          k2 - 40*delta*ep^3*k1^2*k2 - 12*delta^2*ep^3*k1^2*k2 + 
         16*delta*ep^4*k1^2*k2 + 8*delta^2*ep^4*k1^2*k2 + 
         3*delta^2*ep*k1*k2^2 - 2*delta^2*ep^2*k1*k2^2 - 
         12*delta^2*ep^3*k1*k2^2 + 8*delta^2*ep^4*k1*k2^2)*BTop[0, 0, 0, 0])/
       ((-1 + ep)*ep*(1 + delta*ep)*K^2*(k1 - k2)*(K^2 - k1*k2)) - 
      (2*(delta*K^4 - 4*delta*ep*K^4 - 8*delta*ep^2*K^4 - 
         10*delta^2*ep^2*K^4 - 4*delta^3*ep^2*K^4 + 8*delta*ep^3*K^4 - 
         12*delta^2*ep^3*K^4 - 4*delta^3*ep^3*K^4 + 16*delta^2*ep^4*K^4 + 
         8*delta^3*ep^4*K^4 - 3*delta*K^2*k1^2 + 14*delta*ep*K^2*k1^2 - 
         20*delta*ep^2*K^2*k1^2 + 6*delta^2*ep^2*K^2*k1^2 + 
         3*delta^3*ep^2*K^2*k1^2 + 8*delta*ep^3*K^2*k1^2 - 
         16*delta^2*ep^3*K^2*k1^2 - 8*delta^3*ep^3*K^2*k1^2 + 
         8*delta^2*ep^4*K^2*k1^2 + 4*delta^3*ep^4*K^2*k1^2 - 
         12*delta*ep*K^2*k1*k2 + 68*delta*ep^2*K^2*k1*k2 - 
         6*delta^2*ep^2*K^2*k1*k2 - 6*delta^3*ep^2*K^2*k1*k2 - 
         64*delta*ep^3*K^2*k1*k2 + 40*delta^2*ep^3*K^2*k1*k2 + 
         16*delta^3*ep^3*K^2*k1*k2 + 16*delta*ep^4*K^2*k1*k2 - 
         24*delta^2*ep^4*K^2*k1*k2 - 8*delta^3*ep^4*K^2*k1*k2 - 
         3*delta*K^2*k2^2 + 14*delta*ep*K^2*k2^2 - 20*delta*ep^2*K^2*k2^2 + 
         6*delta^2*ep^2*K^2*k2^2 + 3*delta^3*ep^2*K^2*k2^2 + 
         8*delta*ep^3*K^2*k2^2 - 16*delta^2*ep^3*K^2*k2^2 - 
         8*delta^3*ep^3*K^2*k2^2 + 8*delta^2*ep^4*K^2*k2^2 + 
         4*delta^3*ep^4*K^2*k2^2 + 9*delta*k1^2*k2^2 - 12*delta*ep*k1^2*
          k2^2 - 32*delta*ep^2*k1^2*k2^2 + 48*delta*ep^3*k1^2*k2^2 - 
         16*delta*ep^4*k1^2*k2^2)*BTop[0, 0, 0, 1])/(ep*(-3 + 2*ep)*
        (1 + delta*ep)*K^2*(k1 - k2)*(-K^2 + k1*k2)) + 
      (2*(2*delta*ep*K^2 + delta^2*ep*K^2)*BTop[0, 0, 0, 2])/(K^2 - k1*k2) + 
      ((delta*K^2*k2 - delta*k1^2*k2)*BTop[0, 0, 0, 3])/(K^2 - k1*k2) + 
      ((4*delta*ep*K^2*k1 + delta^2*ep*K^2*k1 - delta*K^2*k2 - 
         delta^2*ep*K^2*k2 + delta*k1^2*k2 - 4*delta*ep*k1^2*k2)*
        BTop[0, 0, 1, 2])/(-K^2 + k1*k2), -(delta*ep*K*BDelta[0, 2, 2]) + 
      2*delta*ep*K*BTop[0, 0, 1, 2] - delta*ep*K*k1*BTop[0, 0, 2, 2]}, 
   K -> {(-2*(k1 - 4*ep*k1 + 4*ep^2*k1 + k2 - 4*ep*k2 + 4*ep^2*k2)*
       BDelta[0, 1, 1])/(ep*K^2), (-2*(-k1 + 4*ep*k1 - k2 + 4*ep*k2)*
       BDelta[0, 1, 2])/K, -2*(ep*k1 + ep*k2)*BDelta[0, 2, 2], 
     ((-2*K^6 - 2*delta*K^6 + 8*ep*K^6 + 8*delta*ep*K^6 - 8*ep^2*K^6 + 
         16*delta^2*ep^2*K^6 + 8*delta^3*ep^2*K^6 - 16*delta*ep^3*K^6 - 
         32*delta^2*ep^3*K^6 - 16*delta^3*ep^3*K^6 + 5*K^4*k1^2 + 
         4*delta*K^4*k1^2 - 22*ep*K^4*k1^2 - 9*delta*ep*K^4*k1^2 + 
         6*delta^2*ep*K^4*k1^2 + 28*ep^2*K^4*k1^2 - 14*delta*ep^2*K^4*k1^2 - 
         28*delta^2*ep^2*K^4*k1^2 - 4*delta^3*ep^2*K^4*k1^2 - 
         8*ep^3*K^4*k1^2 + 36*delta*ep^3*K^4*k1^2 + 32*delta^2*ep^3*K^4*
          k1^2 + 8*delta^3*ep^3*K^4*k1^2 - 8*delta*ep^4*K^4*k1^2 - 
         3*K^2*k1^4 + 14*ep*K^2*k1^4 - 3*delta*ep*K^2*k1^4 - 
         20*ep^2*K^2*k1^4 + 14*delta*ep^2*K^2*k1^4 + 8*ep^3*K^2*k1^4 - 
         20*delta*ep^3*K^2*k1^4 + 8*delta*ep^4*K^2*k1^4 + 
         6*delta*ep*K^4*k1*k2 - 28*delta*ep^2*K^4*k1*k2 + 
         40*delta*ep^3*K^4*k1*k2 - 16*delta*ep^4*K^4*k1*k2 - 
         6*delta*ep*K^2*k1^3*k2 + 28*delta*ep^2*K^2*k1^3*k2 - 
         40*delta*ep^3*K^2*k1^3*k2 + 16*delta*ep^4*K^2*k1^3*k2 + 5*K^4*k2^2 + 
         4*delta*K^4*k2^2 - 22*ep*K^4*k2^2 - 9*delta*ep*K^4*k2^2 + 
         6*delta^2*ep*K^4*k2^2 + 28*ep^2*K^4*k2^2 - 14*delta*ep^2*K^4*k2^2 - 
         28*delta^2*ep^2*K^4*k2^2 - 4*delta^3*ep^2*K^4*k2^2 - 
         8*ep^3*K^4*k2^2 + 36*delta*ep^3*K^4*k2^2 + 32*delta^2*ep^3*K^4*
          k2^2 + 8*delta^3*ep^3*K^4*k2^2 - 8*delta*ep^4*K^4*k2^2 - 
         8*K^2*k1^2*k2^2 - 6*delta*K^2*k1^2*k2^2 + 36*ep*K^2*k1^2*k2^2 + 
         10*delta*ep*K^2*k1^2*k2^2 - 12*delta^2*ep*K^2*k1^2*k2^2 - 
         48*ep^2*K^2*k1^2*k2^2 + 28*delta*ep^2*K^2*k1^2*k2^2 + 
         40*delta^2*ep^2*K^2*k1^2*k2^2 + 16*ep^3*K^2*k1^2*k2^2 - 
         56*delta*ep^3*K^2*k1^2*k2^2 - 32*delta^2*ep^3*K^2*k1^2*k2^2 + 
         16*delta*ep^4*K^2*k1^2*k2^2 + 3*k1^4*k2^2 - 14*ep*k1^4*k2^2 + 
         3*delta*ep*k1^4*k2^2 + 20*ep^2*k1^4*k2^2 - 14*delta*ep^2*k1^4*k2^2 - 
         8*ep^3*k1^4*k2^2 + 20*delta*ep^3*k1^4*k2^2 - 8*delta*ep^4*k1^4*
          k2^2 - 6*delta*ep*K^2*k1*k2^3 + 28*delta*ep^2*K^2*k1*k2^3 - 
         40*delta*ep^3*K^2*k1*k2^3 + 16*delta*ep^4*K^2*k1*k2^3 + 
         6*delta*ep*k1^3*k2^3 - 28*delta*ep^2*k1^3*k2^3 + 
         40*delta*ep^3*k1^3*k2^3 - 16*delta*ep^4*k1^3*k2^3 - 3*K^2*k2^4 + 
         14*ep*K^2*k2^4 - 3*delta*ep*K^2*k2^4 - 20*ep^2*K^2*k2^4 + 
         14*delta*ep^2*K^2*k2^4 + 8*ep^3*K^2*k2^4 - 20*delta*ep^3*K^2*k2^4 + 
         8*delta*ep^4*K^2*k2^4 + 3*k1^2*k2^4 - 14*ep*k1^2*k2^4 + 
         3*delta*ep*k1^2*k2^4 + 20*ep^2*k1^2*k2^4 - 14*delta*ep^2*k1^2*k2^4 - 
         8*ep^3*k1^2*k2^4 + 20*delta*ep^3*k1^2*k2^4 - 8*delta*ep^4*k1^2*k2^4)*
        BDelta[0, 1, 1])/(ep*(-3 + 2*ep)*(1 + delta*ep)*K^2*(-K^2 + k1^2)*
        (k1 - k2)*(-K^2 + k2^2)) - (4*(-2*delta*K^6 - 2*delta^2*K^6 + 
         10*delta*ep*K^6 + 16*delta^2*ep*K^6 + 6*delta^3*ep*K^6 - 
         16*delta*ep^2*K^6 - 36*delta^2*ep^2*K^6 - 24*delta^3*ep^2*K^6 - 
         4*delta^4*ep^2*K^6 + 8*delta*ep^3*K^6 + 24*delta^2*ep^3*K^6 + 
         24*delta^3*ep^3*K^6 + 8*delta^4*ep^3*K^6 + 2*delta*K^4*k1^2 + 
         delta^2*K^4*k1^2 - 10*delta*ep*K^4*k1^2 - 11*delta^2*ep*K^4*k1^2 - 
         6*delta^3*ep*K^4*k1^2 + 16*delta*ep^2*K^4*k1^2 + 
         28*delta^2*ep^2*K^4*k1^2 + 25*delta^3*ep^2*K^4*k1^2 + 
         5*delta^4*ep^2*K^4*k1^2 - 8*delta*ep^3*K^4*k1^2 - 
         20*delta^2*ep^3*K^4*k1^2 - 28*delta^3*ep^3*K^4*k1^2 - 
         12*delta^4*ep^3*K^4*k1^2 + 4*delta^3*ep^4*K^4*k1^2 + 
         4*delta^4*ep^4*K^4*k1^2 + 6*delta*K^4*k1*k2 + 6*delta^2*K^4*k1*k2 - 
         34*delta*ep*K^4*k1*k2 - 28*delta^2*ep*K^4*k1*k2 + 
         68*delta*ep^2*K^4*k1*k2 + 52*delta^2*ep^2*K^4*k1*k2 - 
         6*delta^3*ep^2*K^4*k1*k2 - 6*delta^4*ep^2*K^4*k1*k2 - 
         56*delta*ep^3*K^4*k1*k2 - 48*delta^2*ep^3*K^4*k1*k2 + 
         16*delta^3*ep^3*K^4*k1*k2 + 16*delta^4*ep^3*K^4*k1*k2 + 
         16*delta*ep^4*K^4*k1*k2 + 16*delta^2*ep^4*K^4*k1*k2 - 
         8*delta^3*ep^4*K^4*k1*k2 - 8*delta^4*ep^4*K^4*k1*k2 - 
         6*delta*K^2*k1^3*k2 - 3*delta^2*K^2*k1^3*k2 + 34*delta*ep*K^2*k1^3*
          k2 + 17*delta^2*ep*K^2*k1^3*k2 - 68*delta*ep^2*K^2*k1^3*k2 - 
         40*delta^2*ep^2*K^2*k1^3*k2 + 3*delta^3*ep^2*K^2*k1^3*k2 + 
         3*delta^4*ep^2*K^2*k1^3*k2 + 56*delta*ep^3*K^2*k1^3*k2 + 
         44*delta^2*ep^3*K^2*k1^3*k2 - 8*delta^3*ep^3*K^2*k1^3*k2 - 
         8*delta^4*ep^3*K^2*k1^3*k2 - 16*delta*ep^4*K^2*k1^3*k2 - 
         16*delta^2*ep^4*K^2*k1^3*k2 + 4*delta^3*ep^4*K^2*k1^3*k2 + 
         4*delta^4*ep^4*K^2*k1^3*k2 + 2*delta*K^4*k2^2 + delta^2*K^4*k2^2 - 
         10*delta*ep*K^4*k2^2 - 11*delta^2*ep*K^4*k2^2 - 
         6*delta^3*ep*K^4*k2^2 + 16*delta*ep^2*K^4*k2^2 + 
         28*delta^2*ep^2*K^4*k2^2 + 25*delta^3*ep^2*K^4*k2^2 + 
         5*delta^4*ep^2*K^4*k2^2 - 8*delta*ep^3*K^4*k2^2 - 
         20*delta^2*ep^3*K^4*k2^2 - 28*delta^3*ep^3*K^4*k2^2 - 
         12*delta^4*ep^3*K^4*k2^2 + 4*delta^3*ep^4*K^4*k2^2 + 
         4*delta^4*ep^4*K^4*k2^2 - 2*delta*K^2*k1^2*k2^2 + 
         10*delta*ep*K^2*k1^2*k2^2 + 6*delta^2*ep*K^2*k1^2*k2^2 + 
         6*delta^3*ep*K^2*k1^2*k2^2 - 16*delta*ep^2*K^2*k1^2*k2^2 - 
         20*delta^2*ep^2*K^2*k1^2*k2^2 - 26*delta^3*ep^2*K^2*k1^2*k2^2 - 
         6*delta^4*ep^2*K^2*k1^2*k2^2 + 8*delta*ep^3*K^2*k1^2*k2^2 + 
         16*delta^2*ep^3*K^2*k1^2*k2^2 + 32*delta^3*ep^3*K^2*k1^2*k2^2 + 
         16*delta^4*ep^3*K^2*k1^2*k2^2 - 8*delta^3*ep^4*K^2*k1^2*k2^2 - 
         8*delta^4*ep^4*K^2*k1^2*k2^2 - 6*delta*K^2*k1*k2^3 - 
         3*delta^2*K^2*k1*k2^3 + 34*delta*ep*K^2*k1*k2^3 + 
         17*delta^2*ep*K^2*k1*k2^3 - 68*delta*ep^2*K^2*k1*k2^3 - 
         40*delta^2*ep^2*K^2*k1*k2^3 + 3*delta^3*ep^2*K^2*k1*k2^3 + 
         3*delta^4*ep^2*K^2*k1*k2^3 + 56*delta*ep^3*K^2*k1*k2^3 + 
         44*delta^2*ep^3*K^2*k1*k2^3 - 8*delta^3*ep^3*K^2*k1*k2^3 - 
         8*delta^4*ep^3*K^2*k1*k2^3 - 16*delta*ep^4*K^2*k1*k2^3 - 
         16*delta^2*ep^4*K^2*k1*k2^3 + 4*delta^3*ep^4*K^2*k1*k2^3 + 
         4*delta^4*ep^4*K^2*k1*k2^3 + 6*delta*k1^3*k2^3 - 
         34*delta*ep*k1^3*k2^3 - 6*delta^2*ep*k1^3*k2^3 + 
         68*delta*ep^2*k1^3*k2^3 + 28*delta^2*ep^2*k1^3*k2^3 - 
         56*delta*ep^3*k1^3*k2^3 - 40*delta^2*ep^3*k1^3*k2^3 + 
         16*delta*ep^4*k1^3*k2^3 + 16*delta^2*ep^4*k1^3*k2^3)*
        BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*K^4*(K^2 - k1^2)*
        (k1 - k2)*(K^2 - k2^2)) - 
      (2*(-6*delta*ep*K^6*k1 - 6*delta^2*ep*K^6*k1 + 28*delta*ep^2*K^6*k1 + 
         40*delta^2*ep^2*K^6*k1 + 12*delta^3*ep^2*K^6*k1 - 
         40*delta*ep^3*K^6*k1 - 72*delta^2*ep^3*K^6*k1 - 
         32*delta^3*ep^3*K^6*k1 + 16*delta*ep^4*K^6*k1 + 
         32*delta^2*ep^4*K^6*k1 + 16*delta^3*ep^4*K^6*k1 + 
         6*delta*ep*K^4*k1^3 + 9*delta^2*ep*K^4*k1^3 - 28*delta*ep^2*K^4*
          k1^3 - 48*delta^2*ep^2*K^4*k1^3 - 9*delta^3*ep^2*K^4*k1^3 + 
         40*delta*ep^3*K^4*k1^3 + 76*delta^2*ep^3*K^4*k1^3 + 
         24*delta^3*ep^3*K^4*k1^3 - 16*delta*ep^4*K^4*k1^3 - 
         32*delta^2*ep^4*K^4*k1^3 - 12*delta^3*ep^4*K^4*k1^3 + 4*K^6*k2 + 
         4*delta*K^6*k2 - 20*ep*K^6*k2 - 26*delta*ep*K^6*k2 - 
         6*delta^2*ep*K^6*k2 + 32*ep^2*K^6*k2 + 44*delta*ep^2*K^6*k2 + 
         8*delta^2*ep^2*K^6*k2 - 4*delta^3*ep^2*K^6*k2 - 16*ep^3*K^6*k2 - 
         8*delta*ep^3*K^6*k2 + 24*delta^2*ep^3*K^6*k2 + 16*delta^3*ep^3*K^6*
          k2 - 16*delta*ep^4*K^6*k2 - 32*delta^2*ep^4*K^6*k2 - 
         16*delta^3*ep^4*K^6*k2 - 16*K^4*k1^2*k2 - 14*delta*K^4*k1^2*k2 + 
         88*ep*K^4*k1^2*k2 + 66*delta*ep*K^4*k1^2*k2 - 3*delta^2*ep*K^4*k1^2*
          k2 - 168*ep^2*K^4*k1^2*k2 - 104*delta*ep^2*K^4*k1^2*k2 + 
         26*delta^2*ep^2*K^4*k1^2*k2 + 5*delta^3*ep^2*K^4*k1^2*k2 + 
         128*ep^3*K^4*k1^2*k2 + 56*delta*ep^3*K^4*k1^2*k2 - 
         60*delta^2*ep^3*K^4*k1^2*k2 - 16*delta^3*ep^3*K^4*k1^2*k2 - 
         32*ep^4*K^4*k1^2*k2 + 40*delta^2*ep^4*K^4*k1^2*k2 + 
         12*delta^3*ep^4*K^4*k1^2*k2 + 12*K^2*k1^4*k2 + 6*delta*K^2*k1^4*k2 - 
         68*ep*K^2*k1^4*k2 - 28*delta*ep*K^2*k1^4*k2 + 3*delta^2*ep*K^2*k1^4*
          k2 + 136*ep^2*K^2*k1^4*k2 + 52*delta*ep^2*K^2*k1^4*k2 - 
         14*delta^2*ep^2*K^2*k1^4*k2 - 3*delta^3*ep^2*K^2*k1^4*k2 - 
         112*ep^3*K^2*k1^4*k2 - 48*delta*ep^3*K^2*k1^4*k2 + 
         20*delta^2*ep^3*K^2*k1^4*k2 + 8*delta^3*ep^3*K^2*k1^4*k2 + 
         32*ep^4*K^2*k1^4*k2 + 16*delta*ep^4*K^2*k1^4*k2 - 
         8*delta^2*ep^4*K^2*k1^4*k2 - 4*delta^3*ep^4*K^2*k1^4*k2 + 
         12*delta*ep*K^4*k1*k2^2 + 15*delta^2*ep*K^4*k1*k2^2 - 
         56*delta*ep^2*K^4*k1*k2^2 - 64*delta^2*ep^2*K^4*k1*k2^2 - 
         3*delta^3*ep^2*K^4*k1*k2^2 + 80*delta*ep^3*K^4*k1*k2^2 + 
         84*delta^2*ep^3*K^4*k1*k2^2 + 8*delta^3*ep^3*K^4*k1*k2^2 - 
         32*delta*ep^4*K^4*k1*k2^2 - 32*delta^2*ep^4*K^4*k1*k2^2 - 
         4*delta^3*ep^4*K^4*k1*k2^2 - 12*delta*ep*K^2*k1^3*k2^2 - 
         15*delta^2*ep*K^2*k1^3*k2^2 + 56*delta*ep^2*K^2*k1^3*k2^2 + 
         64*delta^2*ep^2*K^2*k1^3*k2^2 + 3*delta^3*ep^2*K^2*k1^3*k2^2 - 
         80*delta*ep^3*K^2*k1^3*k2^2 - 84*delta^2*ep^3*K^2*k1^3*k2^2 - 
         8*delta^3*ep^3*K^2*k1^3*k2^2 + 32*delta*ep^4*K^2*k1^3*k2^2 + 
         32*delta^2*ep^4*K^2*k1^3*k2^2 + 4*delta^3*ep^4*K^2*k1^3*k2^2 - 
         4*K^4*k2^3 - 2*delta*K^4*k2^3 + 20*ep*K^4*k2^3 + 
         16*delta*ep*K^4*k2^3 + 3*delta^2*ep*K^4*k2^3 - 32*ep^2*K^4*k2^3 - 
         28*delta*ep^2*K^4*k2^3 - 2*delta^2*ep^2*K^4*k2^3 - 
         delta^3*ep^2*K^4*k2^3 + 16*ep^3*K^4*k2^3 - 20*delta^2*ep^3*K^4*
          k2^3 + 16*delta*ep^4*K^4*k2^3 + 24*delta^2*ep^4*K^4*k2^3 + 
         4*delta^3*ep^4*K^4*k2^3 + 16*K^2*k1^2*k2^3 + 6*delta*K^2*k1^2*k2^3 - 
         88*ep*K^2*k1^2*k2^3 - 34*delta*ep*K^2*k1^2*k2^3 + 
         3*delta^2*ep*K^2*k1^2*k2^3 + 168*ep^2*K^2*k1^2*k2^3 + 
         64*delta*ep^2*K^2*k1^2*k2^3 - 18*delta^2*ep^2*K^2*k1^2*k2^3 + 
         3*delta^3*ep^2*K^2*k1^2*k2^3 - 128*ep^3*K^2*k1^2*k2^3 - 
         40*delta*ep^3*K^2*k1^2*k2^3 + 36*delta^2*ep^3*K^2*k1^2*k2^3 - 
         8*delta^3*ep^3*K^2*k1^2*k2^3 + 32*ep^4*K^2*k1^2*k2^3 - 
         24*delta^2*ep^4*K^2*k1^2*k2^3 + 4*delta^3*ep^4*K^2*k1^2*k2^3 - 
         12*k1^4*k2^3 + 68*ep*k1^4*k2^3 + 6*delta*ep*k1^4*k2^3 - 
         136*ep^2*k1^4*k2^3 - 28*delta*ep^2*k1^4*k2^3 + 112*ep^3*k1^4*k2^3 + 
         40*delta*ep^3*k1^4*k2^3 - 32*ep^4*k1^4*k2^3 - 16*delta*ep^4*k1^4*
          k2^3 - 6*delta*ep*K^2*k1*k2^4 - 3*delta^2*ep*K^2*k1*k2^4 + 
         28*delta*ep^2*K^2*k1*k2^4 + 8*delta^2*ep^2*K^2*k1*k2^4 - 
         3*delta^3*ep^2*K^2*k1*k2^4 - 40*delta*ep^3*K^2*k1*k2^4 - 
         4*delta^2*ep^3*K^2*k1*k2^4 + 8*delta^3*ep^3*K^2*k1*k2^4 + 
         16*delta*ep^4*K^2*k1*k2^4 - 4*delta^3*ep^4*K^2*k1*k2^4 + 
         6*delta*ep*k1^3*k2^4 - 28*delta*ep^2*k1^3*k2^4 + 
         40*delta*ep^3*k1^3*k2^4 - 16*delta*ep^4*k1^3*k2^4)*BTop[0, 0, 0, 0])/
       ((-1 + ep)*ep*(1 + delta*ep)*K^4*(K^2 - k1^2)*(k1 - k2)*
        (K^2 - k2^2)) - (2*(-2*K^8 - 2*delta*K^8 + 8*ep*K^8 + 
         8*delta*ep*K^8 - 8*ep^2*K^8 + 16*delta^2*ep^2*K^8 + 
         8*delta^3*ep^2*K^8 - 16*delta*ep^3*K^8 - 32*delta^2*ep^3*K^8 - 
         16*delta^3*ep^3*K^8 + 8*K^6*k1^2 + 7*delta*K^6*k1^2 - 
         36*ep*K^6*k1^2 - 26*delta*ep*K^6*k1^2 + 3*delta^2*ep*K^6*k1^2 + 
         48*ep^2*K^6*k1^2 + 8*delta*ep^2*K^6*k1^2 - 32*delta^2*ep^2*K^6*
          k1^2 - 10*delta^3*ep^2*K^6*k1^2 - 16*ep^3*K^6*k1^2 + 
         40*delta*ep^3*K^6*k1^2 + 60*delta^2*ep^3*K^6*k1^2 + 
         24*delta^3*ep^3*K^6*k1^2 - 16*delta*ep^4*K^6*k1^2 - 
         16*delta^2*ep^4*K^6*k1^2 - 8*delta^3*ep^4*K^6*k1^2 - 6*K^4*k1^4 - 
         3*delta*K^4*k1^4 + 28*ep*K^4*k1^4 + 14*delta*ep*K^4*k1^4 - 
         40*ep^2*K^4*k1^4 - 8*delta*ep^2*K^4*k1^4 + 12*delta^2*ep^2*K^4*
          k1^4 + 3*delta^3*ep^2*K^4*k1^4 + 16*ep^3*K^4*k1^4 - 
         24*delta*ep^3*K^4*k1^4 - 32*delta^2*ep^3*K^4*k1^4 - 
         8*delta^3*ep^3*K^4*k1^4 + 16*delta*ep^4*K^4*k1^4 + 
         16*delta^2*ep^4*K^4*k1^4 + 4*delta^3*ep^4*K^4*k1^4 - 
         6*delta^2*ep*K^6*k1*k2 + 40*delta^2*ep^2*K^6*k1*k2 + 
         12*delta^3*ep^2*K^6*k1*k2 - 72*delta^2*ep^3*K^6*k1*k2 - 
         32*delta^3*ep^3*K^6*k1*k2 + 32*delta^2*ep^4*K^6*k1*k2 + 
         16*delta^3*ep^4*K^6*k1*k2 + 12*delta^2*ep*K^4*k1^3*k2 - 
         56*delta^2*ep^2*K^4*k1^3*k2 - 6*delta^3*ep^2*K^4*k1^3*k2 + 
         80*delta^2*ep^3*K^4*k1^3*k2 + 16*delta^3*ep^3*K^4*k1^3*k2 - 
         32*delta^2*ep^4*K^4*k1^3*k2 - 8*delta^3*ep^4*K^4*k1^3*k2 + 
         8*K^6*k2^2 + 7*delta*K^6*k2^2 - 36*ep*K^6*k2^2 - 
         26*delta*ep*K^6*k2^2 + 3*delta^2*ep*K^6*k2^2 + 48*ep^2*K^6*k2^2 + 
         8*delta*ep^2*K^6*k2^2 - 32*delta^2*ep^2*K^6*k2^2 - 
         10*delta^3*ep^2*K^6*k2^2 - 16*ep^3*K^6*k2^2 + 40*delta*ep^3*K^6*
          k2^2 + 60*delta^2*ep^3*K^6*k2^2 + 24*delta^3*ep^3*K^6*k2^2 - 
         16*delta*ep^4*K^6*k2^2 - 16*delta^2*ep^4*K^6*k2^2 - 
         8*delta^3*ep^4*K^6*k2^2 - 32*K^4*k1^2*k2^2 - 24*delta*K^4*k1^2*
          k2^2 + 160*ep*K^4*k1^2*k2^2 + 76*delta*ep*K^4*k1^2*k2^2 - 
         24*delta^2*ep*K^4*k1^2*k2^2 - 264*ep^2*K^4*k1^2*k2^2 - 
         32*delta*ep^2*K^4*k1^2*k2^2 + 96*delta^2*ep^2*K^4*k1^2*k2^2 + 
         6*delta^3*ep^2*K^4*k1^2*k2^2 + 160*ep^3*K^4*k1^2*k2^2 - 
         64*delta*ep^3*K^4*k1^2*k2^2 - 112*delta^2*ep^3*K^4*k1^2*k2^2 - 
         16*delta^3*ep^3*K^4*k1^2*k2^2 - 32*ep^4*K^4*k1^2*k2^2 + 
         32*delta*ep^4*K^4*k1^2*k2^2 + 32*delta^2*ep^4*K^4*k1^2*k2^2 + 
         8*delta^3*ep^4*K^4*k1^2*k2^2 + 24*K^2*k1^4*k2^2 + 
         9*delta*K^2*k1^4*k2^2 - 124*ep*K^2*k1^4*k2^2 - 30*delta*ep*K^2*k1^4*
          k2^2 + 9*delta^2*ep*K^2*k1^4*k2^2 + 216*ep^2*K^2*k1^4*k2^2 + 
         16*delta*ep^2*K^2*k1^4*k2^2 - 36*delta^2*ep^2*K^2*k1^4*k2^2 - 
         144*ep^3*K^2*k1^4*k2^2 + 24*delta*ep^3*K^2*k1^4*k2^2 + 
         44*delta^2*ep^3*K^2*k1^4*k2^2 + 32*ep^4*K^2*k1^4*k2^2 - 
         16*delta*ep^4*K^2*k1^4*k2^2 - 16*delta^2*ep^4*K^2*k1^4*k2^2 + 
         12*delta^2*ep*K^4*k1*k2^3 - 56*delta^2*ep^2*K^4*k1*k2^3 - 
         6*delta^3*ep^2*K^4*k1*k2^3 + 80*delta^2*ep^3*K^4*k1*k2^3 + 
         16*delta^3*ep^3*K^4*k1*k2^3 - 32*delta^2*ep^4*K^4*k1*k2^3 - 
         8*delta^3*ep^4*K^4*k1*k2^3 - 18*delta^2*ep*K^2*k1^3*k2^3 + 
         72*delta^2*ep^2*K^2*k1^3*k2^3 - 88*delta^2*ep^3*K^2*k1^3*k2^3 + 
         32*delta^2*ep^4*K^2*k1^3*k2^3 - 6*K^4*k2^4 - 3*delta*K^4*k2^4 + 
         28*ep*K^4*k2^4 + 14*delta*ep*K^4*k2^4 - 40*ep^2*K^4*k2^4 - 
         8*delta*ep^2*K^4*k2^4 + 12*delta^2*ep^2*K^4*k2^4 + 
         3*delta^3*ep^2*K^4*k2^4 + 16*ep^3*K^4*k2^4 - 24*delta*ep^3*K^4*
          k2^4 - 32*delta^2*ep^3*K^4*k2^4 - 8*delta^3*ep^3*K^4*k2^4 + 
         16*delta*ep^4*K^4*k2^4 + 16*delta^2*ep^4*K^4*k2^4 + 
         4*delta^3*ep^4*K^4*k2^4 + 24*K^2*k1^2*k2^4 + 9*delta*K^2*k1^2*k2^4 - 
         124*ep*K^2*k1^2*k2^4 - 30*delta*ep*K^2*k1^2*k2^4 + 
         9*delta^2*ep*K^2*k1^2*k2^4 + 216*ep^2*K^2*k1^2*k2^4 + 
         16*delta*ep^2*K^2*k1^2*k2^4 - 36*delta^2*ep^2*K^2*k1^2*k2^4 - 
         144*ep^3*K^2*k1^2*k2^4 + 24*delta*ep^3*K^2*k1^2*k2^4 + 
         44*delta^2*ep^3*K^2*k1^2*k2^4 + 32*ep^4*K^2*k1^2*k2^4 - 
         16*delta*ep^4*K^2*k1^2*k2^4 - 16*delta^2*ep^4*K^2*k1^2*k2^4 - 
         18*k1^4*k2^4 + 96*ep*k1^4*k2^4 - 176*ep^2*k1^4*k2^4 + 
         128*ep^3*k1^4*k2^4 - 32*ep^4*k1^4*k2^4)*BTop[0, 0, 0, 1])/
       (ep*(-3 + 2*ep)*(1 + delta*ep)*K^4*(-K^2 + k1^2)*(k1 - k2)*
        (-K^2 + k2^2)), (-2*(K^2*k1 - 10*ep*K^2*k1 - 3*delta*ep*K^2*k1 + 
         20*ep^2*K^2*k1 - 2*delta*ep^2*K^2*k1 - 4*delta^2*ep^2*K^2*k1 - 
         8*ep^3*K^2*k1 + 20*delta*ep^3*K^2*k1 + 8*delta^2*ep^3*K^2*k1 - 
         8*delta*ep^4*K^2*k1 - 3*k1^3 + 14*ep*k1^3 - 3*delta*ep*k1^3 - 
         20*ep^2*k1^3 + 14*delta*ep^2*k1^3 + 8*ep^3*k1^3 - 
         20*delta*ep^3*k1^3 + 8*delta*ep^4*k1^3 + 3*delta*ep*K^2*k2 - 
         14*delta*ep^2*K^2*k2 + 20*delta*ep^3*K^2*k2 - 8*delta*ep^4*K^2*k2 - 
         3*delta*ep*k1^2*k2 + 14*delta*ep^2*k1^2*k2 - 20*delta*ep^3*k1^2*k2 + 
         8*delta*ep^4*k1^2*k2)*BDelta[0, 1, 1])/(ep*(-3 + 2*ep)*
        (1 + delta*ep)*K*(K^2 - k1^2)*(k1 - k2)) - 
      (8*(-(delta*K^2*k1) + 5*delta*ep*K^2*k1 - 8*delta*ep^2*K^2*k1 + 
         delta^2*ep^2*K^2*k1 + delta^3*ep^2*K^2*k1 + 4*delta*ep^3*K^2*k1 - 
         4*delta^2*ep^3*K^2*k1 - 4*delta^3*ep^3*K^2*k1 + 
         4*delta^2*ep^4*K^2*k1 + 4*delta^3*ep^4*K^2*k1 + 6*delta*ep*K^2*k2 + 
         3*delta^2*ep*K^2*k2 - 22*delta*ep^2*K^2*k2 - 17*delta^2*ep^2*K^2*
          k2 - 3*delta^3*ep^2*K^2*k2 + 24*delta*ep^3*K^2*k2 + 
         28*delta^2*ep^3*K^2*k2 + 8*delta^3*ep^3*K^2*k2 - 
         8*delta*ep^4*K^2*k2 - 12*delta^2*ep^4*K^2*k2 - 4*delta^3*ep^4*K^2*
          k2 + 3*delta*k1^2*k2 - 17*delta*ep*k1^2*k2 - 3*delta^2*ep*k1^2*k2 + 
         34*delta*ep^2*k1^2*k2 + 14*delta^2*ep^2*k1^2*k2 - 
         28*delta*ep^3*k1^2*k2 - 20*delta^2*ep^3*k1^2*k2 + 
         8*delta*ep^4*k1^2*k2 + 8*delta^2*ep^4*k1^2*k2)*BTop[0, -1, 0, 0])/
       ((-1 + ep)*(1 + delta*ep)*K^3*(K^2 - k1^2)*(k1 - k2)) - 
      (4*(3*delta*ep*K^2*k1^2 - 8*delta*ep^2*K^2*k1^2 + 3*delta^2*ep^2*K^2*
          k1^2 + 4*delta*ep^3*K^2*k1^2 - 8*delta^2*ep^3*K^2*k1^2 + 
         4*delta^2*ep^4*K^2*k1^2 + 2*K^2*k1*k2 - 22*ep*K^2*k1*k2 - 
         9*delta*ep*K^2*k1*k2 + 60*ep^2*K^2*k1*k2 + 34*delta*ep^2*K^2*k1*k2 - 
         2*delta^2*ep^2*K^2*k1*k2 - 56*ep^3*K^2*k1*k2 - 36*delta*ep^3*K^2*k1*
          k2 + 8*delta^2*ep^3*K^2*k1*k2 + 16*ep^4*K^2*k1*k2 + 
         8*delta*ep^4*K^2*k1*k2 - 8*delta^2*ep^4*K^2*k1*k2 - 6*k1^3*k2 + 
         34*ep*k1^3*k2 + 3*delta*ep*k1^3*k2 - 68*ep^2*k1^3*k2 - 
         14*delta*ep^2*k1^3*k2 + 56*ep^3*k1^3*k2 + 20*delta*ep^3*k1^3*k2 - 
         16*ep^4*k1^3*k2 - 8*delta*ep^4*k1^3*k2 + 6*delta*ep^2*K^2*k2^2 + 
         3*delta^2*ep^2*K^2*k2^2 - 16*delta*ep^3*K^2*k2^2 - 
         8*delta^2*ep^3*K^2*k2^2 + 8*delta*ep^4*K^2*k2^2 + 
         4*delta^2*ep^4*K^2*k2^2 + 3*delta*ep*k1^2*k2^2 - 
         14*delta*ep^2*k1^2*k2^2 + 20*delta*ep^3*k1^2*k2^2 - 
         8*delta*ep^4*k1^2*k2^2)*BTop[0, 0, 0, 0])/
       ((-1 + ep)*ep*(1 + delta*ep)*K^3*(K^2 - k1^2)*(k1 - k2)) + 
      (4*(K^4*k1 - 10*ep*K^4*k1 - 3*delta*ep*K^4*k1 + 20*ep^2*K^4*k1 - 
         2*delta*ep^2*K^4*k1 - 4*delta^2*ep^2*K^4*k1 - 8*ep^3*K^4*k1 + 
         20*delta*ep^3*K^4*k1 + 8*delta^2*ep^3*K^4*k1 - 8*delta*ep^4*K^4*k1 - 
         3*K^2*k1^3 + 14*ep*K^2*k1^3 - 20*ep^2*K^2*k1^3 + 
         6*delta*ep^2*K^2*k1^3 + 3*delta^2*ep^2*K^2*k1^3 + 8*ep^3*K^2*k1^3 - 
         16*delta*ep^3*K^2*k1^3 - 8*delta^2*ep^3*K^2*k1^3 + 
         8*delta*ep^4*K^2*k1^3 + 4*delta^2*ep^4*K^2*k1^3 + 
         3*delta*ep*K^4*k2 - 14*delta*ep^2*K^4*k2 + 20*delta*ep^3*K^4*k2 - 
         8*delta*ep^4*K^4*k2 - 9*delta*ep*K^2*k1^2*k2 + 
         30*delta*ep^2*K^2*k1^2*k2 - 6*delta^2*ep^2*K^2*k1^2*k2 - 
         28*delta*ep^3*K^2*k1^2*k2 + 16*delta^2*ep^3*K^2*k1^2*k2 + 
         8*delta*ep^4*K^2*k1^2*k2 - 8*delta^2*ep^4*K^2*k1^2*k2 - 
         3*K^2*k1*k2^2 + 32*ep*K^2*k1*k2^2 + 9*delta*ep*K^2*k1*k2^2 - 
         80*ep^2*K^2*k1*k2^2 - 24*delta*ep^2*K^2*k1*k2^2 + 
         3*delta^2*ep^2*K^2*k1*k2^2 + 64*ep^3*K^2*k1*k2^2 + 
         12*delta*ep^3*K^2*k1*k2^2 - 8*delta^2*ep^3*K^2*k1*k2^2 - 
         16*ep^4*K^2*k1*k2^2 + 4*delta^2*ep^4*K^2*k1*k2^2 + 9*k1^3*k2^2 - 
         48*ep*k1^3*k2^2 + 88*ep^2*k1^3*k2^2 - 64*ep^3*k1^3*k2^2 + 
         16*ep^4*k1^3*k2^2)*BTop[0, 0, 0, 1])/(ep*(-3 + 2*ep)*(1 + delta*ep)*
        K^3*(K^2 - k1^2)*(k1 - k2)), 
     (-2*(3*delta*ep*K^2*k1 - 14*delta*ep^2*K^2*k1 + 20*delta*ep^3*K^2*k1 - 
         8*delta*ep^4*K^2*k1 + K^2*k2 - 10*ep*K^2*k2 - 3*delta*ep*K^2*k2 + 
         20*ep^2*K^2*k2 - 2*delta*ep^2*K^2*k2 - 4*delta^2*ep^2*K^2*k2 - 
         8*ep^3*K^2*k2 + 20*delta*ep^3*K^2*k2 + 8*delta^2*ep^3*K^2*k2 - 
         8*delta*ep^4*K^2*k2 - 3*delta*ep*k1*k2^2 + 14*delta*ep^2*k1*k2^2 - 
         20*delta*ep^3*k1*k2^2 + 8*delta*ep^4*k1*k2^2 - 3*k2^3 + 14*ep*k2^3 - 
         3*delta*ep*k2^3 - 20*ep^2*k2^3 + 14*delta*ep^2*k2^3 + 8*ep^3*k2^3 - 
         20*delta*ep^3*k2^3 + 8*delta*ep^4*k2^3)*BDelta[0, 1, 1])/
       (ep*(-3 + 2*ep)*(1 + delta*ep)*K*(k1 - k2)*(K^2 - k2^2)) + 
      (8*(-6*delta*ep*K^2*k1 - 3*delta^2*ep*K^2*k1 + 22*delta*ep^2*K^2*k1 + 
         17*delta^2*ep^2*K^2*k1 + 3*delta^3*ep^2*K^2*k1 - 
         24*delta*ep^3*K^2*k1 - 28*delta^2*ep^3*K^2*k1 - 
         8*delta^3*ep^3*K^2*k1 + 8*delta*ep^4*K^2*k1 + 12*delta^2*ep^4*K^2*
          k1 + 4*delta^3*ep^4*K^2*k1 + delta*K^2*k2 - 5*delta*ep*K^2*k2 + 
         8*delta*ep^2*K^2*k2 - delta^2*ep^2*K^2*k2 - delta^3*ep^2*K^2*k2 - 
         4*delta*ep^3*K^2*k2 + 4*delta^2*ep^3*K^2*k2 + 4*delta^3*ep^3*K^2*
          k2 - 4*delta^2*ep^4*K^2*k2 - 4*delta^3*ep^4*K^2*k2 - 
         3*delta*k1*k2^2 + 17*delta*ep*k1*k2^2 + 3*delta^2*ep*k1*k2^2 - 
         34*delta*ep^2*k1*k2^2 - 14*delta^2*ep^2*k1*k2^2 + 
         28*delta*ep^3*k1*k2^2 + 20*delta^2*ep^3*k1*k2^2 - 
         8*delta*ep^4*k1*k2^2 - 8*delta^2*ep^4*k1*k2^2)*BTop[0, -1, 0, 0])/
       ((-1 + ep)*(1 + delta*ep)*K^3*(k1 - k2)*(K^2 - k2^2)) - 
      (4*(-12*ep*K^2*k1^2 - 6*delta*ep*K^2*k1^2 + 44*ep^2*K^2*k1^2 + 
         28*delta*ep^2*K^2*k1^2 + 3*delta^2*ep^2*K^2*k1^2 - 
         48*ep^3*K^2*k1^2 - 40*delta*ep^3*K^2*k1^2 - 8*delta^2*ep^3*K^2*
          k1^2 + 16*ep^4*K^2*k1^2 + 16*delta*ep^4*K^2*k1^2 + 
         4*delta^2*ep^4*K^2*k1^2 + 3*delta*ep*K^2*k1*k2 - 
         2*delta*ep^2*K^2*k1*k2 + 6*delta^2*ep^2*K^2*k1*k2 - 
         12*delta*ep^3*K^2*k1*k2 - 16*delta^2*ep^3*K^2*k1*k2 + 
         8*delta*ep^4*K^2*k1*k2 + 8*delta^2*ep^4*K^2*k1*k2 + 2*K^2*k2^2 - 
         10*ep*K^2*k2^2 - 3*delta*ep*K^2*k2^2 + 16*ep^2*K^2*k2^2 + 
         6*delta*ep^2*K^2*k2^2 - 5*delta^2*ep^2*K^2*k2^2 - 8*ep^3*K^2*k2^2 + 
         4*delta*ep^3*K^2*k2^2 + 16*delta^2*ep^3*K^2*k2^2 - 
         8*delta*ep^4*K^2*k2^2 - 12*delta^2*ep^4*K^2*k2^2 - 6*k1^2*k2^2 + 
         34*ep*k1^2*k2^2 + 3*delta*ep*k1^2*k2^2 - 68*ep^2*k1^2*k2^2 - 
         14*delta*ep^2*k1^2*k2^2 + 56*ep^3*k1^2*k2^2 + 20*delta*ep^3*k1^2*
          k2^2 - 16*ep^4*k1^2*k2^2 - 8*delta*ep^4*k1^2*k2^2 + 
         3*delta*ep*k1*k2^3 - 14*delta*ep^2*k1*k2^3 + 20*delta*ep^3*k1*k2^3 - 
         8*delta*ep^4*k1*k2^3)*BTop[0, 0, 0, 0])/((-1 + ep)*ep*(1 + delta*ep)*
        K^3*(k1 - k2)*(K^2 - k2^2)) + 
      (4*(3*delta*ep*K^4*k1 - 14*delta*ep^2*K^4*k1 + 20*delta*ep^3*K^4*k1 - 
         8*delta*ep^4*K^4*k1 + K^4*k2 - 10*ep*K^4*k2 - 3*delta*ep*K^4*k2 + 
         20*ep^2*K^4*k2 - 2*delta*ep^2*K^4*k2 - 4*delta^2*ep^2*K^4*k2 - 
         8*ep^3*K^4*k2 + 20*delta*ep^3*K^4*k2 + 8*delta^2*ep^3*K^4*k2 - 
         8*delta*ep^4*K^4*k2 - 3*K^2*k1^2*k2 + 32*ep*K^2*k1^2*k2 + 
         9*delta*ep*K^2*k1^2*k2 - 80*ep^2*K^2*k1^2*k2 - 
         24*delta*ep^2*K^2*k1^2*k2 + 3*delta^2*ep^2*K^2*k1^2*k2 + 
         64*ep^3*K^2*k1^2*k2 + 12*delta*ep^3*K^2*k1^2*k2 - 
         8*delta^2*ep^3*K^2*k1^2*k2 - 16*ep^4*K^2*k1^2*k2 + 
         4*delta^2*ep^4*K^2*k1^2*k2 - 9*delta*ep*K^2*k1*k2^2 + 
         30*delta*ep^2*K^2*k1*k2^2 - 6*delta^2*ep^2*K^2*k1*k2^2 - 
         28*delta*ep^3*K^2*k1*k2^2 + 16*delta^2*ep^3*K^2*k1*k2^2 + 
         8*delta*ep^4*K^2*k1*k2^2 - 8*delta^2*ep^4*K^2*k1*k2^2 - 3*K^2*k2^3 + 
         14*ep*K^2*k2^3 - 20*ep^2*K^2*k2^3 + 6*delta*ep^2*K^2*k2^3 + 
         3*delta^2*ep^2*K^2*k2^3 + 8*ep^3*K^2*k2^3 - 16*delta*ep^3*K^2*k2^3 - 
         8*delta^2*ep^3*K^2*k2^3 + 8*delta*ep^4*K^2*k2^3 + 
         4*delta^2*ep^4*K^2*k2^3 + 9*k1^2*k2^3 - 48*ep*k1^2*k2^3 + 
         88*ep^2*k1^2*k2^3 - 64*ep^3*k1^2*k2^3 + 16*ep^4*k1^2*k2^3)*
        BTop[0, 0, 0, 1])/(ep*(-3 + 2*ep)*(1 + delta*ep)*K^3*(k1 - k2)*
        (K^2 - k2^2)), (2*(3*ep^2*K^4 + 3*delta*ep^2*K^4 - 2*ep^3*K^4 + 
         4*delta*ep^3*K^4 + 6*delta^2*ep^3*K^4 - 4*delta*ep^4*K^4 - 
         4*delta^2*ep^4*K^4 - K^2*k1^2 + 2*ep*K^2*k1^2 - 
         3*delta*ep*K^2*k1^2 - 3*ep^2*K^2*k1^2 + 3*delta*ep^2*K^2*k1^2 - 
         2*delta^2*ep^2*K^2*k1^2 + 2*ep^3*K^2*k1^2 - 4*delta*ep^3*K^2*k1^2 - 
         2*delta^2*ep^3*K^2*k1^2 + 4*delta*ep^4*K^2*k1^2 + 
         4*delta^2*ep^4*K^2*k1^2 + K^2*k1*k2 + ep*K^2*k1*k2 + 
         3*delta*ep*K^2*k1*k2 - 5*ep^2*K^2*k1*k2 + 2*delta^2*ep^2*K^2*k1*k2 + 
         2*ep^3*K^2*k1*k2 - 10*delta*ep^3*K^2*k1*k2 - 4*delta^2*ep^3*K^2*k1*
          k2 + 4*delta*ep^4*K^2*k1*k2 - 3*ep*k1^3*k2 + 5*ep^2*k1^3*k2 - 
         6*delta*ep^2*k1^3*k2 - 2*ep^3*k1^3*k2 + 10*delta*ep^3*k1^3*k2 - 
         4*delta*ep^4*k1^3*k2)*BDelta[0, 1, 1])/(ep*(-3 + 2*ep)*
        (1 + delta*ep)*(-K^2 + k1^2)*(k1 - k2)*(-K^2 + k1*k2)) + 
      ((-2*ep*K^2 - 2*delta*ep*K^2 - k1*k2 + 2*ep*k1*k2)*BDelta[0, 1, 2])/
       (K^2 - k1*k2) - (4*(6*delta*ep^2*K^4 + 6*delta^2*ep^2*K^4 - 
         10*delta*ep^3*K^4 - 16*delta^2*ep^3*K^4 - 6*delta^3*ep^3*K^4 + 
         4*delta*ep^4*K^4 + 8*delta^2*ep^4*K^4 + 4*delta^3*ep^4*K^4 + 
         delta*K^2*k1^2 - 5*delta*ep*K^2*k1^2 + 2*delta*ep^2*K^2*k1^2 - 
         7*delta^2*ep^2*K^2*k1^2 - delta^3*ep^2*K^2*k1^2 + 
         6*delta*ep^3*K^2*k1^2 + 20*delta^2*ep^3*K^2*k1^2 + 
         10*delta^3*ep^3*K^2*k1^2 - 4*delta*ep^4*K^2*k1^2 - 
         12*delta^2*ep^4*K^2*k1^2 - 8*delta^3*ep^4*K^2*k1^2 - 
         delta*K^2*k1*k2 + 11*delta*ep*K^2*k1*k2 - 24*delta*ep^2*K^2*k1*k2 - 
         5*delta^2*ep^2*K^2*k1*k2 + delta^3*ep^2*K^2*k1*k2 + 
         18*delta*ep^3*K^2*k1*k2 + 6*delta^2*ep^3*K^2*k1*k2 - 
         4*delta^3*ep^3*K^2*k1*k2 - 4*delta*ep^4*K^2*k1*k2 + 
         4*delta^3*ep^4*K^2*k1*k2 - 3*delta*k1^3*k2 + 5*delta*ep*k1^3*k2 + 
         4*delta*ep^2*k1^3*k2 + 9*delta^2*ep^2*k1^3*k2 + 
         3*delta^3*ep^2*k1^3*k2 - 10*delta*ep^3*k1^3*k2 - 
         18*delta^2*ep^3*k1^3*k2 - 8*delta^3*ep^3*k1^3*k2 + 
         4*delta*ep^4*k1^3*k2 + 8*delta^2*ep^4*k1^3*k2 + 
         4*delta^3*ep^4*k1^3*k2 + 3*delta*k1^2*k2^2 - 11*delta*ep*k1^2*k2^2 + 
         12*delta*ep^2*k1^2*k2^2 - 3*delta^2*ep^2*k1^2*k2^2 - 
         3*delta^3*ep^2*k1^2*k2^2 - 4*delta*ep^3*k1^2*k2^2 + 
         8*delta^2*ep^3*k1^2*k2^2 + 8*delta^3*ep^3*k1^2*k2^2 - 
         4*delta^2*ep^4*k1^2*k2^2 - 4*delta^3*ep^4*k1^2*k2^2)*
        BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*K^2*(K^2 - k1^2)*
        (k1 - k2)*(K^2 - k1*k2)) + 
      (2*(12*ep^2*K^4*k1 + 12*delta*ep^2*K^4*k1 - 20*ep^3*K^4*k1 - 
         26*delta*ep^3*K^4*k1 - 6*delta^2*ep^3*K^4*k1 + 8*ep^4*K^4*k1 + 
         12*delta*ep^4*K^4*k1 + 4*delta^2*ep^4*K^4*k1 + 3*delta*ep*K^2*k1^3 - 
         12*ep^2*K^2*k1^3 - 20*delta*ep^2*K^2*k1^3 + 3*delta^2*ep^2*K^2*
          k1^3 + 20*ep^3*K^2*k1^3 + 30*delta*ep^3*K^2*k1^3 - 
         2*delta^2*ep^3*K^2*k1^3 - 8*ep^4*K^2*k1^3 - 12*delta*ep^4*K^2*k1^3 - 
         6*delta*ep^3*K^4*k2 - 6*delta^2*ep^3*K^4*k2 + 4*delta*ep^4*K^4*k2 + 
         4*delta^2*ep^4*K^4*k2 + 2*K^2*k1^2*k2 + 2*ep*K^2*k1^2*k2 - 
         6*delta*ep*K^2*k1^2*k2 - 16*ep^2*K^2*k1^2*k2 + 8*delta*ep^2*K^2*k1^2*
          k2 - 8*delta^2*ep^2*K^2*k1^2*k2 + 20*ep^3*K^2*k1^2*k2 + 
         16*delta*ep^3*K^2*k1^2*k2 + 30*delta^2*ep^3*K^2*k1^2*k2 - 
         8*ep^4*K^2*k1^2*k2 - 16*delta*ep^4*K^2*k1^2*k2 - 
         20*delta^2*ep^4*K^2*k1^2*k2 - 6*k1^4*k2 + 10*ep*k1^4*k2 - 
         3*delta*ep*k1^4*k2 + 8*ep^2*k1^4*k2 + 20*delta*ep^2*k1^4*k2 + 
         3*delta^2*ep^2*k1^4*k2 - 20*ep^3*k1^4*k2 - 30*delta*ep^3*k1^4*k2 - 
         8*delta^2*ep^3*k1^4*k2 + 8*ep^4*k1^4*k2 + 12*delta*ep^4*k1^4*k2 + 
         4*delta^2*ep^4*k1^4*k2 - 2*K^2*k1*k2^2 + 10*ep*K^2*k1*k2^2 + 
         3*delta*ep*K^2*k1*k2^2 - 16*ep^2*K^2*k1*k2^2 - 12*delta*ep^2*K^2*k1*
          k2^2 + 5*delta^2*ep^2*K^2*k1*k2^2 + 8*ep^3*K^2*k1*k2^2 + 
         6*delta*ep^3*K^2*k1*k2^2 - 16*delta^2*ep^3*K^2*k1*k2^2 + 
         4*delta*ep^4*K^2*k1*k2^2 + 12*delta^2*ep^4*K^2*k1*k2^2 + 
         6*k1^3*k2^2 - 22*ep*k1^3*k2^2 + 6*delta*ep*k1^3*k2^2 + 
         24*ep^2*k1^3*k2^2 - 16*delta*ep^2*k1^3*k2^2 - 8*ep^3*k1^3*k2^2 + 
         14*delta*ep^3*k1^3*k2^2 - 4*delta*ep^4*k1^3*k2^2 - 
         3*delta*ep*k1^2*k2^3 + 8*delta*ep^2*k1^2*k2^3 - 
         3*delta^2*ep^2*k1^2*k2^3 - 4*delta*ep^3*k1^2*k2^3 + 
         8*delta^2*ep^3*k1^2*k2^3 - 4*delta^2*ep^4*k1^2*k2^3)*
        BTop[0, 0, 0, 0])/((-1 + ep)*ep*(1 + delta*ep)*K^2*(K^2 - k1^2)*
        (k1 - k2)*(K^2 - k1*k2)) - (2*(6*ep^2*K^6 + 6*delta*ep^2*K^6 - 
         4*ep^3*K^6 + 8*delta*ep^3*K^6 + 12*delta^2*ep^3*K^6 - 
         8*delta*ep^4*K^6 - 8*delta^2*ep^4*K^6 + K^4*k1^2 - 10*ep*K^4*k1^2 - 
         3*delta*ep*K^4*k1^2 + 14*ep^2*K^4*k1^2 - 8*delta*ep^2*K^4*k1^2 - 
         4*delta^2*ep^2*K^4*k1^2 - 4*ep^3*K^4*k1^2 + 12*delta*ep^3*K^4*k1^2 - 
         4*delta^2*ep^3*K^4*k1^2 + 8*delta^2*ep^4*K^4*k1^2 - 3*K^2*k1^4 + 
         14*ep*K^2*k1^4 - 20*ep^2*K^2*k1^4 + 6*delta*ep^2*K^2*k1^4 + 
         3*delta^2*ep^2*K^2*k1^4 + 8*ep^3*K^2*k1^4 - 16*delta*ep^3*K^2*k1^4 - 
         8*delta^2*ep^3*K^2*k1^4 + 8*delta*ep^4*K^2*k1^4 + 
         4*delta^2*ep^4*K^2*k1^4 - K^4*k1*k2 + 16*ep*K^4*k1*k2 + 
         3*delta*ep*K^4*k1*k2 - 48*ep^2*K^4*k1*k2 - 4*delta*ep^2*K^4*k1*k2 + 
         4*delta^2*ep^2*K^4*k1*k2 + 36*ep^3*K^4*k1*k2 - 16*delta*ep^3*K^4*k1*
          k2 - 8*delta^2*ep^3*K^4*k1*k2 - 8*ep^4*K^4*k1*k2 + 
         8*delta*ep^4*K^4*k1*k2 + 3*K^2*k1^3*k2 - 20*ep*K^2*k1^3*k2 - 
         6*delta*ep*K^2*k1^3*k2 + 48*ep^2*K^2*k1^3*k2 + 
         16*delta*ep^2*K^2*k1^3*k2 - 9*delta^2*ep^2*K^2*k1^3*k2 - 
         36*ep^3*K^2*k1^3*k2 + 4*delta*ep^3*K^2*k1^3*k2 + 
         24*delta^2*ep^3*K^2*k1^3*k2 + 8*ep^4*K^2*k1^3*k2 - 
         8*delta*ep^4*K^2*k1^3*k2 - 12*delta^2*ep^4*K^2*k1^3*k2 - 
         3*K^2*k1^2*k2^2 - 4*ep*K^2*k1^2*k2^2 + 6*delta*ep*K^2*k1^2*k2^2 + 
         22*ep^2*K^2*k1^2*k2^2 - 10*delta*ep^2*K^2*k1^2*k2^2 + 
         9*delta^2*ep^2*K^2*k1^2*k2^2 - 24*ep^3*K^2*k1^2*k2^2 - 
         8*delta*ep^3*K^2*k1^2*k2^2 - 24*delta^2*ep^3*K^2*k1^2*k2^2 + 
         8*ep^4*K^2*k1^2*k2^2 + 8*delta*ep^4*K^2*k1^2*k2^2 + 
         12*delta^2*ep^4*K^2*k1^2*k2^2 + 9*k1^4*k2^2 - 12*ep*k1^4*k2^2 + 
         9*delta*ep*k1^4*k2^2 - 14*ep^2*k1^4*k2^2 - 30*delta*ep^2*k1^4*k2^2 + 
         24*ep^3*k1^4*k2^2 + 28*delta*ep^3*k1^4*k2^2 - 8*ep^4*k1^4*k2^2 - 
         8*delta*ep^4*k1^4*k2^2 + 3*K^2*k1*k2^3 - 14*ep*K^2*k1*k2^3 + 
         20*ep^2*K^2*k1*k2^3 - 6*delta*ep^2*K^2*k1*k2^3 - 
         3*delta^2*ep^2*K^2*k1*k2^3 - 8*ep^3*K^2*k1*k2^3 + 
         16*delta*ep^3*K^2*k1*k2^3 + 8*delta^2*ep^3*K^2*k1*k2^3 - 
         8*delta*ep^4*K^2*k1*k2^3 - 4*delta^2*ep^4*K^2*k1*k2^3 - 
         9*k1^3*k2^3 + 30*ep*k1^3*k2^3 - 9*delta*ep*k1^3*k2^3 - 
         28*ep^2*k1^3*k2^3 + 30*delta*ep^2*k1^3*k2^3 + 8*ep^3*k1^3*k2^3 - 
         28*delta*ep^3*k1^3*k2^3 + 8*delta*ep^4*k1^3*k2^3)*BTop[0, 0, 0, 1])/
       (ep*(-3 + 2*ep)*(1 + delta*ep)*K^2*(-K^2 + k1^2)*(k1 - k2)*
        (-K^2 + k1*k2)) + (2*(ep*K^2 + delta*ep*K^2 + ep*k1*k2)*
        BTop[0, 0, 0, 2])/(K^2 - k1*k2) + 
      ((-(K^2*k1) + k1*k2^2)*BTop[0, 0, 0, 3])/(K^2 - k1*k2) + 
      ((-(K^2*k1) - delta*ep*K^2*k1 + 2*ep*K^2*k2 + delta*ep*K^2*k2 + 
         k1*k2^2 - 2*ep*k1*k2^2)*BTop[0, 0, 1, 2])/(K^2 - k1*k2), 
     (2*(3*ep^2*K^4 + 3*delta*ep^2*K^4 - 2*ep^3*K^4 + 4*delta*ep^3*K^4 + 
         6*delta^2*ep^3*K^4 - 4*delta*ep^4*K^4 - 4*delta^2*ep^4*K^4 + 
         K^2*k1*k2 + ep*K^2*k1*k2 + 3*delta*ep*K^2*k1*k2 - 5*ep^2*K^2*k1*k2 + 
         2*delta^2*ep^2*K^2*k1*k2 + 2*ep^3*K^2*k1*k2 - 10*delta*ep^3*K^2*k1*
          k2 - 4*delta^2*ep^3*K^2*k1*k2 + 4*delta*ep^4*K^2*k1*k2 - K^2*k2^2 + 
         2*ep*K^2*k2^2 - 3*delta*ep*K^2*k2^2 - 3*ep^2*K^2*k2^2 + 
         3*delta*ep^2*K^2*k2^2 - 2*delta^2*ep^2*K^2*k2^2 + 2*ep^3*K^2*k2^2 - 
         4*delta*ep^3*K^2*k2^2 - 2*delta^2*ep^3*K^2*k2^2 + 
         4*delta*ep^4*K^2*k2^2 + 4*delta^2*ep^4*K^2*k2^2 - 3*ep*k1*k2^3 + 
         5*ep^2*k1*k2^3 - 6*delta*ep^2*k1*k2^3 - 2*ep^3*k1*k2^3 + 
         10*delta*ep^3*k1*k2^3 - 4*delta*ep^4*k1*k2^3)*BDelta[0, 1, 1])/
       (ep*(-3 + 2*ep)*(1 + delta*ep)*(k1 - k2)*(-K^2 + k1*k2)*
        (-K^2 + k2^2)) + ((-2*ep*K^2 - 2*delta*ep*K^2 - k1*k2 + 2*ep*k1*k2)*
        BDelta[0, 1, 2])/(K^2 - k1*k2) - 
      (4*(6*delta*ep^2*K^4 + 6*delta^2*ep^2*K^4 - 10*delta*ep^3*K^4 - 
         16*delta^2*ep^3*K^4 - 6*delta^3*ep^3*K^4 + 4*delta*ep^4*K^4 + 
         8*delta^2*ep^4*K^4 + 4*delta^3*ep^4*K^4 - delta*K^2*k1*k2 + 
         11*delta*ep*K^2*k1*k2 - 24*delta*ep^2*K^2*k1*k2 - 
         5*delta^2*ep^2*K^2*k1*k2 + delta^3*ep^2*K^2*k1*k2 + 
         18*delta*ep^3*K^2*k1*k2 + 6*delta^2*ep^3*K^2*k1*k2 - 
         4*delta^3*ep^3*K^2*k1*k2 - 4*delta*ep^4*K^2*k1*k2 + 
         4*delta^3*ep^4*K^2*k1*k2 + delta*K^2*k2^2 - 5*delta*ep*K^2*k2^2 + 
         2*delta*ep^2*K^2*k2^2 - 7*delta^2*ep^2*K^2*k2^2 - 
         delta^3*ep^2*K^2*k2^2 + 6*delta*ep^3*K^2*k2^2 + 
         20*delta^2*ep^3*K^2*k2^2 + 10*delta^3*ep^3*K^2*k2^2 - 
         4*delta*ep^4*K^2*k2^2 - 12*delta^2*ep^4*K^2*k2^2 - 
         8*delta^3*ep^4*K^2*k2^2 + 3*delta*k1^2*k2^2 - 11*delta*ep*k1^2*
          k2^2 + 12*delta*ep^2*k1^2*k2^2 - 3*delta^2*ep^2*k1^2*k2^2 - 
         3*delta^3*ep^2*k1^2*k2^2 - 4*delta*ep^3*k1^2*k2^2 + 
         8*delta^2*ep^3*k1^2*k2^2 + 8*delta^3*ep^3*k1^2*k2^2 - 
         4*delta^2*ep^4*k1^2*k2^2 - 4*delta^3*ep^4*k1^2*k2^2 - 
         3*delta*k1*k2^3 + 5*delta*ep*k1*k2^3 + 4*delta*ep^2*k1*k2^3 + 
         9*delta^2*ep^2*k1*k2^3 + 3*delta^3*ep^2*k1*k2^3 - 
         10*delta*ep^3*k1*k2^3 - 18*delta^2*ep^3*k1*k2^3 - 
         8*delta^3*ep^3*k1*k2^3 + 4*delta*ep^4*k1*k2^3 + 
         8*delta^2*ep^4*k1*k2^3 + 4*delta^3*ep^4*k1*k2^3)*BTop[0, -1, 0, 0])/
       ((-1 + ep)*(1 + delta*ep)*K^2*(k1 - k2)*(K^2 - k1*k2)*(K^2 - k2^2)) + 
      (2*(12*ep^2*K^4*k1 + 12*delta*ep^2*K^4*k1 - 20*ep^3*K^4*k1 - 
         26*delta*ep^3*K^4*k1 - 6*delta^2*ep^3*K^4*k1 + 8*ep^4*K^4*k1 + 
         12*delta*ep^4*K^4*k1 + 4*delta^2*ep^4*K^4*k1 - 6*delta*ep^3*K^4*k2 - 
         6*delta^2*ep^3*K^4*k2 + 4*delta*ep^4*K^4*k2 + 4*delta^2*ep^4*K^4*
          k2 + 12*ep*K^2*k1^2*k2 - 3*delta*ep*K^2*k1^2*k2 - 
         32*ep^2*K^2*k1^2*k2 + 2*delta*ep^2*K^2*k1^2*k2 - 
         3*delta^2*ep^2*K^2*k1^2*k2 + 28*ep^3*K^2*k1^2*k2 + 
         6*delta*ep^3*K^2*k1^2*k2 + 8*delta^2*ep^3*K^2*k1^2*k2 - 
         8*ep^4*K^2*k1^2*k2 - 4*delta*ep^4*K^2*k1^2*k2 - 
         4*delta^2*ep^4*K^2*k1^2*k2 - 2*K^2*k1*k2^2 + 10*ep*K^2*k1*k2^2 + 
         6*delta*ep*K^2*k1*k2^2 - 28*ep^2*K^2*k1*k2^2 - 32*delta*ep^2*K^2*k1*
          k2^2 + 8*delta^2*ep^2*K^2*k1*k2^2 + 28*ep^3*K^2*k1*k2^2 + 
         36*delta*ep^3*K^2*k1*k2^2 - 18*delta^2*ep^3*K^2*k1*k2^2 - 
         8*ep^4*K^2*k1*k2^2 - 8*delta*ep^4*K^2*k1*k2^2 + 
         12*delta^2*ep^4*K^2*k1*k2^2 + 6*k1^3*k2^2 - 22*ep*k1^3*k2^2 + 
         3*delta*ep*k1^3*k2^2 + 24*ep^2*k1^3*k2^2 - 14*delta*ep^2*k1^3*k2^2 - 
         3*delta^2*ep^2*k1^3*k2^2 - 8*ep^3*k1^3*k2^2 + 20*delta*ep^3*k1^3*
          k2^2 + 8*delta^2*ep^3*k1^3*k2^2 - 8*delta*ep^4*k1^3*k2^2 - 
         4*delta^2*ep^4*k1^3*k2^2 + 2*K^2*k2^3 - 10*ep*K^2*k2^3 - 
         3*delta*ep*K^2*k2^3 + 16*ep^2*K^2*k2^3 + 6*delta*ep^2*K^2*k2^3 - 
         5*delta^2*ep^2*K^2*k2^3 - 8*ep^3*K^2*k2^3 + 10*delta*ep^3*K^2*k2^3 + 
         22*delta^2*ep^3*K^2*k2^3 - 12*delta*ep^4*K^2*k2^3 - 
         16*delta^2*ep^4*K^2*k2^3 - 6*k1^2*k2^3 + 10*ep*k1^2*k2^3 - 
         6*delta*ep*k1^2*k2^3 + 8*ep^2*k1^2*k2^3 + 28*delta*ep^2*k1^2*k2^3 - 
         20*ep^3*k1^2*k2^3 - 34*delta*ep^3*k1^2*k2^3 + 8*ep^4*k1^2*k2^3 + 
         12*delta*ep^4*k1^2*k2^3 + 3*delta*ep*k1*k2^4 - 
         2*delta*ep^2*k1*k2^4 + 3*delta^2*ep^2*k1*k2^4 - 
         6*delta*ep^3*k1*k2^4 - 8*delta^2*ep^3*k1*k2^4 + 
         4*delta*ep^4*k1*k2^4 + 4*delta^2*ep^4*k1*k2^4)*BTop[0, 0, 0, 0])/
       ((-1 + ep)*ep*(1 + delta*ep)*K^2*(k1 - k2)*(K^2 - k1*k2)*
        (K^2 - k2^2)) + (2*(-6*ep^2*K^6 - 6*delta*ep^2*K^6 + 4*ep^3*K^6 - 
         8*delta*ep^3*K^6 - 12*delta^2*ep^3*K^6 + 8*delta*ep^4*K^6 + 
         8*delta^2*ep^4*K^6 + K^4*k1*k2 - 16*ep*K^4*k1*k2 - 
         3*delta*ep*K^4*k1*k2 + 48*ep^2*K^4*k1*k2 + 4*delta*ep^2*K^4*k1*k2 - 
         4*delta^2*ep^2*K^4*k1*k2 - 36*ep^3*K^4*k1*k2 + 16*delta*ep^3*K^4*k1*
          k2 + 8*delta^2*ep^3*K^4*k1*k2 + 8*ep^4*K^4*k1*k2 - 
         8*delta*ep^4*K^4*k1*k2 - 3*K^2*k1^3*k2 + 14*ep*K^2*k1^3*k2 - 
         20*ep^2*K^2*k1^3*k2 + 6*delta*ep^2*K^2*k1^3*k2 + 
         3*delta^2*ep^2*K^2*k1^3*k2 + 8*ep^3*K^2*k1^3*k2 - 
         16*delta*ep^3*K^2*k1^3*k2 - 8*delta^2*ep^3*K^2*k1^3*k2 + 
         8*delta*ep^4*K^2*k1^3*k2 + 4*delta^2*ep^4*K^2*k1^3*k2 - K^4*k2^2 + 
         10*ep*K^4*k2^2 + 3*delta*ep*K^4*k2^2 - 14*ep^2*K^4*k2^2 + 
         8*delta*ep^2*K^4*k2^2 + 4*delta^2*ep^2*K^4*k2^2 + 4*ep^3*K^4*k2^2 - 
         12*delta*ep^3*K^4*k2^2 + 4*delta^2*ep^3*K^4*k2^2 - 
         8*delta^2*ep^4*K^4*k2^2 + 3*K^2*k1^2*k2^2 + 4*ep*K^2*k1^2*k2^2 - 
         6*delta*ep*K^2*k1^2*k2^2 - 22*ep^2*K^2*k1^2*k2^2 + 
         10*delta*ep^2*K^2*k1^2*k2^2 - 9*delta^2*ep^2*K^2*k1^2*k2^2 + 
         24*ep^3*K^2*k1^2*k2^2 + 8*delta*ep^3*K^2*k1^2*k2^2 + 
         24*delta^2*ep^3*K^2*k1^2*k2^2 - 8*ep^4*K^2*k1^2*k2^2 - 
         8*delta*ep^4*K^2*k1^2*k2^2 - 12*delta^2*ep^4*K^2*k1^2*k2^2 - 
         3*K^2*k1*k2^3 + 20*ep*K^2*k1*k2^3 + 6*delta*ep*K^2*k1*k2^3 - 
         48*ep^2*K^2*k1*k2^3 - 16*delta*ep^2*K^2*k1*k2^3 + 
         9*delta^2*ep^2*K^2*k1*k2^3 + 36*ep^3*K^2*k1*k2^3 - 
         4*delta*ep^3*K^2*k1*k2^3 - 24*delta^2*ep^3*K^2*k1*k2^3 - 
         8*ep^4*K^2*k1*k2^3 + 8*delta*ep^4*K^2*k1*k2^3 + 
         12*delta^2*ep^4*K^2*k1*k2^3 + 9*k1^3*k2^3 - 30*ep*k1^3*k2^3 + 
         9*delta*ep*k1^3*k2^3 + 28*ep^2*k1^3*k2^3 - 30*delta*ep^2*k1^3*k2^3 - 
         8*ep^3*k1^3*k2^3 + 28*delta*ep^3*k1^3*k2^3 - 8*delta*ep^4*k1^3*
          k2^3 + 3*K^2*k2^4 - 14*ep*K^2*k2^4 + 20*ep^2*K^2*k2^4 - 
         6*delta*ep^2*K^2*k2^4 - 3*delta^2*ep^2*K^2*k2^4 - 8*ep^3*K^2*k2^4 + 
         16*delta*ep^3*K^2*k2^4 + 8*delta^2*ep^3*K^2*k2^4 - 
         8*delta*ep^4*K^2*k2^4 - 4*delta^2*ep^4*K^2*k2^4 - 9*k1^2*k2^4 + 
         12*ep*k1^2*k2^4 - 9*delta*ep*k1^2*k2^4 + 14*ep^2*k1^2*k2^4 + 
         30*delta*ep^2*k1^2*k2^4 - 24*ep^3*k1^2*k2^4 - 28*delta*ep^3*k1^2*
          k2^4 + 8*ep^4*k1^2*k2^4 + 8*delta*ep^4*k1^2*k2^4)*BTop[0, 0, 0, 1])/
       (ep*(-3 + 2*ep)*(1 + delta*ep)*K^2*(k1 - k2)*(-K^2 + k1*k2)*
        (-K^2 + k2^2)) + (2*(ep*K^2 + delta*ep*K^2 + ep*k1*k2)*
        BTop[0, 0, 0, 2])/(K^2 - k1*k2) + 
      ((K^2*k2 - k1^2*k2)*BTop[0, 0, 0, 3])/(K^2 - k1*k2) + 
      ((-2*ep*K^2*k1 - delta*ep*K^2*k1 + K^2*k2 + delta*ep*K^2*k2 - k1^2*k2 + 
         2*ep*k1^2*k2)*BTop[0, 0, 1, 2])/(K^2 - k1*k2), 
     ((-4*K^2 - 5*delta*K^2 - 4*ep*K^2 - 6*delta*ep*K^2 - 6*delta^2*ep*K^2 + 
         8*ep^2*K^2 - 14*delta^2*ep^2*K^2 - 4*delta^3*ep^2*K^2 - 
         8*delta*ep^3*K^2 + 4*delta^2*ep^3*K^2 - 4*delta^3*ep^3*K^2 + 
         16*delta*ep^4*K^2 + 16*delta^2*ep^4*K^2 + 8*delta^3*ep^4*K^2 + 
         3*delta*k1*k2 - 8*delta*ep*k1*k2 - 8*delta*ep^2*k1*k2 + 
         32*delta*ep^3*k1*k2 - 16*delta*ep^4*k1*k2)*BDelta[0, 1, 1])/
       (ep*(-3 + 2*ep)*(1 + delta*ep)*K*(K^2 - k1*k2)) + 
      ((K^2*k1 + delta*K^2*k1 + 4*ep*K^2*k1 + 4*delta*ep*K^2*k1 + 
         2*delta^2*ep*K^2*k1 - K^2*k2 - delta*K^2*k2 - 4*ep*K^2*k2 - 
         4*delta*ep*K^2*k2 - 2*delta^2*ep*K^2*k2 + k1^2*k2 - 4*ep*k1^2*k2 - 
         k1*k2^2 + 4*ep*k1*k2^2)*BDelta[0, 1, 2])/(K*(K^2 - k1*k2)) + 
      (4*(-2*delta*K^2 - delta^2*K^2 + 10*delta*ep*K^2 + 11*delta^2*ep*K^2 + 
         3*delta^3*ep*K^2 + 8*delta*ep^2*K^2 - 4*delta^2*ep^2*K^2 - 
         8*delta^3*ep^2*K^2 - 2*delta^4*ep^2*K^2 - 32*delta*ep^3*K^2 - 
         44*delta^2*ep^3*K^2 - 18*delta^3*ep^3*K^2 - 2*delta^4*ep^3*K^2 + 
         16*delta*ep^4*K^2 + 32*delta^2*ep^4*K^2 + 20*delta^3*ep^4*K^2 + 
         4*delta^4*ep^4*K^2 + 6*delta*k1*k2 + 3*delta^2*k1*k2 - 
         10*delta*ep*k1*k2 - 11*delta^2*ep*k1*k2 - 3*delta^3*ep*k1*k2 - 
         20*delta*ep^2*k1*k2 - 6*delta^2*ep^2*k1*k2 + 2*delta^3*ep^2*k1*k2 + 
         40*delta*ep^3*k1*k2 + 44*delta^2*ep^3*k1*k2 + 12*delta^3*ep^3*k1*
          k2 - 16*delta*ep^4*k1*k2 - 24*delta^2*ep^4*k1*k2 - 
         8*delta^3*ep^4*k1*k2)*BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*
        K^3*(K^2 - k1*k2)) + (2*(-6*delta*ep*K^2*k1 - 3*delta^2*ep*K^2*k1 - 
         48*ep^2*K^2*k1 - 20*delta*ep^2*K^2*k1 + 14*delta^2*ep^2*K^2*k1 + 
         6*delta^3*ep^2*K^2*k1 + 80*ep^3*K^2*k1 + 64*delta*ep^3*K^2*k1 - 
         8*delta^2*ep^3*K^2*k1 - 10*delta^3*ep^3*K^2*k1 - 32*ep^4*K^2*k1 - 
         32*delta*ep^4*K^2*k1 + 4*delta^3*ep^4*K^2*k1 + 4*K^2*k2 + 
         2*delta*K^2*k2 - 20*ep*K^2*k2 - 16*delta*ep*K^2*k2 - 
         3*delta^2*ep*K^2*k2 + 32*ep^2*K^2*k2 + 28*delta*ep^2*K^2*k2 + 
         2*delta^2*ep^2*K^2*k2 - 2*delta^3*ep^2*K^2*k2 - 16*ep^3*K^2*k2 + 
         24*delta*ep^3*K^2*k2 + 44*delta^2*ep^3*K^2*k2 + 
         14*delta^3*ep^3*K^2*k2 - 32*delta*ep^4*K^2*k2 - 
         40*delta^2*ep^4*K^2*k2 - 12*delta^3*ep^4*K^2*k2 - 12*k1^2*k2 - 
         6*delta*k1^2*k2 + 20*ep*k1^2*k2 + 16*delta*ep*k1^2*k2 + 
         3*delta^2*ep*k1^2*k2 + 40*ep^2*k1^2*k2 + 16*delta*ep^2*k1^2*k2 - 
         2*delta^2*ep^2*k1^2*k2 - 80*ep^3*k1^2*k2 - 64*delta*ep^3*k1^2*k2 - 
         12*delta^2*ep^3*k1^2*k2 + 32*ep^4*k1^2*k2 + 32*delta*ep^4*k1^2*k2 + 
         8*delta^2*ep^4*k1^2*k2 + 6*delta*ep*k1*k2^2 + 3*delta^2*ep*k1*k2^2 - 
         4*delta*ep^2*k1*k2^2 - 2*delta^2*ep^2*k1*k2^2 - 
         24*delta*ep^3*k1*k2^2 - 12*delta^2*ep^3*k1*k2^2 + 
         16*delta*ep^4*k1*k2^2 + 8*delta^2*ep^4*k1*k2^2)*BTop[0, 0, 0, 0])/
       ((-1 + ep)*ep*(1 + delta*ep)*K^3*(K^2 - k1*k2)) - 
      (2*(2*K^4 + delta*K^4 - 32*ep*K^4 - 28*delta*ep*K^4 + 48*ep^2*K^4 + 
         12*delta*ep^2*K^4 - 42*delta^2*ep^2*K^4 - 4*delta^3*ep^2*K^4 - 
         16*ep^3*K^4 + 16*delta*ep^3*K^4 + 44*delta^2*ep^3*K^4 - 
         4*delta^3*ep^3*K^4 + 8*delta^3*ep^4*K^4 - 6*K^2*k1^2 - 
         3*delta*K^2*k1^2 + 28*ep*K^2*k1^2 + 14*delta*ep*K^2*k1^2 - 
         40*ep^2*K^2*k1^2 - 8*delta*ep^2*K^2*k1^2 + 12*delta^2*ep^2*K^2*
          k1^2 + 3*delta^3*ep^2*K^2*k1^2 + 16*ep^3*K^2*k1^2 - 
         24*delta*ep^3*K^2*k1^2 - 32*delta^2*ep^3*K^2*k1^2 - 
         8*delta^3*ep^3*K^2*k1^2 + 16*delta*ep^4*K^2*k1^2 + 
         16*delta^2*ep^4*K^2*k1^2 + 4*delta^3*ep^4*K^2*k1^2 + 
         12*delta*ep*K^2*k1*k2 + 72*ep^2*K^2*k1*k2 + 16*delta*ep^2*K^2*k1*
          k2 + 6*delta^2*ep^2*K^2*k1*k2 - 6*delta^3*ep^2*K^2*k1*k2 - 
         96*ep^3*K^2*k1*k2 - 16*delta*ep^3*K^2*k1*k2 + 8*delta^2*ep^3*K^2*k1*
          k2 + 16*delta^3*ep^3*K^2*k1*k2 + 32*ep^4*K^2*k1*k2 - 
         8*delta^2*ep^4*K^2*k1*k2 - 8*delta^3*ep^4*K^2*k1*k2 - 6*K^2*k2^2 - 
         3*delta*K^2*k2^2 + 28*ep*K^2*k2^2 + 14*delta*ep*K^2*k2^2 - 
         40*ep^2*K^2*k2^2 - 8*delta*ep^2*K^2*k2^2 + 12*delta^2*ep^2*K^2*
          k2^2 + 3*delta^3*ep^2*K^2*k2^2 + 16*ep^3*K^2*k2^2 - 
         24*delta*ep^3*K^2*k2^2 - 32*delta^2*ep^3*K^2*k2^2 - 
         8*delta^3*ep^3*K^2*k2^2 + 16*delta*ep^4*K^2*k2^2 + 
         16*delta^2*ep^4*K^2*k2^2 + 4*delta^3*ep^4*K^2*k2^2 + 18*k1^2*k2^2 + 
         9*delta*k1^2*k2^2 - 24*ep*k1^2*k2^2 - 12*delta*ep*k1^2*k2^2 - 
         64*ep^2*k1^2*k2^2 - 32*delta*ep^2*k1^2*k2^2 + 96*ep^3*k1^2*k2^2 + 
         48*delta*ep^3*k1^2*k2^2 - 32*ep^4*k1^2*k2^2 - 16*delta*ep^4*k1^2*
          k2^2)*BTop[0, 0, 0, 1])/(ep*(-3 + 2*ep)*(1 + delta*ep)*K^3*
        (K^2 - k1*k2)) - (2*K*(4*ep*k1 + 4*delta*ep*k1 + delta^2*ep*k1 - 
         4*ep*k2 - 4*delta*ep*k2 - delta^2*ep*k2)*BTop[0, 0, 0, 2])/
       (K^2 - k1*k2) + ((-2*K^4 - 2*delta*K^4 + 2*K^2*k1^2 + delta*K^2*k1^2 + 
         2*K^2*k2^2 + delta*K^2*k2^2 - 2*k1^2*k2^2)*BTop[0, 0, 0, 3])/
       (K*(K^2 - k1*k2)) + ((-2*K^4 - 2*delta*K^4 + 2*K^2*k1^2 + 
         delta*K^2*k1^2 + 2*delta*ep*K^2*k1^2 + delta^2*ep*K^2*k1^2 - 
         8*ep*K^2*k1*k2 - 4*delta*ep*K^2*k1*k2 - 2*delta^2*ep*K^2*k1*k2 + 
         2*K^2*k2^2 + delta*K^2*k2^2 + 2*delta*ep*K^2*k2^2 + 
         delta^2*ep*K^2*k2^2 - 2*k1^2*k2^2 + 8*ep*k1^2*k2^2)*
        BTop[0, 0, 1, 2])/(K*(K^2 - k1*k2)), 
     (-4*(ep + delta*ep + 2*delta*ep^2 + 2*delta^2*ep^2)*BDelta[0, 1, 1])/
       ((1 + delta*ep)*(k1 - k2)) - 4*(ep + delta*ep)*BDelta[0, 1, 2] + 
      (ep*k1 - ep*k2)*BDelta[0, 2, 2] - 
      (16*(3*delta*ep^2 + 3*delta^2*ep^2 - 5*delta*ep^3 - 8*delta^2*ep^3 - 
         3*delta^3*ep^3 + 2*delta*ep^4 + 4*delta^2*ep^4 + 2*delta^3*ep^4)*
        BTop[0, -1, 0, 0])/((-1 + ep)*(1 + delta*ep)*K^2*(k1 - k2)) + 
      (8*(6*ep*k1 + 6*delta*ep*k1 - 10*ep^2*k1 - 13*delta*ep^2*k1 - 
         3*delta^2*ep^2*k1 + 4*ep^3*k1 + 6*delta*ep^3*k1 + 
         2*delta^2*ep^3*k1 - 3*delta*ep^2*k2 - 3*delta^2*ep^2*k2 + 
         2*delta*ep^3*k2 + 2*delta^2*ep^3*k2)*BTop[0, 0, 0, 0])/
       ((-1 + ep)*(1 + delta*ep)*K^2*(k1 - k2)) + 
      (8*(ep*K^2 + delta*ep*K^2 + 2*delta*ep^2*K^2 + 2*delta^2*ep^2*K^2 - 
         3*ep*k1*k2 - 3*delta*ep*k1*k2 + 2*ep^2*k1*k2 + 2*delta*ep^2*k1*k2)*
        BTop[0, 0, 0, 1])/((1 + delta*ep)*K^2*(k1 - k2)) + 
      4*(ep + delta*ep)*BTop[0, 0, 0, 2] - 
      2*(2*ep*k1 + delta*ep*k1 - 2*ep*k2 - delta*ep*k2)*BTop[0, 0, 1, 2] - 
      2*ep*k1*k2*BTop[0, 0, 2, 2]}|>, "ShortCandidates" -> 
  {((1 - 2*ep)^2*(k1 + k2)*BDelta[0, 1, 1])/(ep^2*K), 
   ((-1 + 4*ep)*(k1 + k2)*BDelta[0, 1, 2])/ep, K*(k1 + k2)*BDelta[0, 2, 2], 
   delta^2*ep*K*(-BTop[-1, -1, 1, 3] - BTop[-1, 0, 1, 2] + 
     BTop[0, -1, 1, 2]), 2*delta*(-1 + 2*ep)*BTop[0, -1, 1, 1], 
   2*delta*(-1 + 2*ep)*BTop[-1, 0, 1, 1], -(delta*ep*K*BTop[0, -1, 1, 2]), 
   delta*ep*K*BTop[-1, 0, 1, 2], delta^2*ep*(-BTop[-1, -1, 0, 3] + 
     (-1 + 4*ep)*BTop[-1, -1, 1, 2]), delta^2*ep^2*K*BTop[-1, -1, 2, 2]}, 
 "ShortChecks" -> {True, True, True, True, True, True, True, True, True, 
   True}, "CommonDegree" -> -2*ep - 2*delta*ep, 
 "Checks" -> <|"DerivativeAgreement" -> <|k1 -> True, k2 -> True, 
     K -> True|>, "StrictEpsilon" -> <|k1 -> True, k2 -> True, K -> True|>, 
   "Euler" -> True, "Flatness" -> <|"{k1, k2}" -> True, "{k1, K}" -> True, 
     "{k2, K}" -> True|>|>|>
