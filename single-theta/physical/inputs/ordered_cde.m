<|"Regulators" -> {d -> 3 - 2*ep, rho1 -> delta*ep, rho2 -> delta*ep}, 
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
   delta^2*ep^2*K*BTop[-1, -1, 2, 2]}, "ShortCandidates" -> 
  {((1 - 2*ep)^2*(k1 + k2)*BDelta[0, 1, 1])/(ep^2*K), 
   ((-1 + 4*ep)*(k1 + k2)*BDelta[0, 1, 2])/ep, K*(k1 + k2)*BDelta[0, 2, 2], 
   delta^2*ep*K*(-BTop[-1, -1, 1, 3] - BTop[-1, 0, 1, 2] + 
     BTop[0, -1, 1, 2]), 2*delta*(-1 + 2*ep)*BTop[0, -1, 1, 1], 
   2*delta*(-1 + 2*ep)*BTop[-1, 0, 1, 1], -(delta*ep*K*BTop[0, -1, 1, 2]), 
   delta*ep*K*BTop[-1, 0, 1, 2], delta^2*ep*(-BTop[-1, -1, 0, 3] + 
     (-1 + 4*ep)*BTop[-1, -1, 1, 2]), delta^2*ep^2*K*BTop[-1, -1, 2, 2]}, 
 "ShortChecks" -> {True, True, True, True, True, True, True, True, True, 
   True}, "ScaleRemovalFactor" -> K^(2*ep + 2*delta*ep), 
 "ThreeScaleMatrices" -> 
  <|k1 -> {{(-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, (-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, (-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0}, 
     {-1/2*(delta*ep*k1)/(-K^2 + k1^2), 0, 0, -((delta*ep*k1)/(-K^2 + k1^2)), 
      ((2*delta*ep + delta^2*ep)*K)/(2*(K^2 - k1^2)), 
      -1/2*(delta^2*ep*K)/(K^2 - k1^2), 0, 0, 0, 0}, 
     {(ep*K)/(K^2 - k1^2), 0, 0, (2*ep*K)/(K^2 - k1^2), 
      (-(delta*ep*K^2) + 2*ep*k1^2 + 2*delta*ep*k1^2 + 2*ep*k1*k2 + 
        delta*ep*k1*k2)/((K^2 - k1^2)*(k1 + k2)), 
      (-(delta*ep*K^2) - delta*ep*k1*k2)/((K^2 - k1^2)*(k1 + k2)), 0, 0, 0, 
      0}, {0, 0, 0, 0, -((delta*ep)/(k1 + k2)), -((delta*ep)/(k1 + k2)), 0, 
      0, 0, 0}, {0, -1/2*(ep*K)/(K^2 - k1^2), 0, 0, 
      -1/2*((-2*ep + delta*ep)*K)/(K^2 - k1^2), 
      (delta*ep*K)/(2*(K^2 - k1^2)), (-(delta*ep*K^2) + 4*ep*k1^2 + 
        2*delta*ep*k1^2 + 4*ep*k1*k2 + delta*ep*k1*k2)/
       ((K^2 - k1^2)*(k1 + k2)), (delta*ep*K^2 + delta*ep*k1*k2)/
       ((K^2 - k1^2)*(k1 + k2)), (ep*K)/(K^2 - k1^2), 0}, 
     {0, 0, 0, 0, 0, 0, (delta*ep)/(k1 + k2), -((delta*ep)/(k1 + k2)), 0, 0}, 
     {(delta*ep*K)/(2*(K^2 - k1^2)), (delta*ep*k1)/(2*(-K^2 + k1^2)), 0, 
      (delta*ep*K)/(K^2 - k1^2), (-2*delta*ep*k1)/(-K^2 + k1^2), 0, 
      ((4*delta*ep + delta^2*ep)*K)/(K^2 - k1^2), 
      (delta^2*ep*K)/(K^2 - k1^2), -((delta*ep*k1)/(-K^2 + k1^2)), 0}, 
     {0, 0, (delta*ep)/(2*k1), 0, 0, 0, (2*delta*ep)/k1, 0, 0, 
      -((delta*ep)/k1)}}, k2 -> {{(-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 
      0, 0, 0}, {0, (-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, (-2*delta*ep)/(k1 + k2), 0, 0, 0, 0, 0, 0, 0}, 
     {(delta*ep*k2)/(2*(-K^2 + k2^2)), 0, 0, -((delta*ep*k2)/(-K^2 + k2^2)), 
      -1/2*(delta^2*ep*K)/(K^2 - k2^2), ((2*delta*ep + delta^2*ep)*K)/
       (2*(K^2 - k2^2)), 0, 0, 0, 0}, {0, 0, 0, 0, -((delta*ep)/(k1 + k2)), 
      -((delta*ep)/(k1 + k2)), 0, 0, 0, 0}, {-((ep*K)/(K^2 - k2^2)), 0, 0, 
      (2*ep*K)/(K^2 - k2^2), (delta*ep*K^2 + delta*ep*k1*k2)/
       ((k1 + k2)*(-K^2 + k2^2)), (delta*ep*K^2 - 2*ep*k1*k2 - 
        delta*ep*k1*k2 - 2*ep*k2^2 - 2*delta*ep*k2^2)/
       ((k1 + k2)*(-K^2 + k2^2)), 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 
      -((delta*ep)/(k1 + k2)), (delta*ep)/(k1 + k2), 0, 0}, 
     {0, -1/2*(ep*K)/(K^2 - k2^2), 0, 0, (delta*ep*K)/(2*(K^2 - k2^2)), 
      -1/2*((-2*ep + delta*ep)*K)/(K^2 - k2^2), 
      (-(delta*ep*K^2) - delta*ep*k1*k2)/((k1 + k2)*(-K^2 + k2^2)), 
      (delta*ep*K^2 - 4*ep*k1*k2 - delta*ep*k1*k2 - 4*ep*k2^2 - 
        2*delta*ep*k2^2)/((k1 + k2)*(-K^2 + k2^2)), -((ep*K)/(K^2 - k2^2)), 
      0}, {(delta*ep*K)/(2*(K^2 - k2^2)), -1/2*(delta*ep*k2)/(-K^2 + k2^2), 
      0, -((delta*ep*K)/(K^2 - k2^2)), 0, (2*delta*ep*k2)/(-K^2 + k2^2), 
      -((delta^2*ep*K)/(K^2 - k2^2)), -(((4*delta*ep + delta^2*ep)*K)/
        (K^2 - k2^2)), -((delta*ep*k2)/(-K^2 + k2^2)), 0}, 
     {0, 0, -1/2*(delta*ep)/k2, 0, 0, 0, 0, (2*delta*ep)/k2, 0, 
      -((delta*ep)/k2)}}, K -> {{(2*delta*ep)/K, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, (2*delta*ep)/K, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, (2*delta*ep)/K, 0, 
      0, 0, 0, 0, 0, 0}, {-1/2*(delta*ep*K*(k1 - k2)*(k1 + k2))/
        ((K^2 - k1^2)*(K^2 - k2^2)), 0, 0, 
      (-(delta*ep*K^2*k1^2) - delta*ep*K^2*k2^2 + 2*delta*ep*k1^2*k2^2)/
       (K*(K^2 - k1^2)*(K^2 - k2^2)), (-2*delta*ep*K^2*k1 - 
        delta^2*ep*K^2*k1 + delta^2*ep*K^2*k2 - delta^2*ep*k1^2*k2 + 
        2*delta*ep*k1*k2^2 + delta^2*ep*k1*k2^2)/(2*(K^2 - k1^2)*
        (K^2 - k2^2)), (delta^2*ep*K^2*k1 - 2*delta*ep*K^2*k2 - 
        delta^2*ep*K^2*k2 + 2*delta*ep*k1^2*k2 + delta^2*ep*k1^2*k2 - 
        delta^2*ep*k1*k2^2)/(2*(K^2 - k1^2)*(K^2 - k2^2)), 0, 0, 0, 0}, 
     {(ep*k1)/(-K^2 + k1^2), 0, 0, (2*ep*k1)/(-K^2 + k1^2), 
      (delta*ep*K^2 - 2*ep*k1^2 - 2*delta*ep*k1^2)/(K*(K^2 - k1^2)), 
      (delta*ep*K)/(K^2 - k1^2), 0, 0, 0, 0}, {-((ep*k2)/(-K^2 + k2^2)), 0, 
      0, (2*ep*k2)/(-K^2 + k2^2), (delta*ep*K)/(K^2 - k2^2), 
      (delta*ep*K^2 - 2*ep*k2^2 - 2*delta*ep*k2^2)/(K*(K^2 - k2^2)), 0, 0, 0, 
      0}, {0, -1/2*(ep*k1)/(-K^2 + k1^2), 0, 0, (2*ep*k1 - delta*ep*k1)/
       (2*(-K^2 + k1^2)), (delta*ep*k1)/(2*(-K^2 + k1^2)), 
      (delta*ep*K^2 - 4*ep*k1^2 - 2*delta*ep*k1^2)/(K*(K^2 - k1^2)), 
      -((delta*ep*K)/(K^2 - k1^2)), (ep*k1)/(-K^2 + k1^2), 0}, 
     {0, -1/2*(ep*k2)/(-K^2 + k2^2), 0, 0, (delta*ep*k2)/(2*(-K^2 + k2^2)), 
      (2*ep*k2 - delta*ep*k2)/(2*(-K^2 + k2^2)), 
      -((delta*ep*K)/(K^2 - k2^2)), (delta*ep*K^2 - 4*ep*k2^2 - 
        2*delta*ep*k2^2)/(K*(K^2 - k2^2)), -((ep*k2)/(-K^2 + k2^2)), 0}, 
     {-1/2*(ep*(delta*k1 + delta*k2)*(K^2 - k1*k2))/((K^2 - k1^2)*
         (K^2 - k2^2)), (ep*K*(k1 + k2)*(delta*k1 - delta*k2))/
       (2*(K^2 - k1^2)*(K^2 - k2^2)), 0, 
      -((ep*(delta*K^2*k1 - delta*K^2*k2 + delta*k1^2*k2 - delta*k1*k2^2))/
        ((K^2 - k1^2)*(K^2 - k2^2))), (-2*delta*ep*k1^2)/(K*(K^2 - k1^2)), 
      (2*delta*ep*k2^2)/(K*(K^2 - k2^2)), 
      (-4*delta*ep*K^2*k1 - delta^2*ep*K^2*k1 + delta^2*ep*K^2*k2 - 
        delta^2*ep*k1^2*k2 + 4*delta*ep*k1*k2^2 + delta^2*ep*k1*k2^2)/
       ((K^2 - k1^2)*(K^2 - k2^2)), (-(delta^2*ep*K^2*k1) + 
        4*delta*ep*K^2*k2 + delta^2*ep*K^2*k2 - 4*delta*ep*k1^2*k2 - 
        delta^2*ep*k1^2*k2 + delta^2*ep*k1*k2^2)/((K^2 - k1^2)*(K^2 - k2^2)), 
      (-(delta*ep*K^2*k1^2) - delta*ep*K^2*k2^2 + 2*delta*ep*k1^2*k2^2)/
       (K*(K^2 - k1^2)*(K^2 - k2^2)), 0}, {0, 0, 0, 0, 0, 0, (-2*delta*ep)/K, 
      (-2*delta*ep)/K, 0, (2*delta*ep)/K}}|>, "UnscaledThreeScaleMatrices" -> 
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
 "Letters" -> {K, k1, k2, K - k1, K + k1, K - k2, K + k2, k1 + k2}, 
 "Residues" -> <|K -> {{2*delta, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 2*delta, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 2*delta, 0, 0, 0, 0, 0, 0, 
      0}, {0, 0, 0, 2*delta, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 2*(1 + delta), 
      0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 2*(1 + delta), 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 2*(2 + delta), 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 
      2*(2 + delta), 0, 0}, {0, 0, 0, 0, 2*delta, -2*delta, 0, 0, 2*delta, 
      0}, {0, 0, 0, 0, 0, 0, -2*delta, -2*delta, 0, 2*delta}}, 
   k1 -> {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, delta/2, 0, 0, 0, 2*delta, 0, 0, 
      -delta}}, k2 -> {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, -1/2*delta, 0, 0, 0, 0, 2*delta, 0, -delta}}, 
   K - k1 -> {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {-1/4*delta, 0, 0, -1/2*delta, 
      (-2*delta - delta^2)/4, delta^2/4, 0, 0, 0, 0}, 
     {-1/2, 0, 0, -1, (-2 - delta)/2, delta/2, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 1/4, 0, 0, (-2 + delta)/4, 
      -1/4*delta, (-4 - delta)/2, -1/2*delta, -1/2, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {-1/4*delta, delta/4, 0, -1/2*delta, 
      -delta, 0, (-4*delta - delta^2)/2, -1/2*delta^2, -1/2*delta, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}}, 
   K + k1 -> {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {-1/4*delta, 0, 0, -1/2*delta, 
      (2*delta + delta^2)/4, -1/4*delta^2, 0, 0, 0, 0}, 
     {1/2, 0, 0, 1, (-2 - delta)/2, delta/2, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, -1/4, 0, 0, (2 - delta)/4, delta/4, 
      (-4 - delta)/2, -1/2*delta, 1/2, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {delta/4, delta/4, 0, delta/2, -delta, 0, (4*delta + delta^2)/2, 
      delta^2/2, -1/2*delta, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}}, 
   K - k2 -> {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {delta/4, 0, 0, -1/2*delta, delta^2/4, 
      (-2*delta - delta^2)/4, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {1/2, 0, 0, -1, delta/2, (-2 - delta)/2, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 1/4, 0, 0, -1/4*delta, 
      (-2 + delta)/4, -1/2*delta, (-4 - delta)/2, 1/2, 0}, 
     {-1/4*delta, -1/4*delta, 0, delta/2, 0, delta, delta^2/2, 
      (4*delta + delta^2)/2, -1/2*delta, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}}, 
   K + k2 -> {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {delta/4, 0, 0, -1/2*delta, 
      -1/4*delta^2, (2*delta + delta^2)/4, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {-1/2, 0, 0, 1, delta/2, (-2 - delta)/2, 
      0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, -1/4, 0, 0, delta/4, 
      (2 - delta)/4, -1/2*delta, (-4 - delta)/2, -1/2, 0}, 
     {delta/4, -1/4*delta, 0, -1/2*delta, 0, delta, -1/2*delta^2, 
      (-4*delta - delta^2)/2, -1/2*delta, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 
      0}}, k1 + k2 -> {{-2*delta, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, -2*delta, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, -2*delta, 0, 0, 0, 0, 0, 
      0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, -delta, -delta, 0, 
      0, 0, 0}, {0, 0, 0, 0, -delta, -delta, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, -delta, delta, 0, 0}, {0, 0, 0, 0, 0, 0, delta, 
      -delta, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}}|>, 
 "Blowup" -> <|"Variables" -> {u, v}, "Definition" -> 
    {k1 -> K/(u*v), k2 -> K/v}, "Matrices" -> 
    <|u -> {{(2*delta*ep)/(u*(1 + u)), 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
       {0, (2*delta*ep)/(u*(1 + u)), 0, 0, 0, 0, 0, 0, 0, 0}, 
       {0, 0, (2*delta*ep)/(u*(1 + u)), 0, 0, 0, 0, 0, 0, 0}, 
       {-1/2*(delta*ep)/(u*(-1 + u^2*v^2)), 0, 0, 
        -((delta*ep)/(u*(-1 + u^2*v^2))), -1/2*((2*delta*ep + delta^2*ep)*v)/
          (-1 + u^2*v^2), (delta^2*ep*v)/(2*(-1 + u^2*v^2)), 0, 0, 0, 0}, 
       {-((ep*v)/(-1 + u^2*v^2)), 0, 0, (-2*ep*v)/(-1 + u^2*v^2), 
        (-2*ep - 2*delta*ep - 2*ep*u - delta*ep*u + delta*ep*u^2*v^2)/
         (u*(1 + u)*(-1 + u^2*v^2)), (delta*ep + delta*ep*u*v^2)/
         ((1 + u)*(-1 + u^2*v^2)), 0, 0, 0, 0}, {0, 0, 0, 0, 
        (delta*ep)/(u*(1 + u)), (delta*ep)/(u*(1 + u)), 0, 0, 0, 0}, 
       {0, (ep*v)/(2*(-1 + u^2*v^2)), 0, 0, ((-2*ep + delta*ep)*v)/
         (2*(-1 + u^2*v^2)), -1/2*(delta*ep*v)/(-1 + u^2*v^2), 
        (-4*ep - 2*delta*ep - 4*ep*u - delta*ep*u + delta*ep*u^2*v^2)/
         (u*(1 + u)*(-1 + u^2*v^2)), (-(delta*ep) - delta*ep*u*v^2)/
         ((1 + u)*(-1 + u^2*v^2)), -((ep*v)/(-1 + u^2*v^2)), 0}, 
       {0, 0, 0, 0, 0, 0, -((delta*ep)/(u*(1 + u))), (delta*ep)/(u*(1 + u)), 
        0, 0}, {-1/2*(delta*ep*v)/(-1 + u^2*v^2), 
        (delta*ep)/(2*u*(-1 + u^2*v^2)), 0, -((delta*ep*v)/(-1 + u^2*v^2)), 
        (-2*delta*ep)/(u*(-1 + u^2*v^2)), 0, -(((4*delta*ep + delta^2*ep)*v)/
          (-1 + u^2*v^2)), -((delta^2*ep*v)/(-1 + u^2*v^2)), 
        -((delta*ep)/(u*(-1 + u^2*v^2))), 0}, {0, 0, -1/2*(delta*ep)/u, 0, 0, 
        0, (-2*delta*ep)/u, 0, 0, (delta*ep)/u}}, 
     v -> {{(2*delta*ep)/v, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
       {0, (2*delta*ep)/v, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, (2*delta*ep)/v, 0, 
        0, 0, 0, 0, 0, 0}, {(delta*ep*(-1 + u^2)*v)/(2*(-1 + v^2)*
          (-1 + u^2*v^2)), 0, 0, -((delta*ep*(-2 + v^2 + u^2*v^2))/
          (v*(-1 + v^2)*(-1 + u^2*v^2))), (-(delta^2*ep) + 2*delta*ep*u + 
          delta^2*ep*u - 2*delta*ep*u*v^2 - delta^2*ep*u*v^2 + 
          delta^2*ep*u^2*v^2)/(2*(-1 + v^2)*(-1 + u^2*v^2)), 
        (2*delta*ep + delta^2*ep - delta^2*ep*u + delta^2*ep*u*v^2 - 
          2*delta*ep*u^2*v^2 - delta^2*ep*u^2*v^2)/(2*(-1 + v^2)*
          (-1 + u^2*v^2)), 0, 0, 0, 0}, {-((ep*u)/(-1 + u^2*v^2)), 0, 0, 
        (-2*ep*u)/(-1 + u^2*v^2), (-2*ep - 2*delta*ep + delta*ep*u^2*v^2)/
         (v*(-1 + u^2*v^2)), (delta*ep*u^2*v)/(-1 + u^2*v^2), 0, 0, 0, 0}, 
       {ep/(-1 + v^2), 0, 0, (-2*ep)/(-1 + v^2), (delta*ep*v)/(-1 + v^2), 
        (-2*ep - 2*delta*ep + delta*ep*v^2)/(v*(-1 + v^2)), 0, 0, 0, 0}, 
       {0, (ep*u)/(2*(-1 + u^2*v^2)), 0, 0, ((-2*ep + delta*ep)*u)/
         (2*(-1 + u^2*v^2)), -1/2*(delta*ep*u)/(-1 + u^2*v^2), 
        (-4*ep - 2*delta*ep + delta*ep*u^2*v^2)/(v*(-1 + u^2*v^2)), 
        -((delta*ep*u^2*v)/(-1 + u^2*v^2)), -((ep*u)/(-1 + u^2*v^2)), 0}, 
       {0, ep/(2*(-1 + v^2)), 0, 0, -1/2*(delta*ep)/(-1 + v^2), 
        (-2*ep + delta*ep)/(2*(-1 + v^2)), -((delta*ep*v)/(-1 + v^2)), 
        (-4*ep - 2*delta*ep + delta*ep*v^2)/(v*(-1 + v^2)), ep/(-1 + v^2), 
        0}, {-1/2*(delta*ep*(-1 - u + u*v^2 + u^2*v^2))/
          ((-1 + v^2)*(-1 + u^2*v^2)), -1/2*(delta*ep*(-1 + u^2)*v)/
          ((-1 + v^2)*(-1 + u^2*v^2)), 0, 
        (delta*ep*(-1 + u - u*v^2 + u^2*v^2))/((-1 + v^2)*(-1 + u^2*v^2)), 
        (-2*delta*ep)/(v*(-1 + u^2*v^2)), (2*delta*ep)/(v*(-1 + v^2)), 
        (-(delta^2*ep) + 4*delta*ep*u + delta^2*ep*u - 4*delta*ep*u*v^2 - 
          delta^2*ep*u*v^2 + delta^2*ep*u^2*v^2)/((-1 + v^2)*(-1 + u^2*v^2)), 
        (-4*delta*ep - delta^2*ep + delta^2*ep*u - delta^2*ep*u*v^2 + 
          4*delta*ep*u^2*v^2 + delta^2*ep*u^2*v^2)/((-1 + v^2)*
          (-1 + u^2*v^2)), -((delta*ep*(-2 + v^2 + u^2*v^2))/
          (v*(-1 + v^2)*(-1 + u^2*v^2))), 0}, {0, 0, 0, 0, 0, 0, 
        (-2*delta*ep)/v, (-2*delta*ep)/v, 0, (2*delta*ep)/v}}|>, 
   "Letters" -> {u, v, 1 - u*v, 1 + u*v, 1 - v, 1 + v, 1 + u}, 
   "Residues" -> <|u -> {{2*delta, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
       {0, 2*delta, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 2*delta, 0, 0, 0, 0, 0, 
        0, 0}, {delta/2, 0, 0, delta, (-2*delta - delta^2)/4 + 
         (2*delta + delta^2)/4, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 2 + 2*delta, 0, 
        0, 0, 0, 0}, {0, 0, 0, 0, delta, delta, 0, 0, 0, 0}, 
       {0, 0, 0, 0, (2 - delta)/4 + (-2 + delta)/4, 0, 4 + 2*delta, 0, 0, 0}, 
       {0, 0, 0, 0, 0, 0, -delta, delta, 0, 0}, {0, -1/2*delta, 0, 0, 
        2*delta, 0, (-4*delta - delta^2)/2 + (4*delta + delta^2)/2, 0, delta, 
        0}, {0, 0, -1/2*delta, 0, 0, 0, -2*delta, 0, 0, delta}}, 
     v -> {{2*delta, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 2*delta, 0, 0, 0, 0, 0, 
        0, 0, 0}, {0, 0, 2*delta, 0, 0, 0, 0, 0, 0, 0}, 
       {0, 0, 0, 2*delta, (-2*delta - delta^2)/4 + (2*delta + delta^2)/4, 
        (-2*delta - delta^2)/4 + (2*delta + delta^2)/4, 0, 0, 0, 0}, 
       {0, 0, 0, 0, 2 + 2*delta, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 2 + 2*delta, 
        0, 0, 0, 0}, {0, 0, 0, 0, (2 - delta)/4 + (-2 + delta)/4, 0, 
        4 + 2*delta, 0, 0, 0}, {0, 0, 0, 0, 0, (2 - delta)/4 + 
         (-2 + delta)/4, 0, 4 + 2*delta, 0, 0}, {0, 0, 0, 0, 2*delta, 
        -2*delta, (-4*delta - delta^2)/2 + (4*delta + delta^2)/2, 
        (-4*delta - delta^2)/2 + (4*delta + delta^2)/2, 2*delta, 0}, 
       {0, 0, 0, 0, 0, 0, -2*delta, -2*delta, 0, 2*delta}}, 
     1 - u*v -> {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 
        0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {-1/4*delta, 0, 0, -1/2*delta, 
        (-2*delta - delta^2)/4, delta^2/4, 0, 0, 0, 0}, 
       {-1/2, 0, 0, -1, (-2 - delta)/2, delta/2, 0, 0, 0, 0}, 
       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 1/4, 0, 0, (-2 + delta)/4, 
        -1/4*delta, (-4 - delta)/2, -1/2*delta, -1/2, 0}, 
       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {-1/4*delta, delta/4, 0, -1/2*delta, 
        -delta, 0, (-4*delta - delta^2)/2, -1/2*delta^2, -1/2*delta, 0}, 
       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}}, 1 + u*v -> 
      {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {-1/4*delta, 0, 0, -1/2*delta, 
        (2*delta + delta^2)/4, -1/4*delta^2, 0, 0, 0, 0}, 
       {1/2, 0, 0, 1, (-2 - delta)/2, delta/2, 0, 0, 0, 0}, 
       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, -1/4, 0, 0, (2 - delta)/4, 
        delta/4, (-4 - delta)/2, -1/2*delta, 1/2, 0}, {0, 0, 0, 0, 0, 0, 0, 
        0, 0, 0}, {delta/4, delta/4, 0, delta/2, -delta, 0, 
        (4*delta + delta^2)/2, delta^2/2, -1/2*delta, 0}, 
       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}}, 
     1 - v -> {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 
        0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {delta/4, 0, 0, -1/2*delta, 
        delta^2/4, (-2*delta - delta^2)/4, 0, 0, 0, 0}, 
       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {1/2, 0, 0, -1, delta/2, 
        (-2 - delta)/2, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
       {0, 1/4, 0, 0, -1/4*delta, (-2 + delta)/4, -1/2*delta, (-4 - delta)/2, 
        1/2, 0}, {-1/4*delta, -1/4*delta, 0, delta/2, 0, delta, delta^2/2, 
        (4*delta + delta^2)/2, -1/2*delta, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 
        0}}, 1 + v -> {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
       {delta/4, 0, 0, -1/2*delta, -1/4*delta^2, (2*delta + delta^2)/4, 0, 0, 
        0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {-1/2, 0, 0, 1, delta/2, 
        (-2 - delta)/2, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
       {0, -1/4, 0, 0, delta/4, (2 - delta)/4, -1/2*delta, (-4 - delta)/2, 
        -1/2, 0}, {delta/4, -1/4*delta, 0, -1/2*delta, 0, delta, 
        -1/2*delta^2, (-4*delta - delta^2)/2, -1/2*delta, 0}, 
       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}}, 
     1 + u -> {{-2*delta, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, -2*delta, 0, 0, 0, 
        0, 0, 0, 0, 0}, {0, 0, -2*delta, 0, 0, 0, 0, 0, 0, 0}, 
       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, -delta, -delta, 0, 0, 0, 
        0}, {0, 0, 0, 0, -delta, -delta, 0, 0, 0, 0}, 
       {0, 0, 0, 0, 0, 0, -delta, delta, 0, 0}, {0, 0, 0, 0, 0, 0, delta, 
        -delta, 0, 0}, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 
       {0, 0, 0, 0, 0, 0, 0, 0, 0, 0}}|>, 
   "Ru" -> {{2*delta, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 2*delta, 0, 0, 0, 0, 0, 
      0, 0, 0}, {0, 0, 2*delta, 0, 0, 0, 0, 0, 0, 0}, 
     {delta/2, 0, 0, delta, (-2*delta - delta^2)/4 + (2*delta + delta^2)/4, 
      0, 0, 0, 0, 0}, {0, 0, 0, 0, 2 + 2*delta, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 0, delta, delta, 0, 0, 0, 0}, {0, 0, 0, 0, 
      (2 - delta)/4 + (-2 + delta)/4, 0, 4 + 2*delta, 0, 0, 0}, 
     {0, 0, 0, 0, 0, 0, -delta, delta, 0, 0}, {0, -1/2*delta, 0, 0, 2*delta, 
      0, (-4*delta - delta^2)/2 + (4*delta + delta^2)/2, 0, delta, 0}, 
     {0, 0, -1/2*delta, 0, 0, 0, -2*delta, 0, 0, delta}}, 
   "Rv" -> {{2*delta, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 2*delta, 0, 0, 0, 0, 0, 
      0, 0, 0}, {0, 0, 2*delta, 0, 0, 0, 0, 0, 0, 0}, 
     {0, 0, 0, 2*delta, (-2*delta - delta^2)/4 + (2*delta + delta^2)/4, 
      (-2*delta - delta^2)/4 + (2*delta + delta^2)/4, 0, 0, 0, 0}, 
     {0, 0, 0, 0, 2 + 2*delta, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 2 + 2*delta, 
      0, 0, 0, 0}, {0, 0, 0, 0, (2 - delta)/4 + (-2 + delta)/4, 0, 
      4 + 2*delta, 0, 0, 0}, {0, 0, 0, 0, 0, (2 - delta)/4 + (-2 + delta)/4, 
      0, 4 + 2*delta, 0, 0}, {0, 0, 0, 0, 2*delta, -2*delta, 
      (-4*delta - delta^2)/2 + (4*delta + delta^2)/2, 
      (-4*delta - delta^2)/2 + (4*delta + delta^2)/2, 2*delta, 0}, 
     {0, 0, 0, 0, 0, 0, -2*delta, -2*delta, 0, 2*delta}}|>, 
 "Checks" -> <|"DerivativeAgreement" -> <|k1 -> True, k2 -> True, 
     K -> True|>, "EpsilonForm" -> <|k1 -> True, k2 -> True, K -> True|>, 
   "Euler" -> True, "DimensionlessEuler" -> True, 
   "Flatness" -> <|"{k1, k2}" -> True, "{k1, K}" -> True, 
     "{k2, K}" -> True|>, "Dlog" -> <|k1 -> True, k2 -> True, K -> True|>, 
   "ConstantResidues" -> True, "DeltaOneLatestBasis" -> 
    <|k1 -> True, k2 -> True, K -> True|>, "BlowupDlog" -> 
    <|u -> True, v -> True|>, "CommutingBoundaryResidues" -> True, 
   "BlockTriangular" -> True|>, "Provenance" -> 
  <|"IBPGenerator" -> 
    "source-tree/Btheta-research/plus_plus_regulated/ibp_Btheta_delta.wl"\
, "KiraRules" -> "source-tree/Btheta-research/plus_plus_time_delta_eps/re\
duction_seed9_complete_targets/results/Tuserweight/kira_list.m", 
   "KiraRulesSHA256" -> 97195752704693722423880452030577116227418038074758862\
787255347259278321851719, "Construction" -> 
    "source-tree/Btheta-research/plus_plus_time_delta_eps/construction.m"\
|>|>
