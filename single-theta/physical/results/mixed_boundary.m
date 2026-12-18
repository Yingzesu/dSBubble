<|"ExactRegions" -> <|mode[delta, 2*delta] -> 
    {(-2*E^((1 + 2*delta)*ep*EulerGamma)*Gamma[(2 - 2*ep)/2]*Gamma[-ep]*
       Gamma[(1 + 2*ep)/2])/(ep*Sqrt[Pi]*Gamma[1 - 2*ep]), 0, 0, 0, 0, 
     (E^((1 + 2*delta)*ep*EulerGamma)*(4 - ep^(-1))*Gamma[(1 - 2*ep)/2]*
       Gamma[(2 - 2*ep)/2]*Gamma[ep])/Gamma[3/2 - 2*ep], 
     (E^((1 + 2*delta)*ep*EulerGamma)*Sqrt[Pi]*Gamma[(1 - 2*ep)/2]^2*
       Gamma[(1 + 2*ep)/2])/Gamma[1 - 2*ep]}, mode[delta, 2 + 2*delta] -> 
    {0, 0, (2^(2*ep)*E^((1 + 2*delta)*ep*EulerGamma)*(4 - 2/ep)*Sqrt[Pi]*
       Gamma[1 - 2*ep]*Gamma[2*ep + delta*ep])/(Gamma[3/2 - ep]*
       Gamma[1 + delta*ep]), 0, 0, 
     (2^(1 + 2*ep)*E^((1 + 2*delta)*ep*EulerGamma)*(4 - ep^(-1))*Sqrt[Pi]*
        Gamma[-2*ep]*Gamma[2*ep + delta*ep])/(Gamma[3/2 - ep]*
        Gamma[delta*ep]) - (2^(1 + 2*ep)*E^((1 + 2*delta)*ep*EulerGamma)*
        Sqrt[Pi]*Gamma[-2*ep]*Gamma[2*ep + delta*ep])/
       (ep*Gamma[3/2 - ep]*Gamma[delta*ep]), 0}, 
   mode[2 + 2*delta, 2 + 2*delta] -> 
    {0, (2^(2*ep)*E^((1 + 2*delta)*ep*EulerGamma)*(-4 + 2/ep)*Sqrt[Pi]*
       Gamma[1 - 2*ep - delta*ep]*Gamma[2*ep + 2*delta*ep])/
      (Gamma[3/2 - ep]*Gamma[1 + delta*ep]), 
     (2^(2*ep)*E^((1 + 2*delta)*ep*EulerGamma)*(4 - 2/ep)*Sqrt[Pi]*
       Gamma[-2*ep - delta*ep]*Gamma[2*ep + 2*delta*ep])/
      (Gamma[3/2 - ep]*Gamma[delta*ep]), 0, 0, 
     (2^(1 + 2*ep)*E^((1 + 2*delta)*ep*EulerGamma)*(4 - ep^(-1))*Sqrt[Pi]*
        Gamma[-2*ep - delta*ep]*Gamma[2*ep + 2*delta*ep])/
       (Gamma[3/2 - ep]*Gamma[delta*ep]) - 
      (2^(1 + 2*ep)*E^((1 + 2*delta)*ep*EulerGamma)*Sqrt[Pi]*
        Gamma[-2*ep - delta*ep]*Gamma[2*ep + 2*delta*ep])/
       (ep*Gamma[3/2 - ep]*Gamma[delta*ep]), 0}|>, 
 "BoundaryCoefficients" -> <|-2 -> {2, 2/(1 + delta), -2/(1 + delta), 0, 0, 
     (2*(-1 + delta))/(1 + delta), 0}, 
   -1 -> {-4*Log[2], 0, 0, 0, 0, 4*Log[2], 0}, 
   0 -> {(Pi^2 + 24*Log[2]^2)/6, ((5 + 12*delta + 4*delta^2)*Pi^2)/
      (6*(1 + delta)), (-5*Pi^2 - 4*delta*Pi^2 + 4*delta^2*Pi^2)/
      (6*(1 + delta)), 0, 0, (7*Pi^2 + 17*delta*Pi^2 + 16*delta^2*Pi^2 - 
       24*Log[2]^2 - 24*delta*Log[2]^2)/(6*(1 + delta)), Pi^2}, 
   1 -> {(-(Pi^2*Log[2]) - 8*Log[2]^3 - 26*Zeta[3])/3, 
     (-2*(7*Zeta[3] + 12*delta*Zeta[3] + 18*delta^2*Zeta[3] + 
        6*delta^3*Zeta[3]))/(3*(1 + delta)), 
     (-2*(-7*Zeta[3] - 12*delta*Zeta[3] - 6*delta^2*Zeta[3] + 
        6*delta^3*Zeta[3]))/(3*(1 + delta)), 0, 0, 
     (-7*Pi^2*Log[2] - 7*delta*Pi^2*Log[2] + 8*Log[2]^3 + 8*delta*Log[2]^3 + 
       98*Zeta[3] + 70*delta*Zeta[3] - 48*delta^2*Zeta[3] - 
       48*delta^3*Zeta[3])/(3*(1 + delta)), 2*Pi^2*Log[2]}|>, 
 "ExactEigenChecks" -> <|mode[delta, 2*delta] -> True, 
   mode[delta, 2 + 2*delta] -> True, mode[2 + 2*delta, 2 + 2*delta] -> 
    True|>, "Normalization" -> "Fhat=exp(-2 delta EulerGamma ep) F; K=1"|>
