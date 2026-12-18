<|"s" -> <|-3 -> (-16*(1 + 2*delta))/(9*delta^2*(1 + delta)), 
   -2 -> (-4*(24 + 104*delta + 99*delta^2))/(27*delta^2*(1 + delta)) + 
     (32*(1 + 2*delta)*Log[2])/(9*delta^2), 
   -1 -> (-8*(96 + 275*delta + 229*delta^2))/(81*delta*(1 + delta)) - 
     (4*(1 + 2*delta)*(1 + 4*delta + 2*delta^2)*Pi^2)/
      (27*delta^2*(1 + delta)) + (8*(24 + 104*delta + 99*delta^2)*Log[2])/
      (27*delta^2) - (32*(1 + delta)*(1 + 2*delta)*Log[2]^2)/(9*delta^2), 
   0 -> (-8*(-311 - 76*delta + 312*delta^2))/(243*(1 + delta)) - 
     ((24 + 200*delta + 615*delta^2 + 708*delta^3 + 250*delta^4)*Pi^2)/
      (81*delta^2*(1 + delta)) + ((16*(96 + 275*delta + 229*delta^2))/
        (81*delta) + (8*(1 + 2*delta)*(1 + 4*delta + 2*delta^2)*Pi^2)/
        (27*delta^2))*Log[2] - (8*(1 + delta)*(24 + 104*delta + 99*delta^2)*
       Log[2]^2)/(27*delta^2) + (64*(1 + delta)^2*(1 + 2*delta)*Log[2]^3)/
      (27*delta^2) + (16*(1 + 2*delta)*(13 + 18*delta + 12*delta^2 + 
        2*delta^3)*Zeta[3])/(27*delta^2*(1 + delta))|>, 
 "paper" -> <|-3 -> -16/(9*delta^2) - 16/(9*delta*(1 + delta)), 
   -2 -> -76/(27*(1 + delta)) - (320 - 192*Log[2])/(27*delta) - 
     (32*(1 - Log[2]))/(9*delta^2), 
   -1 -> (4*(100 - 3*Pi^2))/(81*(1 + delta)) - 
     (4*(Pi^2 - 48*Log[2] + 24*Log[2]^2))/(27*delta^2) - 
     (8*(229 + 6*Pi^2 - 297*Log[2] + 72*Log[2]^2))/81 - 
     (4*(64 + 5*Pi^2 - 208*Log[2] + 72*Log[2]^2))/(27*delta), 
   0 -> (-616 + 57*Pi^2 - 720*Zeta[3])/(243*(1 + delta)) + 
     (8*(-Pi^2 + Pi^2*Log[2] - 24*Log[2]^2 + 8*Log[2]^3 + 26*Zeta[3]))/
      (27*delta^2) + (16*(-11*Pi^2 + (96 + 9*Pi^2)*Log[2] - 192*Log[2]^2 + 
        48*Log[2]^3 + 93*Zeta[3]))/(81*delta) + 
     (2*delta*(-416 - 125*Pi^2 + (1832 + 48*Pi^2)*Log[2] - 1188*Log[2]^2 + 
        192*Log[2]^3 + 96*Zeta[3]))/81 + 
     (2*(1552 - 687*Pi^2 + (6600 + 360*Pi^2)*Log[2] - 7308*Log[2]^2 + 
        1440*Log[2]^3 + 1584*Zeta[3]))/243|>, 
 "difference" -> <|-3 -> 0, -2 -> 0, -1 -> 0, 0 -> 0|>, 
 "logCancellation" -> 
  <|"u" -> {{{-3, 1, True}, {-3, 2, True}, {-3, 3, True}}, 
     {{-2, 1, True}, {-2, 2, True}, {-2, 3, True}}, 
     {{-1, 1, True}, {-1, 2, True}, {-1, 3, True}}, 
     {{0, 1, True}, {0, 2, True}, {0, 3, True}}}, 
   "v" -> {{{-3, 1, True}, {-3, 2, True}, {-3, 3, True}}, 
     {{-2, 1, True}, {-2, 2, True}, {-2, 3, True}}, 
     {{-1, 1, True}, {-1, 2, True}, {-1, 3, True}}, 
     {{0, 1, True}, {0, 2, True}, {0, 3, True}}}|>, 
 "Conventions" -> "s_n = coefficient of eps^n of S at u=1, v=1 (E1=E2=p=1), \
d=delta; derived symbolically from massless_phi3_eps0_result.m"|>
