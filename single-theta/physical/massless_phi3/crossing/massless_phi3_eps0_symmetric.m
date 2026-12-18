(* Massless phi3 bubble, S at order ep^0, p=1, valid for E1>E2>1:  S0 = A[E1,E2] + A[E2,E1] + B[E1,E2].
   A: 36 terms, all functions real for both orderings; B: 33 terms (functions of E2/E1-type ratios, Log[E1-E2], and E1<->E2 self-symmetric pieces).
   Checked against the GPL form (massless_phi3_eps0_result.m) numerically. *)
Aterm[E1_,E2_] := 
  ((16/9)*(E1^3*E2^3*delta + 2*E1^3*E2^3 + 2*E2^3 - delta)/delta)*(PolyLog[3, 2/(E1 + 1)]) +
  (-8/9*(E2 - 1)*(E2^2 + E2 + 1)*(E1^3*delta + 2*E1^3 + delta)/delta)*(PolyLog[3, (E2 - 1)/(E2 + 1)]) +
  (((8/9)*E1^3*E2^3*delta - 8/9*E1^3*E2^3 + (8/9)*E1^3*delta + (8/9)*E1^3 - 8/9*E2^3*delta + (8/3)*E2^3 - 8/9*delta - 8/3))*(PolyLog[3, (E2 + 1)/(E1 + E2)]) +
  (-8/9*(E2 - 1)*(E2^2 + E2 + 1)*(E1^3*delta + 3*E1^3 + delta - 1))*(PolyLog[3, (E2 - 1)/(E1 + E2)]) +
  (-32/9*E2^3/delta)*(Log[2]*PolyLog[2, 2/(E1 + 1)]) +
  ((16/9)*E2^3*(E1^3*delta + 2*E1^3 - delta)/delta)*(Log[E1 + 1]*PolyLog[2, 2/(E1 + 1)]) +
  (-16/9*(E2 - 1)*(E2^2 + E2 + 1))*(Log[E2 + 1]*PolyLog[2, 2/(E1 + 1)]) +
  ((16/9)*(E1*E2 - 1)*(E1^2*E2^2 + E1*E2 + 1))*(Log[E1 + E2]*PolyLog[2, 2/(E1 + 1)]) +
  (-16/27*E2*(E1 - 1)*(8*E1^2*E2^2*delta + 6*E1^2*E2^2 + 3*E1^2*delta + 5*E1*E2^2*delta + 3*E1*delta + 8*E2^2*delta + 3*delta)/delta)*(PolyLog[2, 2/(E1 + 1)]) +
  ((8/9)*(E1 - 1)*(E2 + 1)*(E1^2 + E1 + 1)*(E2^2 - E2 + 1))*(Log[E1 + 1]*PolyLog[2, (E2 + 1)/(E1 + E2)]) +
  ((8/9)*(E1 - 1)*(E2 + 1)*(E1^2 + E1 + 1)*(E2^2 - E2 + 1))*(Log[E2 + 1]*PolyLog[2, (E2 + 1)/(E1 + E2)]) +
  ((16/9)*delta*(E1 - 1)*(E2 + 1)*(E1^2 + E1 + 1)*(E2^2 - E2 + 1))*(Log[E1 + E2]*PolyLog[2, (E2 + 1)/(E1 + E2)]) +
  (-4/27*(E1 - 1)*(16*E1^2*E2^3*delta + 12*E1^2*E2^3 + 6*E1^2*E2^2*delta + 6*E1^2*E2*delta + 16*E1^2*delta + 13*E1^2 + 10*E1*E2^3*delta + 6*E1*E2^2*delta + 6*E1*E2*delta + 10*E1*delta + 13*E1 + 16*E2^3*delta + 6*E2^2*delta + 6*E2*delta + 16*delta + 25))*(PolyLog[2, (E2 + 1)/(E1 + E2)]) +
  ((16/9)*E2^3*(E1 - 1)*(E1^2 + E1 + 1)/delta)*(Log[2]^2*Log[E1 - 1]) +
  ((16/9)*E2^3*(E1 + 1)*(E1^2 - E1 + 1)/delta)*(Log[2]^2*Log[E1 + 1]) +
  ((16/9)*E2^3*(E1 - 1)*(E1^2 + E1 + 1))*(Log[2]*Log[E1 - 1]*Log[E1 + 1]) +
  ((16/9)*E2^3*(E1 - 1)*(E1^2 + E1 + 1))*(Log[2]*Log[E1 - 1]*Log[E2 + 1]) +
  (-16/27*E2*(E1 - 1)*(8*E1^2*E2^2*delta + 6*E1^2*E2^2 + 3*E1^2*delta + 5*E1*E2^2*delta + 3*E1*delta + 8*E2^2*delta + 3*delta)/delta)*(Log[2]*Log[E1 - 1]) +
  ((16/9)*E2^3)*(Log[2]*Log[E1 + 1]^2) +
  (-16/27*E2*(E1 + 1)*(8*E1^2*E2^2*delta + 6*E1^2*E2^2 + 3*E1^2*delta - 5*E1*E2^2*delta - 3*E1*delta + 8*E2^2*delta + 3*delta)/delta)*(Log[2]*Log[E1 + 1]) +
  (-4/9*(E1 - 1)*(E1^2 + E1 + 1)*(3*E2^3*delta + 4*E2^3 + delta)/delta)*(Log[E1 - 1]*Log[E1 + 1]^2) +
  (-16/9*(E1 - 1)*(E2 - 1)*(E1^2 + E1 + 1)*(E2^2 + E2 + 1))*(Log[E1 - 1]*Log[E1 + 1]*Log[E2 + 1]) +
  (-8/9*(E1 - 1)*(E2 + 1)*(E1^2 + E1 + 1)*(E2^2 - E2 + 1))*(Log[E1 - 1]*Log[E1 + 1]*Log[E1 + E2]) +
  ((16/27)*E2*(E1 - 1)*(8*E1^2*E2^2*delta + 6*E1^2*E2^2 + 3*E1^2*delta + 5*E1*E2^2*delta + 3*E1*delta + 8*E2^2*delta + 3*delta)/delta)*(Log[E1 - 1]*Log[E1 + 1]) +
  ((4/9)*(E1 - 1)*(E1^2 + E1 + 1)*(E2^3*delta + delta + 2))*(Log[E1 - 1]*Log[E2 + 1]^2) +
  ((8/9)*(E1 - 1)*(E1^2 + E1 + 1)*(E2^3*delta + 2*E2^3 + delta - 2))*(Log[E1 - 1]*Log[E1 + E2]*Log[E2 + 1]) +
  (-4/27*(E1 - 1)*(16*E1^2*E2^3*delta + 12*E1^2*E2^3 + 6*E1^2*E2^2*delta + 6*E1^2*E2*delta + 16*E1^2*delta + 13*E1^2 + 10*E1*E2^3*delta + 6*E1*E2^2*delta + 6*E1*E2*delta + 10*E1*delta + 13*E1 + 16*E2^3*delta + 6*E2^2*delta + 6*E2*delta + 16*delta + 25))*(Log[E1 - 1]*Log[E2 + 1]) +
  (-4/9*(E1 - 1)*(E1^2 + E1 + 1)*(3*E2^3*delta + 3*E2^3 + 3*delta - 1))*(Log[E1 - 1]*Log[E1 + E2]^2) +
  ((4/27)*(E1 - 1)*(16*E1^2*E2^3*delta + 12*E1^2*E2^3 + 6*E1^2*E2^2*delta + 6*E1^2*E2*delta + 16*E1^2*delta + 13*E1^2 + 10*E1*E2^3*delta + 6*E1*E2^2*delta + 6*E1*E2*delta + 10*E1*delta + 13*E1 + 16*E2^3*delta + 6*E2^2*delta + 6*E2*delta + 16*delta + 25))*(Log[E1 - 1]*Log[E1 + E2]) +
  ((4/27)*(2*E1^3*E2^3*delta^2 + 13*E1^3*E2^3*delta + 12*E1^3*E2^3 + E1^3*delta + 2*E2^3*delta^2 - 3*E2^3*delta - 4*E2^3 + delta)/delta)*(Log[E1 + 1]^3) +
  (((4/9)*E1^3*E2^3*delta + (4/3)*E1^3*E2^3 + (4/9)*E1^3*delta - 4/9*E1^3 + (4/9)*E2^3*delta - 4/3*E2^3 + (4/9)*delta + 4/9))*(Log[E1 + 1]^2*Log[E2 + 1]) +
  (-2/27*(32*E1^3*E2^3*delta^2 + 88*E1^3*E2^3*delta + 48*E1^3*E2^3 + 12*E1^3*E2^2*delta + 12*E1^3*E2*delta^2 + 24*E1^3*E2*delta - 13*E1^3*delta + 12*E1^2*E2^3*delta^2 + 12*E1^2*E2^3*delta + 12*E1*E2^3*delta^2 + 24*E1*E2^3*delta - 12*E1*delta + 32*E2^3*delta^2 + 13*E2^3*delta + 12*E2*delta^2 + 12*E2*delta)/delta)*(Log[E1 + 1]^2) +
  ((-4/9*E1^3*E2^3*delta + (4/9)*E1^3*E2^3 + (4/9)*E1^3*delta + (4/3)*E1^3 - 4/9*E2^3*delta + (4/9)*E2^3 + (4/9)*delta - 20/9))*(Log[E1 + 1]*Log[E1 + E2]^2) +
  (-4/27*(E1 + E2)*(12*E1^2*E2^2 - 13*E1^2 + 13*E1*E2 - 13*E2^2 - 12))*(Log[E1 + 1]*Log[E1 + E2]) +
  (-4/27*(E1^3*E2^3*delta^2 - 3*E1^3*E2^3*delta - E1^3*E2^3 - 3*E1^3*delta^2 + E1^3*delta + E2^3*delta^2 - 5*E2^3*delta - 5*E2^3 - 3*delta^2 - 5*delta)/delta)*(Pi^2*Log[E1 + 1]) +
  ((8/27)*E2*(E1 + 1)*(28*E1^2*E2^2*delta + 32*E1^2*E2^2 + 16*E1^2*delta - 12*E1*E2^2*delta - 10*E1*delta - 13*E1 + 28*E2^2*delta + 16*delta + 13))*(Log[E1 + 1]);

Bterm = 
  (-16/9*(E1*E2 - 1)*(E1^2*E2^2 + E1*E2 + 1))*(PolyLog[3, 2*(E1 + E2)/((E1 + 1)*(E2 + 1))]) +
  (-8/9*(E1 - 1)*(E2 - 1)*(E1^2 + E1 + 1)*(E2^2 + E2 + 1))*(PolyLog[3, (E1 - 1)*(E2 - 1)/((E1 + 1)*(E2 + 1))]) +
  ((64/27)*E1^3*E2^3/delta^2)*(Log[2]^3) +
  (-32/27*E1*E2*(8*E1^2*E2^2*delta + 6*E1^2*E2^2 + 3*E1^2*delta + 3*E2^2*delta)/delta^2)*(Log[2]^2) +
  ((16/9)*(E1 + E2)*(E1^2 - E1*E2 + E2^2))*(Log[2]*Log[E1 + 1]*Log[E2 + 1]) +
  (-8/27*(E1^3*E2^3*delta^2 - E1^3*E2^3 - 3*delta^2)/delta^2)*(Pi^2*Log[2]) +
  ((32/27)*E1*E2*(14*E1^2*E2^2*delta + 16*E1^2*E2^2 + 8*E1^2*delta + 8*E2^2*delta + 3*delta)/delta)*(Log[2]) +
  (-4/9*(E1 - 1)*(E2 - 1)*(E1^2 + E1 + 1)*(E2^2 + E2 + 1))*(Log[E2 - 1]*Log[E2 + 1]^2) +
  ((8/9)*(E1 - 1)*(E2 - 1)*(E1^2 + E1 + 1)*(E2^2 + E2 + 1))*(Log[E1 + 1]*Log[E2 - 1]*Log[E2 + 1]) +
  (-4/9*(E1 - 1)*(E2 - 1)*(E1^2 + E1 + 1)*(E2^2 + E2 + 1))*(Log[E1 + 1]^2*Log[E2 - 1]) +
  (-4/27*(E1 + 1)*(E2 + 1)*(E1^2 - E1 + 1)*(E2^2 - E2 + 1))*(Log[E2 + 1]^3) +
  ((4/9)*(E1 + 1)*(E2 + 1)*(E1^2 - E1 + 1)*(E2^2 - E2 + 1))*(Log[E1 + 1]*Log[E2 + 1]^2) +
  (-2/27*(E1 - E2)*(12*E1^2*E2^2 - 13*E1^2 - 13*E1*E2 - 13*E2^2 - 12))*(Log[E2 + 1]^2) +
  (-16/9*(E1*E2 - 1)*(E1^2*E2^2 + E1*E2 + 1))*(Log[E1 + 1]*Log[E1 + E2]*Log[E2 + 1]) +
  (-4/27*(E1 + 1)*(16*E1^2*E2^3*delta + 12*E1^2*E2^3 + 6*E1^2*E2^2*delta + 6*E1^2*E2*delta + 16*E1^2*delta + 13*E1^2 - 10*E1*E2^3*delta - 6*E1*E2^2*delta - 6*E1*E2*delta - 10*E1*delta - 13*E1 + 16*E2^3*delta + 6*E2^2*delta + 6*E2*delta + 16*delta + 25))*(Log[E1 + 1]*Log[E2 + 1]) +
  (-16/27*(E1*E2 + 1)*(E1^2*E2^2 - E1*E2 + 1))*(Pi^2*Log[E2 + 1]) +
  (((16/9)*E1^3*E2^3*delta + (32/27)*E1^3*E2^3 - 32/27*E1^3 - 32/27*E2^3 - 16/9*delta + 32/27))*(Log[E1 + E2]^3) +
  ((-64/27*E1^3*E2^3*delta - 16/9*E1^3*E2^3 - 16/9*E1^3*E2^2*delta + (8/9)*E1^3*E2^2 - 8/9*E1^3*E2*delta + (52/27)*E1^3*delta - 26/27*E1^3 - 16/9*E1^2*E2^3*delta + (8/9)*E1^2*E2^3 + (8/9)*E1^2*delta - 8/9*E1*E2^3*delta + (16/9)*E1*delta - 8/9*E1 + (52/27)*E2^3*delta - 26/27*E2^3 + (8/9)*E2^2*delta + (16/9)*E2*delta - 8/9*E2 + (64/27)*delta + 100/27))*(Log[E1 + E2]^2) +
  ((-8/27*E1^3*E2^3*delta - 16/27*E1^3*E2^3 + (16/27)*E1^3 + (16/27)*E2^3 + (8/27)*delta - 16/27))*(Pi^2*Log[E1 + E2]) +
  ((8/81)*(E1 + E2)*(48*E1^2*E2^2*delta - 74*E1^2*delta - 40*E1^2 + 17*E1*E2*delta + 40*E1*E2 - 74*E2^2*delta - 40*E2^2 - 84*delta - 75))*(Log[E1 + E2]) +
  ((1/162)*(128*E1^3*E2^3*delta^4 + 224*E1^3*E2^3*delta^3 + 32*E1^3*E2^3*delta^2 - 112*E1^3*E2^3*delta - 48*E1^3*E2^3 - 144*E1^3*E2^2*delta^3 - 264*E1^3*E2^2*delta^2 - 120*E1^3*E2^2*delta + 48*E1^3*E2*delta^4 + 48*E1^3*E2*delta^3 - 24*E1^3*E2*delta^2 - 24*E1^3*E2*delta - 90*E1^3*delta^4 - 256*E1^3*delta^3 - 147*E1^3*delta^2 - 240*E1^2*E2^3*delta^3 - 360*E1^2*E2^3*delta^2 - 120*E1^2*E2^3*delta - 96*E1^2*delta^4 - 96*E1^2*delta^3 + 48*E1*E2^3*delta^4 + 48*E1*E2^3*delta^3 - 24*E1*E2^3*delta^2 - 24*E1*E2^3*delta - 48*E1*delta^4 - 96*E1*delta^3 - 48*E1*delta^2 - 90*E2^3*delta^4 - 152*E2^3*delta^3 - 43*E2^3*delta^2 - 96*E2^2*delta^4 - 96*E2^2*delta^3 - 48*E2*delta^4 + 48*E2*delta^2 - 256*delta^4 - 656*delta^3 - 400*delta^2)/(delta^2*(delta + 1)))*(Pi^2) +
  ((8/27)*(4*E1^3*E2^3*delta^4 + 25*E1^3*E2^3*delta^3 + 33*E1^3*E2^3*delta^2 + 38*E1^3*E2^3*delta + 26*E1^3*E2^3 + 2*E1^3*delta^4 - 3*E1^3*delta^3 - 9*E1^3*delta^2 + E1^3*delta + 2*E2^3*delta^4 - 3*E2^3*delta^3 - 9*E2^3*delta^2 + E2^3*delta + 9*delta^3 + 9*delta^2)/(delta^2*(delta + 1)))*(Zeta[3]) +
  (-4/243*(736*E1^3*E2^3*delta^2 + 1744*E1^3*E2^3*delta + 1008*E1^3*E2^3 + 504*E1^3*E2^2*delta^2 + 504*E1^3*E2^2*delta + 504*E1^3*E2*delta^2 + 504*E1^3*E2*delta - 260*E1^3*delta^2 - 579*E1^3*delta - 242*E1^3 + 504*E1^2*E2^3*delta^2 + 504*E1^2*E2^3*delta - 444*E1^2*E2*delta^2 - 684*E1^2*E2*delta - 240*E1^2*E2 + 504*E1*E2^3*delta^2 + 504*E1*E2^3*delta - 444*E1*E2^2*delta^2 - 684*E1*E2^2*delta - 240*E1*E2^2 + 288*E1*E2*delta^2 + 522*E1*E2*delta + 234*E1*E2 - 504*E1*delta^2 - 954*E1*delta - 450*E1 - 260*E2^3*delta^2 - 579*E2^3*delta - 242*E2^3 - 504*E2*delta^2 - 954*E2*delta - 450*E2)/(delta + 1))*(1) +
  (((8/3)*E1^3*E2^3 + (8/9)*E1^3 + (8/9)*E2^3 + 8/3))*(PolyLog[3, (E2 + 1)/(E1 + 1)]) +
  ((8/9)*(E1 - 1)*(E2 - 1)*(E1^2 + E1 + 1)*(E2^2 + E2 + 1))*(PolyLog[3, (E2 - 1)/(E1 - 1)]) +
  (-8/9*(E1 - 1)*(E2 - 1)*(E1^2 + E1 + 1)*(E2^2 + E2 + 1))*(PolyLog[3, (E2^2 - 1)/(E1^2 - 1)]) +
  (-8/9*(E1 - 1)*(E2 - 1)*(E1^2 + E1 + 1)*(E2^2 + E2 + 1))*(Log[E1 + 1]*PolyLog[2, (E2 - 1)/(E1 - 1)]) +
  ((8/9)*(E1 - 1)*(E2 - 1)*(E1^2 + E1 + 1)*(E2^2 + E2 + 1))*(Log[E2 + 1]*PolyLog[2, (E2 - 1)/(E1 - 1)]) +
  ((8/9)*(E1 + 1)*(E2 + 1)*(E1^2 - E1 + 1)*(E2^2 - E2 + 1))*(Log[E1 + 1]*PolyLog[2, (E2 + 1)/(E1 + 1)]) +
  (-8/9*(E1 + 1)*(E2 + 1)*(E1^2 - E1 + 1)*(E2^2 - E2 + 1))*(Log[E2 + 1]*PolyLog[2, (E2 + 1)/(E1 + 1)]) +
  (-4/27*(E1 - E2)*(12*E1^2*E2^2 - 13*E1^2 - 13*E1*E2 - 13*E2^2 - 12))*(PolyLog[2, (E2 + 1)/(E1 + 1)]) +
  ((4/27)*(E1 - E2)*(12*E1^2*E2^2 - 13*E1^2 - 13*E1*E2 - 13*E2^2 - 12))*(Log[E1 + 1]*Log[E1 - E2]) +
  (-4/27*(E1 - E2)*(12*E1^2*E2^2 - 13*E1^2 - 13*E1*E2 - 13*E2^2 - 12))*(Log[E1 - E2]*Log[E2 + 1]);

S0sym = Aterm[E1,E2] + Aterm[E2,E1] + Bterm;
