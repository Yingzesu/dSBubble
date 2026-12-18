(* ::Package:: *)
(* 0421_build_direct_eqns.wl —— 直接路线第二步：生成 U 基定义等式与 DV 求导等式。
   输入（0420 产物，01-bubble/tmp_results/directu_<stage>/）：
     members.tsv / contacts.tsv / jbmap.tsv / deriv_members.tsv
   输出（同目录）：
     defn.eqns   17 条 U[i]*(L) + Σ bname*(-L c^B)：U 基进入 IBP 系统（B 框架实系数，
                 乘分母 LCM 后全多项式；等式含义＝U^B_i = Σ c^B_m bname_m）
     dv2.eqns    17×3×2 条 DV*(L) + Σ bname*(-L A_k)：d(U^B_i)/dv_backend 的实虚拆分，
                 A_k 含系数求导乘积法则（D[c^B]/dv + Σ c^B·引擎行·链规则·相位）
     keep2.txt   target＝仅 DV 名（CO[DV[..],*]）
     u_map.tsv / dv2_map.tsv / build_report.txt
   口径：U_i ＝论文 shortCandidates（cde.wl）在双 theta J 成员上的组合
   （接触 i^{n-1}、BTop i^{Σa}(J±)/2；v 行＝σ 分支像＝元组换向后 summ，
   §10(A) 恒等式）；backend 变量 {dsc3,ip1,ip2}，k1+k2=ks=I(ip1+ip2)、K=dsc3；
   J[id]=I^phase[id]·B[id]（manifest 相位约定）；U^B_i=I^{-phU_i} U_i，phU 逐行
   自检（I^{ph_m-phU} 后系数须实）；求导链规则 ∂/∂dsc3=∂/∂ss11、
   ∂/∂ip1=-I ∂/∂P1、∂/∂ip2=-I ∂/∂P2。数值点对表逐行核对（引擎 coeffRe/Im）。 *)

$HistoryLength = 0;
projectRoot = Nest[DirectoryName, AbsoluteFileName[$InputFileName], 5];
stageEnv = Environment["B2T_DE_STAGE"];
stageTag = If[StringQ[stageEnv] && StringLength[stageEnv] > 0, stageEnv, "02_de_lsde"];
outDir = FileNameJoin[{projectRoot, "bubble", "tmp_results", "directu_" <> stageTag}];
logLines = {};
log[x___] := (logLines = Append[logLines, StringRiffle[{x}, " "]]; Print[x];);
hard[msg_] := (log["FATAL ", msg];
   writeText[FileNameJoin[{outDir, "build_report.txt"}], StringRiffle[logLines, "\n"]];
   Exit[1]);


(* ::Chapter:: *)
(*常量与输入读取*)


(* ::Section::Closed:: *)
(*backend 常量、探针规则、共轭拆分与 LF 写盘工具*)
ep = 1/13; delta = 7; eta = delta*ep;
ks = I (ip1 + ip2); KB = dsc3;
probeRules = {dim -> 37/13, alpha1 -> 7/13, alpha2 -> 7/13, beta1 -> 0, beta2 -> 0};
toBackend = {ss11 -> dsc3, P1 -> -I ip1, P2 -> -I ip2};
numPoint = {dsc3 -> 17/7, ip1 -> 23/9, ip2 -> 29/11};
conj[expr_] := expr /. Complex[re_, im_] :> Complex[re, -im];
realQ[expr_] := TrueQ[Together[expr - conj[expr]] === 0];
rePart[expr_] := Together[(expr + conj[expr])/2];
imPart[expr_] := Together[(expr - conj[expr])/(2 I)];
polyStr[expr_] := ToString[InputForm[Together[expr]]];
term[name_, coeff_] := name <> "*(" <> polyStr[coeff] <> ")";
varDenQ[expr_] := ! FreeQ[Denominator[Together[expr]], dsc3 | ip1 | ip2];
writeBytes[path_, bytes_] := Module[{str = OpenWrite[path, BinaryFormat -> True]},
   BinaryWrite[str, bytes]; Close[str]; Null];
writeText[path_, s_] := writeBytes[path, Select[ToCharacterCode[s, "UTF8"], # != 13 &]];


(* ::Section::Closed:: *)
(*jbmap：jkey -> bname/phase；成员与接触表*)
jbRows = Rest[Import[FileNameJoin[{outDir, "jbmap.tsv"}], "TSV"]];
jbn = Association[#1 -> #2 & @@@ jbRows];
jph = Association[#1 -> ToExpression[#3] & @@@ jbRows];
(* integral_map 无表头：4231 行真实积分（id 19..4249；id 1..18 为 userMI
   保留槽，不在表内）。stage summary 的 integralCount 4248 是另一口径，
   勿混用（10-29 分层教训）。 *)
If[Length[jbn] =!= 4231, hard["jbmap 去重后 " <> ToString[Length[jbn]] <> " != 4231"]];

mkTab[path_] := Module[{rows = Rest[Import[path, "TSV"]]},
   Association[#1 -> <|"jkey" -> #2, "phase" -> ToExpression[#3],
      "bname" -> #4, "engIdx" -> ToExpression[#5]|> & @@@ rows]];
c = Join[mkTab[FileNameJoin[{outDir, "members.tsv"}]],
   mkTab[FileNameJoin[{outDir, "contacts.tsv"}]]];
If[Length[c] =!= 19, hard["成员+接触 " <> ToString[Length[c]] <> " != 19"]];
memPh[nm_] := Lookup[Lookup[c, nm], "phase"];
log["[1] jbmap 4231；成员+接触 19"];


(* ::Section::Closed:: *)
(*deriv_members.tsv：符号系数 -> backend，数值点对表*)
rawD = StringReplace[Import[FileNameJoin[{outDir, "deriv_members.tsv"}], "Text"], "\r\n" -> "\n"];
dRows = Select[StringSplit[rawD, "\n"], StringLength[#] > 0 &];
eng = Association[]; nChk = 0; badChk = {};
Scan[
  With[{parts = StringSplit[#, "\t"], ln = #},
   With[{fld = StringDelete[#, "\""] & /@ parts},
    If[Length[fld] =!= 7, hard["引擎行列数 " <> ToString[Length[fld]] <> ": " <> ln]];
    With[{idx = ToExpression[fld[[1]]], var = fld[[2]], jk = StringDelete[fld[[3]], " "],
       cs = ToExpression[fld[[4]]], cre = ToExpression[fld[[5]]], cim = ToExpression[fld[[6]]],
       st = fld[[7]]},
     If[st =!= "ok", hard["引擎行状态 " <> st]];
     If[! SubsetQ[{dim, alpha1, alpha2, beta1, beta2, ss11, P1, P2}, Variables[cs]],
      hard["coeffSymbolic 意外符号: " <> ToString[InputForm[cs]]]];
     With[{cb = Together[cs /. probeRules /. toBackend]},
      If[jk =!= "ZERO",
       If[! KeyExistsQ[jbn, jk], hard["后代不在积分表: " <> jk]];
       eng[{idx, var}] = Append[Lookup[eng, Key[{idx, var}], {}], {jk, cb}]];
      nChk++;
      If[! TrueQ[Together[(cb /. numPoint) - (cre + I cim)] === 0],
       AppendTo[badChk, {idx, var, jk}]]]]]] &,
  dRows];
If[badChk =!= {},
 hard["数值点对表失败 " <> ToString[Length[badChk]] <> " 行，首例 " <> ToString[badChk[[1]]]]];
log["[1] deriv_members ", ToString[Length[dRows]], " 行全部 ok；数值点对表 ", ToString[nChk], " 行零残差"];


(* ::Chapter:: *)
(*17 条 U 定义（J 框架成员系数 -> B 框架实系数）*)


(* ::Section::Closed:: *)
(*论文系数（backend 变量；v 行＝σ 像＝元组换向 + summ）*)
c4 = eta^2 KB/ep; c57 = 2 delta (2 ep - 1); c9 = eta^2/ep; c10 = eta^2 KB;

rowsJ = {
   {"u1", {{"c11", (1 - 2 ep)^2 ks/(ep^2 KB) I^(-1)}}},
   {"u2", {{"c12", (4 ep - 1) ks/ep I^(-1)}}},
   {"u3", {{"c22", KB ks I^(-1)}}},
   {"u4", {{"p_0m1_b12", c4 I^(-1)/2}, {"m_0m1_b12", -c4 I^(-1)/2},
      {"p_m10_b12", -c4 I^(-1)/2}, {"m_m10_b12", c4 I^(-1)/2},
      {"p_mm1_b13", -c4 I^(-2)/2}, {"m_mm1_b13", c4 I^(-2)/2}}},
   {"u5", {{"p_0m1_b11", c57 I^(-1)/2}, {"m_0m1_b11", -c57 I^(-1)/2}}},
   {"u6", {{"p_m10_b11", c57 I^(-1)/2}, {"m_m10_b11", -c57 I^(-1)/2}}},
   {"u7", {{"p_0m1_b12", -eta KB I^(-1)/2}, {"m_0m1_b12", eta KB I^(-1)/2}}},
   {"u8", {{"p_m10_b12", eta KB I^(-1)/2}, {"m_m10_b12", -eta KB I^(-1)/2}}},
   {"u9", {{"p_mm1_b03", -c9 I^(-2)/2}, {"m_mm1_b03", c9 I^(-2)/2},
      {"p_mm1_b12", (4 ep - 1) c9 I^(-2)/2}, {"m_mm1_b12", -(4 ep - 1) c9 I^(-2)/2}}},
   {"u10", {{"p_mm1_b22", c10 I^(-2)/2}, {"m_mm1_b22", -c10 I^(-2)/2}}},
   {"v4", {{"p_m10_b12", c4 I^(-1)/2}, {"m_m10_b12", c4 I^(-1)/2},
      {"p_0m1_b12", -c4 I^(-1)/2}, {"m_0m1_b12", -c4 I^(-1)/2},
      {"p_mm1_b13", -c4 I^(-2)/2}, {"m_mm1_b13", -c4 I^(-2)/2}}},
   {"v5", {{"p_m10_b11", c57 I^(-1)/2}, {"m_m10_b11", c57 I^(-1)/2}}},
   {"v6", {{"p_0m1_b11", c57 I^(-1)/2}, {"m_0m1_b11", c57 I^(-1)/2}}},
   {"v7", {{"p_m10_b12", -eta KB I^(-1)/2}, {"m_m10_b12", -eta KB I^(-1)/2}}},
   {"v8", {{"p_0m1_b12", eta KB I^(-1)/2}, {"m_0m1_b12", eta KB I^(-1)/2}}},
   {"v9", {{"p_mm1_b03", -c9 I^(-2)/2}, {"m_mm1_b03", -c9 I^(-2)/2},
      {"p_mm1_b12", (4 ep - 1) c9 I^(-2)/2}, {"m_mm1_b12", (4 ep - 1) c9 I^(-2)/2}}},
   {"v10", {{"p_mm1_b22", c10 I^(-2)/2}, {"m_mm1_b22", c10 I^(-2)/2}}}};

If[Length[rowsJ] =!= 17, hard["rowsJ " <> ToString[Length[rowsJ]]]];
missingNames = Complement[Union[Cases[rowsJ, {nm_String, _} :> nm, {3}]], Keys[c]];
If[missingNames =!= {}, hard["rowsJ 引用未知成员: " <> ToString[missingNames]]];


(* ::Section::Closed:: *)
(*逐行定 phU（I^{ph_m-phU} 后须为实）并写 defn.eqns*)
defLines = {}; uMap = {"uName\tphU\tmembers"}; badDen = {};
phU = ConstantArray[Null, 17];
Do[
  With[{spec = rowsJ[[i]][[2]], uName = rowsJ[[i]][[1]]},
   With[{try0 = Association[#1 -> Together[#2 I^memPh[#1]] & @@@ spec],
      try1 = Association[#1 -> Together[#2 I^(memPh[#1] - 1)] & @@@ spec]},
    If[And @@ (realQ /@ Values[try0]), phU[[i]] = 0,
     If[And @@ (realQ /@ Values[try1]), phU[[i]] = 1,
      hard[uName <> " 两种 phU 均不实（相位记账异常）"]]]];
   With[{coeffsB = Association[#1 -> Together[#2 I^(memPh[#1] - phU[[i]])] & @@@ spec]},
    If[! And @@ (realQ /@ Values[coeffsB]), hard[uName <> " coeffB 不实"]];
    With[{L = Together[PolynomialLCM @@ (Denominator /@ Values[coeffsB])]},
     If[varDenQ[L], AppendTo[badDen, {"defnL", uName, "U"}]];
     AppendTo[defLines, StringRiffle[
        Prepend[Table[
          With[{bn = Lookup[Lookup[c, nm], "bname"], cc = Together[-L coeffsB[nm]]},
           If[varDenQ[cc], AppendTo[badDen, {"defn", uName, bn}]];
           term[bn, cc]], {nm, Keys[coeffsB]}],
         term["U[" <> ToString[i] <> "]", L]], "\n"]];
     AppendTo[uMap, uName <> "\t" <> ToString[phU[[i]]] <> "\t" <>
        StringRiffle[Table[
          Lookup[Lookup[c, nm], "bname"] <> ":" <> polyStr[coeffsB[nm]], {nm, Keys[coeffsB]}],
         ";"]]]]],
  {i, 17}];
writeText[FileNameJoin[{outDir, "defn.eqns"}], StringRiffle[defLines, "\n\n"] <> "\n\n"];
writeText[FileNameJoin[{outDir, "u_map.tsv"}], StringRiffle[uMap, "\n"] <> "\n"];
log["[2] defn.eqns 17 块；phU = ", InputForm[phU]];


(* ::Chapter:: *)
(*dv2：逐 (U 行, 变量) 组装 A_k（含系数求导乘积法则）并实虚拆分*)


(* ::Section::Closed:: *)
(*A_k 累积：d(c^B)/dv + Σ c^B·d(bname)/dv（引擎行×链规则×相位）*)
varsBE = {{"dsc3", dsc3, "ss11", 1}, {"ip1", ip1, "P1", -I}, {"ip2", ip2, "P2", -I}};
dvName[k_] := Module[{d1 = Mod[k - 1, 99] + 1, d2 = Quotient[k - 1, 99] + 1},
   If[d2 > 99, hard["DV 序号超界 " <> ToString[k]]];
   "DV[" <> ToString[d1] <> "," <> ToString[d2] <> "]"];

dvLines = {}; dvMap = {"k\tdvname\tuName\tvar\thalf\tisZero"};
k = 0; nZero = 0;
Do[
  With[{spec = rowsJ[[i]][[2]], uName = rowsJ[[i]][[1]], pu = phU[[i]]},
   Do[
    With[{vname = quad[[1]], vsym = quad[[2]], evar = quad[[3]], chi = quad[[4]]},
     acc = <||>;
     Do[
      With[{nm = ms[[1]], phm = memPh[ms[[1]]],
        cfB = Together[ms[[2]] I^(memPh[ms[[1]]] - pu)],
        bn = Lookup[Lookup[c, ms[[1]]], "bname"]},
       acc[bn] = Lookup[acc, bn, 0] + D[cfB, vsym];
       Scan[
        With[{jk = #[[1]], cb = #[[2]]},
          With[{bnk = Lookup[jbn, jk], phk = Lookup[jph, jk]},
            acc[bnk] = Lookup[acc, bnk, 0] + Together[cfB cb chi I^(phk - phm)]]] &,
        Lookup[eng, Key[{Lookup[Lookup[c, ms[[1]]], "engIdx"], evar}], {}]]],
      {ms, spec}];
     With[{bns = Keys[acc],
        valsR = Table[rePart[Lookup[acc, bn]], {bn, Keys[acc]}],
        valsI = Table[imPart[Lookup[acc, bn]], {bn, Keys[acc]}]},
      Do[
       k++;
       With[{Ac = Select[Transpose[{bns, If[h == 0, valsR, valsI]}],
          ! TrueQ[#[[2]] === 0] &]},
        With[{dvn = dvName[k], zQ = Ac === {}},
         If[zQ,
          AppendTo[dvLines, dvn <> "*(1)"]; nZero++,
          With[{L = Together[PolynomialLCM @@ (Denominator /@ Ac[[All, 2]])]},
           AppendTo[dvLines, StringRiffle[
             Prepend[Table[
               With[{cc = Together[-L pr[[2]]]},
                If[varDenQ[cc], AppendTo[badDen, {"dv2", dvn, pr[[1]]}]];
                term[pr[[1]], cc]], {pr, Ac}],
              term[dvn, L]], "\n"]]]];
         AppendTo[dvMap, StringRiffle[{k, dvn, uName, vname, h, ToString[zQ]}, "\t"]]]],
       {h, {0, 1}}]]],
    {quad, varsBE}]],
  {i, 17}];


(* ::Chapter:: *)
(*收尾：断言汇总与报告*)
If[k =!= 102, hard["dv2 计数 " <> ToString[k] <> " != 102"]];
If[badDen =!= {},
 hard["变量分母系数 " <> ToString[Length[badDen]] <> " 处，首例 " <> ToString[badDen[[1]]]]];
writeText[FileNameJoin[{outDir, "dv2.eqns"}], StringRiffle[dvLines, "\n\n"] <> "\n\n"];
writeText[FileNameJoin[{outDir, "dv2_map.tsv"}], StringRiffle[dvMap, "\n"] <> "\n"];
keep2 = Table["CO[" <> dvName[j] <> ",*]", {j, 102}];
writeText[FileNameJoin[{outDir, "keep2.txt"}], StringRiffle[keep2, "\n"] <> "\n"];
log["[3] dv2.eqns 102 块（零块 ", ToString[nZero], "）；keep2.txt 102 target"];
AppendTo[logLines, "[4] defn+dv2 变量分母＝0 处（多项式系数达标）"];
writeText[FileNameJoin[{outDir, "build_report.txt"}], StringRiffle[logLines, "\n"]];
log["[4] done"];
Exit[0]
