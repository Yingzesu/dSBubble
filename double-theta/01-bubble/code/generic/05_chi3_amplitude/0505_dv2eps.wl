(* ::Package:: *)
(* 0505_dv2eps.wl —— stage 05 之一：ε 符号化 DV 求导等式构建。

   任务（check 管线步骤 5 的 DV 环节，0421_build_direct_eqns.wl dv2 部分的
   ε 符号化 check 侧变体）：为 17 条 U 行（02_defn 已 ε 符号化）构建对 backend
   变量 {dsc3, ip1, ip2} 的求导等式（DV 机制：求导像整体作为独立积分符号进
   IBP 系统、系数乘积法则、实虚拆分），全部系数保持 ep 符号（4 自由变量
   dsc3/ip1/ip2/ep），供 05_reduce 交给 ratracer 重构 ε 符号化 DE 矩阵 Ξ(ep)，
   作为 ε-form 验证与 R̂(δ=7) 提取的数据源（输运步骤 5 的核心输入）。

   与 0421 的差别：ep 留符号（eta=delta*ep；c4/c9/c10/c57 含 ε）；probeRules
   改 {dim->3-2ep, alpha1->7ep, alpha2->7ep, beta1->0, beta2->0}（论文 χ³
   轨迹代换，ep=1/13 时＝引擎原跑值 dim=37/13、alpha=7/13）；数值点对表在
   ep->1/13 处与引擎数值列（cre/cim）核对；成员 B 名/相位按 02_export 新
   integral_map＋manifest 解析（jkey 规范化匹配，与 02_defn 同口径）。
   两道硬自检：
     [a] rowsJ 重建的 phU/coeffsB 与 02_defn 的 u_map.tsv（ε 符号）逐成员精确
         一致（defn 侧复算防漂移）；
     [b] 102 块 dv2 与旧存档 CDE_DIRECT/dv2.eqns（ε=1/13 数值版）逐项对表：
         新旧行名经 jkey 桥接（旧 jbmap 与新 integral_map 反查），双方按各自
         DV 项系数归一后逐项 Together 恒等——ε 符号化正确性的直接验证
         （02_defn 对表 43/43 的 dv2 对应物）。

   输入：CHI3_AMPRT/02_export_<tag>/{integral_map.tsv, dsibp-export-manifest.wl,
         u_map.tsv}；CDE_DIRECT/{members.tsv, contacts.tsv, deriv_members.tsv,
         jbmap.tsv, dv2.eqns}（引擎输出为 α/β/dim 符号，直接复用）。
   输出：CHI3_AMPRT/05_dv2eps_<tag>/{dv2_eps.eqns, keep_eps.txt,
         dv2_map_eps.tsv, dv2eps_report.txt}。
   旋钮：B2T_MLCHI3_TAG（与 02_export 一致，缺省 mlchi3）、B2T_MLCHI3_DELTA
         （缺省 7）、B2T_OVERWRITE=1 才允许覆盖已存在的 dv2_eps.eqns。
   退出码：0 成功；1 输入缺失；2 断言失败（相位/实性/分母类/计数/对表）。UTF-8
   （经 run_0505_dv2eps.wl ASCII runner 调用）。 *)


(* ::Chapter:: *)
(*路径与输入读取*)

(* 任务根＝本脚本上溯 4 级（01-bubble/test/check_massless_bubble/）。 *)
Get[FileNameJoin[{Nest[DirectoryName, AbsoluteFileName[$InputFileName], 5],
    "common", "paths.wl"}]];
$HistoryLength = 0;

mlchiTag = Environment["B2T_MLCHI3_TAG"];
If[! StringQ[mlchiTag] || StringLength[mlchiTag] == 0, mlchiTag = "mlchi3"];
deltaEnv = Environment["B2T_MLCHI3_DELTA"];
delta = If[StringQ[deltaEnv] && StringLength[deltaEnv] > 0,
   ToExpression[deltaEnv], 7];
If[! NumberQ[delta],
  Print["[mlchi-dv2] B2T_MLCHI3_DELTA 须为数：", deltaEnv]; Exit[1]];
expDir = FileNameJoin[{P["CHI3_AMPRT"], "02_export_" <> mlchiTag}];
outDir = FileNameJoin[{P["CHI3_AMPRT"], "05_dv2eps_" <> mlchiTag}];

mapPath = FileNameJoin[{expDir, "integral_map.tsv"}];
manPath = FileNameJoin[{expDir, "dsibp-export-manifest.wl"}];
umapPath = FileNameJoin[{expDir, "u_map.tsv"}];
memPath = FileNameJoin[{P["CDE_DIRECT"], "members.tsv"}];
conPath = FileNameJoin[{P["CDE_DIRECT"], "contacts.tsv"}];
derivPath = FileNameJoin[{P["CDE_DIRECT"], "deriv_members.tsv"}];
oldJbPath = FileNameJoin[{P["CDE_DIRECT"], "jbmap.tsv"}];
oldDvPath = FileNameJoin[{P["CDE_DIRECT"], "dv2.eqns"}];
Scan[
  If[! FileExistsQ[#],
    Print["[mlchi-dv2] 失败：缺 ", #, "（先跑 02_export／02_defn）"]; Exit[1]] &,
  {mapPath, manPath, umapPath, memPath, conPath, derivPath, oldJbPath, oldDvPath}];
If[FileExistsQ[FileNameJoin[{outDir, "dv2_eps.eqns"}]] &&
    Environment["B2T_OVERWRITE"] =!= "1",
  Print["[mlchi-dv2] 拒绝执行：dv2_eps.eqns 已存在（B2T_OVERWRITE=1 覆盖）"];
  Exit[1]];
If[! DirectoryQ[outDir], CreateDirectory[outDir, CreateIntermediateDirectories -> True]];

logLines = {};
log[x___] := (logLines = Append[logLines, StringRiffle[{x}, " "]]; Print[x];);
hard[msg_] := (log["FATAL ", msg];
   writeText[FileNameJoin[{outDir, "dv2eps_report.txt"}], StringRiffle[logLines, "\n"]];
   Exit[2]);
normKey[s_] := StringDelete[s, WhitespaceCharacter];


(* ::Section::Closed:: *)
(*写盘工具、共轭实性判定与 backend 常量*)

writeBytes[path_, bytes_] := Module[{str = OpenWrite[path, BinaryFormat -> True]},
   BinaryWrite[str, bytes]; Close[str]; Null];
writeText[path_, s_] := writeBytes[path, Select[ToCharacterCode[s, "UTF8"], # != 13 &]];
conj[expr_] := expr /. Complex[re_, im_] :> Complex[re, -im];
realQ[expr_] := TrueQ[Together[expr - conj[expr]] === 0];
rePart[expr_] := Together[(expr + conj[expr])/2];
imPart[expr_] := Together[(expr - conj[expr])/(2 I)];
polyStr[expr_] := ToString[InputForm[Together[expr]]];
term[name_, coeff_] := name <> "*(" <> polyStr[coeff] <> ")";
varDenQ[expr_] := ! FreeQ[Denominator[Together[expr]], dsc3 | ip1 | ip2];

(* ε 符号化代换：引擎系数（α/β/dim 符号）→ 4 自由变量；ep=1/13 时还原引擎
   原跑值（dim=37/13、alpha1=alpha2=7/13、beta=0）。 *)
probeRulesEps = {dim -> 3 - 2 ep, alpha1 -> 7 ep, alpha2 -> 7 ep,
   beta1 -> 0, beta2 -> 0};
toBackend = {ss11 -> dsc3, P1 -> -I ip1, P2 -> -I ip2};
numPoint = {dsc3 -> 17/7, ip1 -> 23/9, ip2 -> 29/11};


(* ::Section::Closed:: *)
(*新 integral_map 与 manifest 相位：jkey -> bname/id/phase*)

(* integral_map.tsv 列：id、bname、sector、jkey（InputForm 带空格，规范化比对）。 *)
mapRows = Rest[Import[mapPath, "TSV"]];
If[Length[mapRows] < 4000, hard["integral_map 行数 " <> ToString[Length[mapRows]] <> " 异常"]];
jbn = Association[normKey[#[[4]]] -> #[[2]] & /@ mapRows];
jid = Association[normKey[#[[4]]] -> ToExpression[#[[1]]] & /@ mapRows];
If[Length[jbn] =!= Length[mapRows],
  hard["integral_map jkey 去重后 " <> ToString[Length[jbn]] <> " != " <> ToString[Length[mapRows]]]];

manAssoc = Quiet@Check[Get[manPath], $Failed];
If[manAssoc === $Failed, hard["manifest Get 失败"]];
phaseRules = Lookup[Lookup[manAssoc, "gaussianPhaseGauge", <||>],
   "integralPhaseRules", {}];
If[Length[phaseRules] < 4000, hard["manifest integralPhaseRules 行数异常"]];
idToPhase = Association[phaseRules];
jkeyPhase[s_String] := Lookup[idToPhase, Lookup[jid, normKey[s], -1], -1];
nPhaseBad = Select[Keys[jbn], (jkeyPhase[#] =!= 0 && jkeyPhase[#] =!= 1) &] // Length;
If[nPhaseBad > 0, hard["jkey 相位缺失 " <> ToString[nPhaseBad] <> " 个"]];
log["[1] integral_map ", ToString[Length[mapRows]], " 行；相位全对上"];


(* ::Section::Closed:: *)
(*成员/接触表（存档 name->jkey/engIdx）；B 名/相位取新表*)

mkNameKey[path_] := Module[{rows = Rest[Import[path, "TSV"]]},
   Association[#1 -> normKey[#2] & @@@ rows]];
mkNameEng[path_] := Module[{rows = Rest[Import[path, "TSV"]]},
   Association[#1 -> ToExpression[#5] & @@@ rows]];
nameToKey = Join[mkNameKey[memPath], mkNameKey[conPath]];
nameEngIdx = Join[mkNameEng[memPath], mkNameEng[conPath]];
If[Length[nameToKey] =!= 19,
  hard["成员+接触 " <> ToString[Length[nameToKey]] <> " != 19"]];
memB[nm_] := Lookup[jbn, Lookup[nameToKey, nm, ""], ""];
memPh[nm_] := jkeyPhase[Lookup[nameToKey, nm, ""]];
missingMem = Select[Keys[nameToKey], memB[#] === "" &];
If[missingMem =!= {},
  hard["成员不在新 integral_map: " <> StringRiffle[missingMem, ","]]];
log["[2] 19 个成员/接触全部在新积分表内"];


(* ::Chapter:: *)
(*17 条 U 行系数（ε 符号化 rowsJ，同 02_defn）*)


(* ::Section::Closed:: *)
(*论文系数（ep 符号；delta 固定；v 行＝σ 像＝元组换向 + summ）*)

eta = delta*ep; ks = I (ip1 + ip2); KB = dsc3;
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


(* ::Section::Closed:: *)
(*逐行定 phU 与 coeffsB（I^{ph_m-phU} 后须为实）*)

phU = ConstantArray[Null, 17];
coeffsTab = ConstantArray[<||>, 17];
Do[
  With[{spec = rowsJ[[i]][[2]], uName = rowsJ[[i]][[1]]},
   With[{try0 = Association[#1 -> Together[#2 I^memPh[#1]] & @@@ spec],
      try1 = Association[#1 -> Together[#2 I^(memPh[#1] - 1)] & @@@ spec]},
    If[And @@ (realQ /@ Values[try0]), phU[[i]] = 0,
     If[And @@ (realQ /@ Values[try1]), phU[[i]] = 1,
      hard[uName <> " 两种 phU 均不实（相位记账异常）"]]]];
   coeffsTab[[i]] =
     Association[#1 -> Together[#2 I^(memPh[#1] - phU[[i]])] & @@@ spec]],
  {i, 17}];


(* ::Section::Closed:: *)
(*自检 [a]：phU/coeffsB 与 02_defn 的 u_map.tsv 逐成员一致（ε 符号级）*)

oldURows = Rest[Import[umapPath, "TSV"]];
oldUBy = Association[
   #[[1]] -> <|"phU" -> ToExpression[#[[2]]],
     "members" -> Association[
        StringSplit[#, ":", 2][[1]] -> ToExpression[StringSplit[#, ":", 2][[2]]]
        & /@ StringSplit[#[[3]], ";"]]|> & /@ oldURows];
nChkA = 0; badChkA = {};
Do[
  With[{uName = rowsJ[[i]][[1]], spec = rowsJ[[i]][[2]], pu = phU[[i]]},
   With[{old = Lookup[oldUBy, uName, Missing["noRow"]]},
    If[MissingQ[old], AppendTo[badChkA, {uName, "u_map 无行"}]; Continue[]];
    If[old["phU"] =!= pu, AppendTo[badChkA, {uName, "phU 不一致"}]];
    Do[
     With[{nm = spec[[j, 1]]},
      With[{newC = Lookup[coeffsTab[[i]], nm],
        oldC = Lookup[old["members"], memB[nm], Missing["noCoeff"]]},
       nChkA++;
       If[MissingQ[oldC] || ! TrueQ[Together[newC - oldC] === 0],
        AppendTo[badChkA, {uName, nm, ToString[InputForm[newC]],
          ToString[InputForm[oldC]], ToString[memB[nm]]}]]]],
     {j, Length[spec]}]]],
  {i, 17}];
If[badChkA =!= {},
  hard["自检[a] 对表 u_map 失败 " <> ToString[Length[badChkA]] <> " 项，首例 " <>
    ToString[badChkA[[1]]]]];
log["[3] 自检[a]：phU/coeffsB 与 02_defn u_map 逐成员一致（", ToString[nChkA], " 项）"];


(* ::Chapter:: *)
(*deriv_members.tsv：引擎行解析（probeRulesε 代换＋数值点对表）*)


(* ::Section::Closed:: *)
(*引擎行 -> {engIdx, 引擎变量} -> {后代 jkey, backend 系数}*)

(* 列＝idx、var、jkey、coeffSymbolic、coeffRe、coeffIm、status；系数为
   α/β/dim 符号（实际只出现 beta2），代入 probeRulesEps 后转 backend。
   数值点对表：cb 在 ep->1/13（引擎原跑 ε）与引擎数值列 cre+I cim 恒等。 *)
rawD = StringReplace[Import[derivPath, "Text"], "\r\n" -> "\n"];
dRows = Select[StringSplit[rawD, "\n"], StringLength[#] > 0 &];
eng = Association[]; nChk = 0; badChk = {};
Scan[
  With[{parts = StringSplit[#, "\t"], ln = #},
   With[{fld = StringDelete[#, "\""] & /@ parts},
    If[Length[fld] =!= 7, hard["引擎行列数 " <> ToString[Length[fld]] <> ": " <> ln]];
    With[{idx = ToExpression[fld[[1]]], var = fld[[2]], jk = normKey[fld[[3]]],
       cs = ToExpression[fld[[4]]], cre = ToExpression[fld[[5]]],
       cim = ToExpression[fld[[6]]], st = fld[[7]]},
     If[st =!= "ok", hard["引擎行状态 " <> st]];
     If[! SubsetQ[{dim, alpha1, alpha2, beta1, beta2, ss11, P1, P2}, Variables[cs]],
      hard["coeffSymbolic 意外符号: " <> ToString[InputForm[cs]]]];
     With[{cb = Together[cs /. probeRulesEps /. toBackend]},
      If[jk =!= "ZERO",
       If[! KeyExistsQ[jbn, jk], hard["后代不在新积分表: " <> jk]];
       eng[{idx, var}] = Append[Lookup[eng, Key[{idx, var}], {}], {jk, cb}]];
      nChk++;
      If[! TrueQ[Together[(cb /. numPoint /. ep -> 1/13) - (cre + I cim)] === 0],
       AppendTo[badChk, {idx, var, jk}]]]]]] &,
  dRows];
If[badChk =!= {},
  hard["数值点对表失败 " <> ToString[Length[badChk]] <> " 行，首例 " <> ToString[badChk[[1]]]]];
log["[4] deriv_members ", ToString[Length[dRows]], " 行全部 ok；ep=1/13 数值点对表 ",
  ToString[nChk], " 行零残差"];


(* ::Chapter:: *)
(*dv2 组装：逐 (U 行, backend 变量) 累积 A_k 并实虚拆分*)


(* ::Section::Closed:: *)
(*A_k 累积：d(c^B)/dv + Σ c^B·引擎行·链规则·相位*)

(* quad＝{backend 变量名, backend 符号, 引擎变量名, 链规则因子}：
   ∂/∂dsc3=∂/∂ss11、∂/∂ip1=-I∂/∂P1、∂/∂ip2=-I∂/∂P2。 *)
varsBE = {{"dsc3", dsc3, "ss11", 1}, {"ip1", ip1, "P1", -I}, {"ip2", ip2, "P2", -I}};
dvName[k_] := Module[{d1 = Mod[k - 1, 99] + 1, d2 = Quotient[k - 1, 99] + 1},
   If[d2 > 99, hard["DV 序号超界 " <> ToString[k]]];
   "DV[" <> ToString[d1] <> "," <> ToString[d2] <> "]"];

dvLines = {}; dvMap = {"k\tdvname\tuName\tvar\thalf\tisZero"};
badDen = {};
k = 0; nZero = 0;
Do[
  With[{spec = rowsJ[[i]][[2]], uName = rowsJ[[i]][[1]], pu = phU[[i]]},
   Do[
    With[{vname = quad[[1]], vsym = quad[[2]], evar = quad[[3]], chi = quad[[4]]},
     acc = <||>;
     Do[
      With[{nm = ms[[1]], phm = memPh[ms[[1]]],
        cfB = Lookup[coeffsTab[[i]], ms[[1]]],
        bn = memB[ms[[1]]], eidx = Lookup[nameEngIdx, ms[[1]]]},
       acc[bn] = Lookup[acc, bn, 0] + D[cfB, vsym];
       Scan[
        With[{jk = #[[1]], cb = #[[2]]},
          With[{bnk = Lookup[jbn, jk], phk = jkeyPhase[jk]},
            If[bnk === Missing["KeyAbsent"] || phk < 0,
             hard["后代查名/相位失败 " <> jk]];
            acc[bnk] = Lookup[acc, bnk, 0] + Together[cfB cb chi I^(phk - phm)]]] &,
        Lookup[eng, Key[{eidx, evar}], {}]]],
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

If[k =!= 102, hard["dv2 计数 " <> ToString[k] <> " != 102"]];
If[badDen =!= {},
  hard["运动学变量分母系数 " <> ToString[Length[badDen]] <> " 处，首例 " <> ToString[badDen[[1]]]]];


(* ::Chapter:: *)
(*落盘与自检 [b]：对表旧存档 dv2.eqns（ε=1/13 数值版）*)


(* ::Section::Closed:: *)
(*写 dv2_eps.eqns / keep_eps.txt / dv2_map_eps.tsv*)

writeText[FileNameJoin[{outDir, "dv2_eps.eqns"}],
  StringRiffle[dvLines, "\n\n"] <> "\n\n"];
writeText[FileNameJoin[{outDir, "dv2_map_eps.tsv"}], StringRiffle[dvMap, "\n"] <> "\n"];
keepLines = Table["CO[" <> dvName[j] <> ",*]", {j, 102}];
writeText[FileNameJoin[{outDir, "keep_eps.txt"}], StringRiffle[keepLines, "\n"] <> "\n"];
log["[5] dv2_eps.eqns 102 块（零块 ", ToString[nZero], "）；keep_eps.txt 102 target"];


(* ::Section::Closed:: *)
(*旧存档逐项对表：jkey 桥接新旧行名，按 DV 项归一后恒等比较*)

(* 旧 dv2.eqns 块＝"名*(系数)" 行串（与本次同 writer 格式）；旧行名经旧
   jbmap（jkey->旧 B 名）反查 jkey，新行名经新 integral_map 反查 jkey，
   双方各除以本块 DV 项系数（方程齐次，归一后可比），ep->1/13 逐项恒等。 *)
oldJbRows = Rest[Import[oldJbPath, "TSV"]];
oldBToKey = Association[normKey[#2] -> normKey[#1] & @@@ oldJbRows];
newBToKey = Association[#[[2]] -> normKey[#[[4]]] & /@ mapRows];
oldRaw = StringReplace[Import[oldDvPath, "Text"], "\r\n" -> "\n"];
oldBlocks = Select[StringSplit[oldRaw, "\n\n"], StringLength[StringTrim[#]] > 0 &];
If[Length[oldBlocks] =!= 102,
  hard["旧存档 dv2 块数 " <> ToString[Length[oldBlocks]] <> " != 102"]];
parseBlock[blk_String] := Module[{lines, prs},
   lines = Select[StringSplit[blk, "\n"], StringLength[StringTrim[#]] > 0 &];
   prs = {};
   Scan[
    With[{p = StringPosition[#, "*("]},
     If[p === {}, hard["旧 dv2 行无 *( 分隔：" <> #]];
     With[{nm = StringTake[#, p[[1, 1]] - 1],
        cstr = StringTake[#, {p[[1, 2]] + 1, -2}]},
      AppendTo[prs, {nm, ToExpression[cstr]}]]] &,
    lines];
   Association[#[[1]] -> #[[2]] & /@ prs]];
oldByDv = Association[
   With[{pr = parseBlock[#]},
    With[{dvn = SelectFirst[Keys[pr], StringStartsQ[#, "DV["] &, Missing["none"]]},
     If[! StringQ[dvn], hard["旧 dv2 块无 DV 项"]];
     dvn -> pr]] & /@ oldBlocks];
newByDv = Association[
   With[{pr = parseBlock[#]},
    With[{dvn = SelectFirst[Keys[pr], StringStartsQ[#, "DV["] &, Missing["none"]]},
     If[! StringQ[dvn], hard["新 dv2 块无 DV 项"]];
     dvn -> pr]] & /@ dvLines];
nChkB = 0; badChkB = {};
Scan[
  With[{dvn = #[[1]]},
   With[{oldPr = #[[2]], newPr = Lookup[newByDv, dvn, Missing["noBlock"]]},
    If[MissingQ[newPr], AppendTo[badChkB, {dvn, "新侧块缺失"}]; Return[]];
    With[{lamO = Lookup[oldPr, dvn, 0],
      lamN = Lookup[newPr, dvn, 0] /. ep -> 1/13},
     If[lamO === 0 || lamN === 0,
      AppendTo[badChkB, {dvn, "DV 项系数为零"}]; Return[]];
     With[{normO = Association[
         (normKey[Lookup[oldBToKey, #1, #1]] -> Together[#2/lamO]) & @@@
          Select[Normal[oldPr], #[[1]] =!= dvn &]],
        normN = Association[
         (Lookup[newBToKey, #1, #1] -> Together[(#2 /. ep -> 1/13)/lamN]) & @@@
          Select[Normal[newPr], #[[1]] =!= dvn &]]},
      With[{missingOld = Complement[Keys[normO], Keys[normN]],
        missingNew = Complement[Keys[normN], Keys[normO]]},
       If[missingOld =!= {} || missingNew =!= {},
        AppendTo[badChkB, {dvn, "项集不一致",
          ToString[First[missingOld, ""]], ToString[First[missingNew, ""]]}]; Return[]];
       Scan[
        With[{kk = #[[1]], vv = #[[2]]},
         nChkB++;
         If[! TrueQ[Together[vv - Lookup[normN, kk]] === 0],
          AppendTo[badChkB, {dvn, kk}]]] &,
        Normal[normO]]]]]]] &,
  Normal[oldByDv]];
If[badChkB =!= {},
  hard["自检[b] 对表旧 dv2 失败 " <> ToString[Length[badChkB]] <> " 项，首例 " <>
    ToString[badChkB[[1]]]]];
log["[6] 自检[b]：与旧存档 dv2.eqns 逐项对表（jkey 桥接，DV 项归一）",
  ToString[nChkB], " 项全部恒等"];

AppendTo[logLines, "[7] done"];
writeText[FileNameJoin[{outDir, "dv2eps_report.txt"}], StringRiffle[logLines, "\n"]];
log["[7] done"];
Exit[0]
