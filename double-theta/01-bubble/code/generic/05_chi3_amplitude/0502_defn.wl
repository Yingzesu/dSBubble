(* ::Package:: *)
(* 0502_defn.wl —— stage 02 之三：ε 符号化 U 基定义等式。

   任务（check 管线步骤 2 的 defn 环节，0421_build_direct_eqns.wl 的 check 侧变体）：
     把论文 f 基（17 行 U）在双 theta J 成员上的组合写成 ratracer 方程：
       defn.eqns   17 块 "U[i]*(L) + Σ B[..]*(-L c^B)"：U 基进入 IBP 系统（B 框架
                   实系数，乘分母 LCM 后多项式；等式含义＝U^B_i = Σ c^B_m B_m）
       u_map.tsv   uName、phU、成员 B 名:coeffB（ε 符号，供后续阶段换相/装配）
     与 0421 的差别：ep 留符号（eta=delta*ep，c4/c9/c10/c57 依赖 ε），分母 LCM 含
     ep 幂（等式仍多项式，合法）；成员 B 名按本次 02_export 的新 integral_map 解析
     （jkey 规范化匹配）；成员相位读新 manifest 的 gaussianPhaseGauge
     .integralPhaseRules（J[id]==I^phase[id]*B[id]）。不含 0421 的 dv2 部分
     （χ³ check 无 DV 求导环节，DE 用已归档 CDE）。
     硬自检：ep=1/13 时全部 17 行 coeffsB 与旧存档 u_map（CDE_DIRECT/u_map.tsv，
     ep 数值版）逐成员精确相等（Together[new-old]===0），phU 一致——ε 符号化
     正确性的直接验证。
   口径：U_i ＝论文 shortCandidates（cde.wl）在双 theta J 成员上的组合（接触
     i^{n-1}、BTop i^{Σa}(J±)/2；v 行＝σ 分支像＝元组换向后 summ）；backend 变量
     {dsc3,ip1,ip2,ep}（ks=I(ip1+ip2)、KB=dsc3）。

   旋钮：B2T_MLCHI3_TAG（与 02_export 一致，缺省 mlchi3）、B2T_MLCHI3_DELTA
   （缺省 7）、B2T_OVERWRITE=1 才允许覆盖已存在的 defn.eqns。
   退出码：0 成功；1 输入缺失；2 相位记账/实性/分母类/对表断言失败。UTF-8（ASCII runner）。 *)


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
  Print["[mlchi-defn] B2T_MLCHI3_DELTA 须为数：", deltaEnv]; Exit[1]];
expDir = FileNameJoin[{P["CHI3_AMPRT"], "02_export_" <> mlchiTag}];

mapPath = FileNameJoin[{expDir, "integral_map.tsv"}];
manPath = FileNameJoin[{expDir, "dsibp-export-manifest.wl"}];
memPath = FileNameJoin[{P["CDE_DIRECT"], "members.tsv"}];
conPath = FileNameJoin[{P["CDE_DIRECT"], "contacts.tsv"}];
oldUMapPath = FileNameJoin[{P["CDE_DIRECT"], "u_map.tsv"}];
Scan[
  If[! FileExistsQ[#],
    Print["[mlchi-defn] 失败：缺 ", #, "（先跑 02_export）"]; Exit[1]] &,
  {mapPath, manPath, memPath, conPath, oldUMapPath}];
If[FileExistsQ[FileNameJoin[{expDir, "defn.eqns"}]] &&
    Environment["B2T_OVERWRITE"] =!= "1",
  Print["[mlchi-defn] 拒绝执行：defn.eqns 已存在（B2T_OVERWRITE=1 覆盖）"];
  Exit[1]];

logLines = {};
log[x___] := (logLines = Append[logLines, StringRiffle[{x}, " "]]; Print[x];);
hard[msg_] := (log["FATAL ", msg];
   writeText[FileNameJoin[{expDir, "defn_report.txt"}], StringRiffle[logLines, "\n"]];
   Exit[2]);
normKey[s_] := StringDelete[s, WhitespaceCharacter];


(* ::Section::Closed:: *)
(*写盘工具与共轭实性判定*)

writeBytes[path_, bytes_] := Module[{str = OpenWrite[path, BinaryFormat -> True]},
   BinaryWrite[str, bytes]; Close[str]; Null];
writeText[path_, s_] := writeBytes[path, Select[ToCharacterCode[s, "UTF8"], # != 13 &]];
conj[expr_] := expr /. Complex[re_, im_] :> Complex[re, -im];
realQ[expr_] := TrueQ[Together[expr - conj[expr]] === 0];
polyStr[expr_] := ToString[InputForm[Together[expr]]];
term[name_, coeff_] := name <> "*(" <> polyStr[coeff] <> ")";
kinDenQ[expr_] := ! FreeQ[Denominator[Together[expr]], dsc3 | ip1 | ip2];


(* ::Section::Closed:: *)
(*新 integral_map 与 manifest 相位：jkey -> bname/phase*)

(* integral_map.tsv 列：id、bname、sector、jkey（InputForm 带空格，规范化后比对）。 *)
mapRows = Rest[Import[mapPath, "TSV"]];
If[Length[mapRows] < 4000,
  hard["integral_map 行数 " <> ToString[Length[mapRows]] <> " 异常"]];
jbn = Association[normKey[#[[4]]] -> #[[2]] & /@ mapRows];
jid = Association[normKey[#[[4]]] -> ToExpression[#[[1]]] & /@ mapRows];
If[Length[jbn] =!= Length[mapRows],
  hard["integral_map jkey 去重后 " <> ToString[Length[jbn]] <> " != " <>
    ToString[Length[mapRows]]]];

manAssoc = Quiet@Check[Get[manPath], $Failed];
If[manAssoc === $Failed, hard["manifest Get 失败"]];
phaseRules = Lookup[Lookup[manAssoc, "gaussianPhaseGauge", <||>],
   "integralPhaseRules", {}];
If[Length[phaseRules] < 4000, hard["manifest integralPhaseRules 行数异常"]];
idToPhase = Association[phaseRules];
jkeyPhase[s_String] := Lookup[idToPhase, Lookup[jid, normKey[s], -1], -1];
nPhaseBad = Select[Keys[jbn], (jkeyPhase[#] =!= 0 && jkeyPhase[#] =!= 1) &] // Length;
If[nPhaseBad > 0,
  hard["jkey 相位缺失 " <> ToString[nPhaseBad] <> " 个（manifest 口径不符？）"]];
log["[1] integral_map ", ToString[Length[mapRows]], " 行；相位全对上"];


(* ::Section::Closed:: *)
(*成员与接触表：name -> jkey（旧存档）；B 名/相位取新表*)

mkNameKey[path_] := Module[{rows = Rest[Import[path, "TSV"]]},
   Association[#1 -> normKey[#2] & @@@ rows]];
mkNameOldB[path_] := Module[{rows = Rest[Import[path, "TSV"]]},
   Association[#1 -> #4 & @@@ rows]];
nameToKey = Join[mkNameKey[memPath], mkNameKey[conPath]];
nameToOldB = Join[mkNameOldB[memPath], mkNameOldB[conPath]];
If[Length[nameToKey] =!= 19,
  hard["成员+接触 " <> ToString[Length[nameToKey]] <> " != 19"]];
memB[nm_] := Lookup[jbn, Lookup[nameToKey, nm, ""], ""];
memPh[nm_] := jkeyPhase[Lookup[nameToKey, nm, ""]];
missingMem = Select[Keys[nameToKey], memB[#] === "" &];
If[missingMem =!= {},
  hard["成员不在新 integral_map: " <> StringRiffle[missingMem, ","]]];
log["[2] 19 个成员/接触全部在新积分表内"];


(* ::Chapter:: *)
(*17 条 U 定义（ε 符号化 rowsJ，成员系数 -> B 框架实系数）*)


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
     AppendTo[defLines, StringRiffle[
        Prepend[Table[
          With[{bn = memB[nm], cc = Together[-L coeffsB[nm]]},
           If[kinDenQ[cc], AppendTo[badDen, {"defn", uName, bn}]];
           term[bn, cc]], {nm, Keys[coeffsB]}],
         term["U[" <> ToString[i] <> "]", L]], "\n"]];
     AppendTo[uMap, uName <> "\t" <> ToString[phU[[i]]] <> "\t" <>
        StringRiffle[Table[
          memB[nm] <> ":" <> polyStr[coeffsB[nm]], {nm, Keys[coeffsB]}], ";"]]]]],
  {i, 17}];
If[badDen =!= {},
  hard["运动学变量分母系数 " <> ToString[Length[badDen]] <> " 处，首例 " <> ToString[badDen[[1]]]]];
writeText[FileNameJoin[{expDir, "defn.eqns"}], StringRiffle[defLines, "\n\n"] <> "\n\n"];
writeText[FileNameJoin[{expDir, "u_map.tsv"}], StringRiffle[uMap, "\n"] <> "\n"];
log["[3] defn.eqns 17 块；phU = ", InputForm[phU]];


(* ::Chapter:: *)
(*对表旧存档：ep=1/13 时 coeffsB 与旧 u_map 逐成员精确相等*)

(* 旧 u_map 行＝uName、phU、members（"旧B名:系数" 分号串）；旧 B 名经存档
   members/contacts 表反查成员名。新系数 ep->1/13 后 Together 应逐成员恒等，
   phU 行行一致——ε 符号化与 B 框架换相的双重验证。 *)
oldRows = Rest[Import[oldUMapPath, "TSV"]];
oldByU = Association[
   #[[1]] -> <|"phU" -> ToExpression[#[[2]]],
     "members" -> Association[
        StringSplit[#, ":", 2][[1]] -> ToExpression[StringSplit[#, ":", 2][[2]]]
        & /@ StringSplit[#[[3]], ";"]]|> & /@ oldRows];
nChk = 0; badChk = {};
Do[
  With[{uName = rowsJ[[i]][[1]], spec = rowsJ[[i]][[2]], pu = phU[[i]]},
   With[{old = Lookup[oldByU, uName, Missing["noRow"]]},
    If[MissingQ[old], AppendTo[badChk, {uName, "旧 u_map 无行"}]; Continue[]];
    If[old["phU"] =!= pu, AppendTo[badChk, {uName, "phU 不一致"}]];
    Do[
     With[{nm = spec[[j, 1]]},
      With[{oldB = Lookup[nameToOldB, nm, ""],
         newC = Together[spec[[j, 2]] I^(memPh[nm] - pu) /. ep -> 1/13],
        oldC = Lookup[old["members"], Lookup[nameToOldB, nm, ""],
          Missing["noCoeff"]]},
       nChk++;
       If[MissingQ[oldC] || ! TrueQ[Together[newC - oldC] === 0],
        AppendTo[badChk, {uName, nm, ToString[newC], ToString[oldC]}]]]],
     {j, Length[spec]}]]],
  {i, 17}];
If[badChk =!= {},
  hard["对表失败 " <> ToString[Length[badChk]] <> " 项，首例 " <> ToString[badChk[[1]]]]];
log["[4] 对表旧 u_map：", ToString[nChk], " 个成员系数 ep=1/13 全部精确相等"];

AppendTo[logLines, "[5] done"];
writeText[FileNameJoin[{expDir, "defn_report.txt"}], StringRiffle[logLines, "\n"]];
log["[5] done"];
Exit[0]
