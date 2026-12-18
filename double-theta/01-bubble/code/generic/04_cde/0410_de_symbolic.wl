(* ::Package:: *)
(* 0410_de_symbolic.wl —— general（E1≠E2）双 theta 无质量 bubble 步骤 4.4：
   完全解析 DE 装配。把 0400_analytic_reduce.py 的解析约化表（CO[target,master]
   ＝三个运动学变量的有理式）与 dSIBP 的 ds[J,var] 展开合起来，装配三个变量的
   **符号** DE 矩阵 Ω^v(ss11,P1,P2)：

       ds[J_i, v] = Σ_t a_{i,v,t} J_t ,
       J_t = Σ_j CO[t,j] I^(phase[t]-phase[j]) J_j   （相位约定同 st03）
       ⟹ Ω^v[i,j] = Σ_t a_{i,v,t} CO[t,j] I^(phase[t]-phase[j])

   为什么解析装配而不是数值：dlog／CDE 判定要看 Ω 的极点与留数结构（是否
   Ω = ε·Σ R_k dlog(...)），数值点看不出来；而且到 ε-form 的基变换 T 含运动学
   （常数 T 不改变 ε-比例性：Ω_L = T Ω_J T⁻¹ + (∂T)T⁻¹），必须在符号层做。
   0400 单变量跑法（只留 dsc3 自由）会把 ip1/ip2 的数值代进 CO，使 ss11±P_j 型
   字母在 Q 上并成二次不可约因子、并让约化中间步的高次分母无法因式化；故正式
   装配一律走 B2T_ANA_FREE=all 的完全解析表。

   校验两道，都必须过：
     ① Euler 齐次恒等式 ss11 Ω^ss11 + P1 Ω^P1 + P2 Ω^P2 == diag(degree)（degree 取
        scale_degrees.tsv，dSIBP dsLoopTopologyDegree，certificateScope＝exactPoint），
        逐元精确为 0，不过即退出码 3；
     ② 在 stage 数值点取值后与 0210 的独立数值 DE（DV 对象入 IBP＋reconstruct0）
        逐元精确对表（0411_check_numeric.py），两条路径互不相干。

   输入：
     B2T_ANA_DIR   解析约化产物目录（缺省 01-bubble/tmp_results/analytic_gen_02_de_de_all）
                   需含 co_table.tsv、phases.tsv
     B2T_DE_STAGE  stage 名（缺省 02_de_de；取 integral_map.tsv 与 ratracer_set.txt）
     B2T_MASTERS_TSV  基表（缺省 reduction/bubble/generic/masters_t3.tsv）
     B2T_DEGREES_TSV  次数表（缺省 reduction/bubble/generic/scale_degrees.tsv）
     B2T_SYM_OUT   输出目录（缺省 01-bubble/test/check_04_analytic/gen_full）
   输出：de_symbolic.wl（basisKeys／degrees／epsilon／omegaSS11／omegaP1／omegaP2／
   A^v＝Ω^v/ε）、de_symbolic_report.txt、letters.tsv（三个变量的分母不可约因子
   ＝候选字母，附出现元数与最高幂次）、apart_diag_ss11.txt、omega_numeric.tsv。
   退出码：0 成功；1 输入缺失／解析失败；2 ds 展开或 CO 闭包失败；3 Euler 不过。
   UTF-8（经 run_0410_de_symbolic.wl ASCII runner 调用）。 *)


(* ::Chapter:: *)
(*路径、旋钮与输入读入*)

(* 任务根＝本脚本上溯 5 级（01-bubble/code/generic/04_cde/）。 *)
Get[FileNameJoin[{DirectoryName[DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]]], "common", "paths.wl"}]];
projectRoot = P["PROJECT_ROOT"];
packageDir  = P["PACKAGE_DIR"];
$HistoryLength = 0;
scriptStart = AbsoluteTime[];

fail[code_Integer, msg_String] := (Print["[0410] 失败：", msg]; Exit[code]);

resolve[p_String] := If[StringMatchQ[p, RegularExpression["^([A-Za-z]:[/\\\\]|/)"]],
   p, FileNameJoin[{projectRoot, p}]];


(* ::Section::Closed:: *)
(*dSIBP 初始化（必须先于任何 J／dim 的 ToExpression）*)

(* ToExpression 出的 J[..]、以及 dim/alpha1/beta1 等符号，其所属 context 由
   ToExpression 时的 $ContextPath 决定；若先解析再 Needs["dSIBP`"]，得到的是
   Global`J 与 Global`dim，与 ds[] 输出里的 dSIBP`J／dSIBP`dim 不是同一符号，
   代入规则会静默失效（0201 的顺序即先 Needs 后解析）。
   另：dSIBP 自带符号 n（宇称约束里的 n[i,j]），本脚本的主积分个数一律记
   nMaster，不用 n。 *)
If[! MemberQ[$Path, packageDir], PrependTo[$Path, packageDir]];
Needs["dSIBP`"];

(* B2T_SYM=linesym（缺省）：线交换 symmetryRules＋后代 canonicalizeJ（幂等，
   σ=+1 无符号；镜像后代折叠后系数在累加中合并）；none＝退役无对称对照。 *)
symMode = Environment["B2T_SYM"];
If[! StringQ[symMode] || symMode === "", symMode = "linesym"];
If[! MemberQ[{"linesym", "none"}, symMode],
  Print["[0410] B2T_SYM 只支持 linesym/none，当前: ", symMode]; Exit[1]];
lineSymQ = symMode === "linesym";
If[lineSymQ,
  Get[P["RULE_LINE_SYM"]];
  symmetryRulesValue = bubble2thetaLineSymRules,
  symmetryRulesValue = {}];
Print["[0410] B2T_SYM=", symMode];
canonicalizeJ[int_] := If[lineSymQ, int /. bubble2thetaLineSymRules, int];

masslessLine[lineId_Integer, mom_] :=
  <|"id" -> lineId, "endpoints" -> {v1, v2}, "momentum" -> mom,
    "massType" -> "massless"|>;

caseInput = <|
   "name" -> "bubble2thetaMassless",
   "vertices" -> {
     <|"id" -> v1, "vertexType" -> "+", "externalLegEnergy" -> P1|>,
     <|"id" -> v2, "vertexType" -> "+", "externalLegEnergy" -> P2|>},
   "lines" -> {masslessLine[1, q], masslessLine[2, q - k]},
   "loopMomenta" -> {q},
   "loopExternalMomenta" -> {k},
   "independentExternalMomenta" -> {},
   "ibpMode" -> "full",
   "ispData" -> {},
   "zeroPointRules" -> {a0[v1] -> alpha1, a0[v2] -> alpha2,
     b0[1] -> beta1, b0[2] -> beta2},
   "symmetryRules" -> symmetryRulesValue,
   "parityConstraints" -> {}
   |>;

context = DSInit[caseInput, WriteInitializationFiles -> False,
   GenerateDerivativeMetadata -> False];
If[Lookup[context, "status", "missing"] =!= "initialized",
  fail[1, "DSInit 失败: " <> ToString[Lookup[context, "status", "missing"]]]];

stage = If[# === $Failed || # === "", "02_de_de", #] &[Environment["B2T_DE_STAGE"]];
stageDir = FileNameJoin[{projectRoot, "bubble", "tmp_results", stage}];
anaDir = resolve[If[# === $Failed || # === "",
     FileNameJoin[{"bubble", "tmp_results", "analytic_gen_" <> stage <> "_all"}], #] &[
    Environment["B2T_ANA_DIR"]]];
outDir = resolve[If[# === $Failed || # === "",
     FileNameJoin[{"bubble", "test", "check_04_analytic", "gen_full"}], #] &[
    Environment["B2T_SYM_OUT"]]];
mastersPath = resolve[If[# === $Failed || # === "",
     FileNameJoin[{"reduction", "bubble", "generic", "masters_t3.tsv"}], #] &[
    Environment["B2T_MASTERS_TSV"]]];
degreesPath = resolve[If[# === $Failed || # === "",
     FileNameJoin[{"reduction", "bubble", "generic", "scale_degrees.tsv"}], #] &[
    Environment["B2T_DEGREES_TSV"]]];

Scan[(If[! FileExistsQ[#], fail[1, "找不到 " <> #]]) &,
  {FileNameJoin[{anaDir, "co_table.tsv"}], FileNameJoin[{anaDir, "phases.tsv"}],
   FileNameJoin[{stageDir, "integral_map.tsv"}],
   FileNameJoin[{stageDir, "ratracer_set.txt"}], mastersPath, degreesPath}];
If[! DirectoryQ[outDir],
  CreateDirectory[outDir, CreateIntermediateDirectories -> True]];
Print["[0410] stage=", stage, "  解析表=", anaDir, "  基表=", mastersPath];


(* ::Section::Closed:: *)
(*按行读 TSV（不经 Import 的类型推断，避免表达式单元被改写）*)

(* Wolfram 的 "Table" 导出会把整行包一对双引号并写 CRLF（scale_degrees.tsv、
   integral_map.tsv 即如此），Python 落盘的（co_table.tsv、masters_t3.tsv）不带；
   两种都要认，故自己拆行拆列，只在此处去引号。 *)
unquoteLine[s_String] :=
  If[StringLength[s] >= 2 && StringTake[s, 1] === "\"" && StringTake[s, -1] === "\"",
   StringReplace[StringTake[s, {2, -2}], "\\\"" -> "\""], s];

readTsv[path_String] := Module[{lines},
   lines = StringSplit[Import[path, "Text", CharacterEncoding -> "UTF8"], "\n"];
   lines = Select[StringTrim[#, "\r"] & /@ lines, StringLength[#] > 0 &];
   StringSplit[#, "\t"] & /@ (unquoteLine /@ lines)];

normJ[expr_] := StringDelete[ToString[InputForm[expr]], WhitespaceCharacter];

masterRows = Rest[readTsv[mastersPath]];
masterRows = SortBy[Select[masterRows, Length[#] >= 2 &], ToExpression[#[[2]]] &];
masterKeys = ToExpression /@ masterRows[[All, 1]];
nMaster = Length[masterKeys];
If[nMaster < 1 || ! (And @@ (Head[#] === J & /@ masterKeys)),
  fail[1, "基表解析异常（" <> ToString[nMaster] <> " 行）"]];
Print["[0410] 基：", nMaster, " 个主积分"];

(* 次数表（0211 落盘）无表头：列＝idx、jkey、degreeSymbolic、degreeNumeric。 *)
degreeRows = readTsv[degreesPath];
degrees = Association[(normJ[ToExpression[#[[2]]]] -> ToExpression[#[[4]]]) & /@
    Select[degreeRows, Length[#] >= 4 &]];
missingDeg = Select[masterKeys, ! KeyExistsQ[degrees, normJ[#]] &];
If[missingDeg =!= {}, fail[1, "次数表缺 " <> ToString[Length[missingDeg]] <> " 个主积分"]];


(* ::Section::Closed:: *)
(*相位表与 CO 表（backend 变量 → 运动学变量）*)

phaseRows = Rest[readTsv[FileNameJoin[{anaDir, "phases.tsv"}]]];
phaseOf = Association[(ToExpression[#[[1]]] -> ToExpression[#[[3]]]) & /@ phaseRows];

(* backend 实现＝{dsc3, ip1, ip2}，与运动学变量的关系：ss11＝dsc3、P_j＝-I ip_j
   （即 ip_j＝I P_j）。完全解析表（B2T_ANA_FREE=all）里三者都是符号，必须整体替换；
   只换 dsc3 而把 ip 留成数值会让 ss11±P_j 型字母在 Q 上并成二次不可约因子。
   co_table.tsv 列＝target（B 名）、targetId、masterIdx、expr；索引一律用
   targetId（＝integral_map 的 id 列），B 名只在 phases.tsv 里作对照。 *)
backendRules = {dsc3 -> ss11, ip1 -> I*P1, ip2 -> I*P2};
coRows = Rest[readTsv[FileNameJoin[{anaDir, "co_table.tsv"}]]];
coTab = <||>;
Scan[(id = ToExpression[#[[2]]];
    mi = ToExpression[#[[3]]];
    ex = Together[ToExpression[#[[4]]] /. backendRules];
    rec = Lookup[coTab, id, <||>];
    coTab[id] = AssociateTo[rec, mi -> ex]) &, coRows];
Print["[0410] CO 行 ", Length[coRows], " 条，target ", Length[coTab],
  " 个；相位表 ", Length[phaseOf], " 条"];


(* ::Section::Closed:: *)
(*积分表 J→id 与 stage 数值点*)

imRows = readTsv[FileNameJoin[{stageDir, "integral_map.tsv"}]];
imRows = Select[imRows, Length[#] >= 4 && StringMatchQ[#[[1]], DigitCharacter ..] &];
idOfJ = Association[(normJ[ToExpression[#[[4]]]] -> ToExpression[#[[1]]]) & /@ imRows];
Print["[0410] 积分表 ", Length[idOfJ], " 条"];

setText = Import[FileNameJoin[{stageDir, "ratracer_set.txt"}], "Text",
   CharacterEncoding -> "UTF8"];
setPairs = StringSplit[StringTrim[setText], WhitespaceCharacter];
setVals = <||>;
Do[setVals[setPairs[[i]]] = ToExpression[setPairs[[i + 1]]],
  {i, 2, Length[setPairs] - 1, 3}];
If[! (KeyExistsQ[setVals, "ip1"] && KeyExistsQ[setVals, "ip2"] &&
    KeyExistsQ[setVals, "dsc3"]),
  fail[1, "ratracer_set.txt 未给出 ip1/ip2/dsc3 数值点（无法与数值 DE 对表）"]];
Print["[0410] 对表数值点：dsc3=", setVals["dsc3"], "  ip1=", setVals["ip1"],
  "  ip2=", setVals["ip2"], "（装配阶段三个变量全保持符号）"];

(* 只代入 dim 与幂次零点（α/β）；ss11/P1/P2 一律保持符号。
   探针逐字取自 stage summary 的 probeRules（0200 落盘）——CO 表与 ds 系数必须
   同源，硬写探针曾与 lsym 对称 stage 不一致（alpha2/beta 旧非对称值）。 *)
sumText = Quiet@Check[Import[FileNameJoin[{stageDir, "summary.txt"}], "Text",
    CharacterEncoding -> "UTF8"], ""];
probeRulesStr = StringCases[sumText, "\"" ~~ "probeRules" ~~ "\"" ~~ " -> {"
    ~~ Shortest[r__] ~~ "}" :> r];
If[probeRulesStr === {},
  fail[1, "stage summary.txt 无 probeRules（探针不同源风险，拒猜）"]];
symbolicRules = ToExpression["{" ~~ probeRulesStr[[1]] ~~ "}"];
epsilon = (3 - (dim /. symbolicRules))/2;
Print["[0410] 探针（stage probeRules）: ", symbolicRules, "  ε＝", epsilon];


(* ::Chapter:: *)
(*ds 展开与 CO 代入：装配 Ω^v*)


(* ::Section::Closed:: *)
(*后代 J → 主积分基的符号约化向量*)

(* masterRowOf[J] 返回长度 nMaster 的系数列表（ss11/P1/P2 的有理式）。主积分自身＝单位向量；
   其余查 CO 表并按相位约定换回 J 框架。查不到即闭包破坏。 *)
unitVector[j_Integer] := Table[If[k == j, 1, 0], {k, nMaster}];

masterRowOf[int_] := Module[{key = normJ[int], id, rec, pos},
   id = Lookup[idOfJ, key, Missing[]];
   If[! MissingQ[id],
    rec = Lookup[coTab, id, Missing[]];
    If[! MissingQ[rec],
     Return[Table[
       If[KeyExistsQ[rec, j],
        rec[j]*I^(Lookup[phaseOf, id, 0] - Lookup[phaseOf, j, 0]), 0], {j, nMaster}]]]];
   (* 不在 CO 表：只可能是主积分自身（0400 的 keep 里主积分列即基，无 CO 行）。 *)
   pos = Position[normJ /@ masterKeys, key, {1}];
   If[pos === {},
    fail[2, "后代 J 既不在 CO 表也不是主积分（闭包破坏）：" <> key],
    unitVector[pos[[1, 1]]]]];

rowCache = <||>;
masterRow[int_] := Module[{key = normJ[int]},
   If[KeyExistsQ[rowCache, key], rowCache[key],
    rowCache[key] = masterRowOf[int]]];


(* ::Section::Closed:: *)
(*逐主积分、逐变量累加*)

omega = <||>;
Do[
  om = Table[0, {nMaster}, {nMaster}];
  Do[
    res = Quiet@Check[ds[masterKeys[[i]], var, context], $Failed];
    If[res === $Failed || ! FreeQ[Hold[res], ds],
      fail[2, "ds[" <> ToString[InputForm[masterKeys[[i]]]] <> ", " <> ToString[var] <>
        "] 展开失败"]];
    res = Expand[res] /. symbolicRules // Expand;
    If[! TrueQ[res === 0],
     Scan[(term = #;
        jf = Cases[{term}, J[___], Infinity, 1];
        If[jf === {},
          fail[2, "ds 展开项无 J 因子：" <> ToString[InputForm[term]]]];
        jpart = First[jf];
        coeff = Together[Expand[term/jpart]];
        rv = masterRow[canonicalizeJ[jpart]];
        Do[om[[i, j]] = om[[i, j]] + coeff*rv[[j]], {j, nMaster}]
        ) &, If[Head[res] === Plus, List @@ res, {res}]]];
    , {i, nMaster}];
  omega[var] = Map[Together, om, {2}];
  Print["[0410] Ω^", var, " 装配完成（", AbsoluteTime[] - scriptStart, " s 累计）"];
  , {var, {ss11, P1, P2}}];


(* ::Chapter:: *)
(*校验：Euler 齐次恒等式*)

zeroQ[expr_] := Expand[Numerator[Together[expr]]] === 0;

degList = degrees /@ (normJ /@ masterKeys);
eulerRes = ss11*omega[ss11] + P1*omega[P1] + P2*omega[P2];
eulerResid = Table[
   Together[eulerRes[[i, j]] - If[i == j, degList[[i]], 0]], {i, nMaster}, {j, nMaster}];
badEuler = Flatten[Position[Map[zeroQ, eulerResid, {2}], False]];
Print["[0410] Euler 残差非零元：", Length[badEuler], "/", nMaster^2,
  "（符号级，三个变量都不代入）"];
If[badEuler =!= {},
  Print["[0410] 首个残差位置 ", badEuler[[1]], "：",
    StringTake[ToString[InputForm[eulerResid[[Sequence @@ badEuler[[1]]]]]], 400]];
  fail[3, "Euler 恒等式不过（装配或相位/backend 实现有误）"]];


(* ::Chapter:: *)
(*结构报告与落盘*)


(* ::Section::Closed:: *)
(*符号 Ω 在 stage 数值点的取值（供与步骤 2 的数值 DE 对表）*)

(* 0210 的数值 DE 与本段的符号装配是两条独立路径（前者 DV 对象入 IBP 后数值
   reconstruct0，后者 CO 解析式代入 ds 展开），在同一数值点上必须逐元相等；
   这是 Euler 之外的第二道装配判据，也是判断「解析约化的高次因子是真结构还是
   重构伪影」的依据。 *)
(* 实虚部分列导出：Wolfram 的 InputForm 复有理数写法多样（(-203*I)/187 等），
   下游按精确有理数逐元对表，故此处直接给 Re/Im 两列。
   数值点＝backend 的 set 值经 ss11＝dsc3、P_j＝-I ip_j 映回运动学变量。 *)
numPoint = {ss11 -> setVals["dsc3"], P1 -> -I*setVals["ip1"],
   P2 -> -I*setVals["ip2"]};
numRows = Flatten[Table[
     Module[{val = Together[omega[v][[i, j]] /. numPoint]},
      StringRiffle[{ToString[v], ToString[i], ToString[j],
        ToString[InputForm[Re[val]]], ToString[InputForm[Im[val]]]}, "\t"]],
     {v, {ss11, P1, P2}}, {i, nMaster}, {j, nMaster}], 2];
Export[FileNameJoin[{outDir, "omega_numeric.tsv"}],
  StringRiffle[Prepend[numRows, "var\ti\tj\tre\tim"], "\n"],
  "Text", CharacterEncoding -> "UTF8"];
Print["[0410] 数值点取值已写入 omega_numeric.tsv（", Length[numRows], " 元）"];


(* ::Section::Closed:: *)
(*极点结构与报告*)

(* 极点结构：对 ss11 做 Apart，看对角元是否已是纯 dlog 形（一次极点、留数常数）。 *)
apartDiag[var_] := Table[
   {i, InputForm[Apart[omega[var][[i, i]], ss11]]}, {i, nMaster}];

sizeOf[mat_] := Total[Map[StringLength[ToString[InputForm[#]]] &, mat, {2}]];

Print["[0410] 矩阵规模（字符数）：ss11 ", sizeOf[omega[ss11]], "  P1 ",
  sizeOf[omega[P1]], "  P2 ", sizeOf[omega[P2]]];

scaled = Association[# -> (omega[#]/epsilon) & /@ {ss11, P1, P2}];

(* ε-比例性的粗判：Ω^v/ε 的非零元里有多少与运动学完全无关。这只是**充分**指标
   （全无关即必是常留数 dlog 形），不是必要条件——真 dlog 形的 Ω^v/ε＝Σ_k R_k
   ∂_v log(letter_k) 一般仍依赖运动学。决定性的判据是下面的字母表：分母只有单极点
   （最高幂次＝1）且各极点留数为常数。此处只报告，不作退出门禁。 *)
(* 注意：FreeQ[expr, {a,b}] 把整个列表当**一个**字面表达式匹配、恒返回 True（静默陷阱），
   多符号判在必须写成 Alternatives。 *)
kinVars = {ss11, P1, P2};
kinPat = Alternatives @@ kinVars;
dlogStat = Association[Table[
     Module[{flat = Flatten[scaled[v]], nz, kf},
      nz = Select[flat, # =!= 0 &];
      kf = Select[nz, FreeQ[#, kinPat] &];
      v -> {Length[nz], Length[kf]}], {v, kinVars}]];
Scan[Print["[0410] Ω^", #, "/ε：非零元 ", dlogStat[#][[1]], "，与运动学无关 ",
    dlogStat[#][[2]]] &, kinVars];


(* ::Section::Closed:: *)
(*极点字母表：三个 Ω 各元分母的不可约因子与最高幂次*)

(* dlog DE 的判据是「只有单极点、留数与运动学无关」，故把三个 Ω 的所有非零元的分母
   在 Q[ss11,P1,P2]（含 I）上因式分解，收集不可约因子（＝候选字母）、出现元数与
   最高幂次。最高幂次 >1 即该元含高阶极点、必不是纯 dlog。纯数值常数因子不计。
   本族的字母应为运动学变量的**一次**多项式（单 theta 实测 8 个线性字母；massive
   bubble 2604.14549 的 {x−1,x,x+1} 亦然），故总次数 >1 的因子要么说明基不是 dlog，
   要么说明变量没全放开（数值代进 ip 会把 ss11±P_j 并成二次不可约因子）。 *)
letterPowers[expr_] := Module[{den, fl},
   den = Denominator[Together[expr]];
   If[den === 1, {},
    fl = Select[FactorList[den], ! FreeQ[#[[1]], kinPat] &];
    #[[1]] -> #[[2]] & /@ fl]];

totalDeg[f_] := Total[Exponent[f, #] & /@ kinVars];

letterMax = <||>; letterCount = <||>;
letterStart = AbsoluteTime[];
Scan[(vv = #;
   Do[
     If[omega[vv][[i, j]] =!= 0,
      Scan[(key = #[[1]]; pw = #[[2]];
        If[KeyExistsQ[letterMax, key],
         If[pw > letterMax[key], letterMax[key] = pw];
         letterCount[key] = letterCount[key] + 1,
         letterMax[key] = pw; letterCount[key] = 1]) &,
       letterPowers[omega[vv][[i, j]]]]],
     {i, nMaster}, {j, nMaster}];
   Print["[0410] 字母累计（Ω^", vv, " 扫完）：", Length[letterMax], " 个，",
     Round[AbsoluteTime[] - letterStart], " s"]) &, kinVars];
letterKeys = SortBy[Keys[letterMax], {totalDeg, -letterCount[#] &}];
higherPole = Select[letterKeys, letterMax[#] > 1 &];
nonLinear = Select[letterKeys, totalDeg[#] > 1 &];
Print["[0410] 字母：", Length[letterKeys], " 个（因式分解 ",
  Round[AbsoluteTime[] - letterStart], " s）；最高幂次 >1 的 ", Length[higherPole],
  " 个；总次数 >1 的 ", Length[nonLinear], " 个"];

letterRows = Map[{Exponent[#, ss11], Exponent[#, P1], Exponent[#, P2], totalDeg[#],
      letterCount[#], letterMax[#], ToString[InputForm[#]]} &, letterKeys];
Export[FileNameJoin[{outDir, "letters.tsv"}],
  StringRiffle[Prepend[StringRiffle[ToString /@ #, "\t"] & /@ letterRows,
    "degSS11\tdegP1\tdegP2\ttotalDeg\tcount\tmaxPower\tfactor"], "\n"],
  "Text", CharacterEncoding -> "UTF8"];

report = {
   "line\tgen（E1≠E2 全宇称）\tstage\t" <> stage,
   "basis\t" <> ToString[nMaster] <> "\t基表\t" <> mastersPath,
   "解析表\t" <> anaDir <> "\t自由变量\tss11,P1,P2（全符号）",
   "numericPoint\tdsc3=" <> ToString[InputForm[setVals["dsc3"]]] <>
     ", ip1=" <> ToString[InputForm[setVals["ip1"]]] <>
     ", ip2=" <> ToString[InputForm[setVals["ip2"]]],
   "epsilon\t" <> ToString[InputForm[epsilon]],
   "eulerResidual\t0（逐元精确、符号级）\tdegreeSource\t" <> degreesPath,
   "dlogNonZero\tss11 " <> ToString[dlogStat[ss11][[1]]] <>
     "\tP1 " <> ToString[dlogStat[P1][[1]]] <>
     "\tP2 " <> ToString[dlogStat[P2][[1]]],
   "dlogKinFree\tss11 " <> ToString[dlogStat[ss11][[2]]] <>
     "\tP1 " <> ToString[dlogStat[P1][[2]]] <>
     "\tP2 " <> ToString[dlogStat[P2][[2]]],
   "letters\t" <> ToString[Length[letterKeys]] <>
     "\t最高幂次>1\t" <> ToString[Length[higherPole]] <>
     "\t总次数>1\t" <> ToString[Length[nonLinear]],
   "sizeOmegaSS11\t" <> ToString[sizeOf[omega[ss11]]],
   "sizeOmegaP1\t" <> ToString[sizeOf[omega[P1]]],
   "sizeOmegaP2\t" <> ToString[sizeOf[omega[P2]]],
   "wallSeconds\t" <> ToString[Round[AbsoluteTime[] - scriptStart]]};

Export[FileNameJoin[{outDir, "de_symbolic_report.txt"}],
  StringRiffle[report, "\n"], "Text", CharacterEncoding -> "UTF8"];

Export[FileNameJoin[{outDir, "apart_diag_ss11.txt"}],
  StringRiffle[("master " <> ToString[#[[1]]] <> ":\n  " <> ToString[#[[2]]]) & /@
    apartDiag[ss11], "\n"], "Text", CharacterEncoding -> "UTF8"];

Export[FileNameJoin[{outDir, "de_symbolic.wl"}],
  "basisKeys = " <> ToString[InputForm[masterKeys]] <> ";\n" <>
   "degrees = " <> ToString[InputForm[degList]] <> ";\n" <>
   "epsilon = " <> ToString[InputForm[epsilon]] <> ";\n" <>
   "omegaSS11 = " <> ToString[InputForm[omega[ss11]]] <> ";\n" <>
   "omegaP1 = " <> ToString[InputForm[omega[P1]]] <> ";\n" <>
   "omegaP2 = " <> ToString[InputForm[omega[P2]]] <> ";\n" <>
   "aSS11 = " <> ToString[InputForm[scaled[ss11]]] <> ";\n" <>
   "aP1 = " <> ToString[InputForm[scaled[P1]]] <> ";\n" <>
   "aP2 = " <> ToString[InputForm[scaled[P2]]] <> ";\n",
  "Text", CharacterEncoding -> "UTF8"];

Print["[0410] 报告与矩阵已写入 ", outDir];
Print["[0410] DONE"];
Exit[0]
