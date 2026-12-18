(* ::Package:: *)
(* bubble2theta_line_sym.wl -- generation-time symmetryRules for the gen
   mainline host (masslessFull "++" double-theta bubble, GENERAL kinematics
   E1 != E2) at SYMMETRIC power zeros: the two-propagator (line) exchange
   symmetry on top of the package built-in theta fold. 2026-10-28 初版，
   2026-11-01 对称认证纪元重启：按 026+ 包形状改写接触扇区规则，并加
   整数守卫（见下「触发纪律」）。 *)

(* 成立条件（用户裁定 2026-10-28）：仅在对称幂次零点下是族内恒等式——
   传播子零点 beta1 = beta2 = 0 且顶点 tau 零点 alpha1 = alpha2（物理轨迹
   上 alpha = delta*eps）。加载本文件的导出必须设 beta1 -> 0, beta2 -> 0,
   alpha1 -> alpha2（gen 宿主 0001 的 B2T_SYM=linesym 模式已强制）。不对称
   beta 下线交换只是跨参数函数方程，作同系统恒等式使用必错（证伪记录：
   check_09_lswap_cross 36/36 FAIL at beta = 5/19 vs 9/23；pipeline 文档
   步骤 0 的旧「top 线交换已证伪」条目即指该不对称设定）。

   值层认证（对称零点 beta1=beta2=0、alpha1=alpha2=7/13、dim=37/13、
   E1!=E2，pt1 数值 dump，干净内部 a[-3,3] b[-5,1]；验证脚本目录
   2026-10-31 随作废纪元删除，以下数字是留存记录）：
     TOP 线交换        : 2058/2058 PASS（J+ 1029、J- 1029），sigma = +1
     e1<->e2 收缩扇区  : 378/378 PASS，sigma = +1（旧 3+1 pack 形状）
     顶点交换负对照    : 0/98（98 FAIL）——判别力对照，E1!=E2 下顶点交换
                        确实不成立，本文件不含顶点交换。
   线交换在对称零点是无符号、无相位的同参数恒等式。

   作用对象（masslessFull pack 表示，包 final/026+ 内置 fold 之后）：
   - theta 折叠由包内 applySeedCanonical 链承担（canonicalDirection
     parityToFirstLine），种子到达本文件时已是 {b1,c,0}{b2,0,0} 形。
   - TOP 扇区 J[{a1,a2},{{b1,n1,0},{b2,n2,0}},{}]：线交换＝两传播子 pack
     互换，a1,a2 不动（a 是顶点幂次，线交换不触碰顶点）。规范形：
     {lo,c,0}{hi,0,0}，lo=min(b1,b2)、hi=max(b1,b2)、c 为 theta 宇称类
     （0=E/J+，1=O/J-）。b1>b2 时该映射＝先交换再折叠的复合，beta=0 下
     无符号。
   - 接触扇区 J[{n},{{b1},{b2}},{}]：包的端点重合塌缩把收缩线 pack 落成
     单槽（本拓扑任一收缩即两顶点合并，3+1 形不再出现）。用户裁定
   （2026-11-01）两个 tadpole subsector（收缩 e1 与收缩 e2）在线交换下
   互相对称；包内 shrinkSectorTopology 已把二者折叠进同一 sector（收缩
   任一线都导致两顶点合并、幸存线成自环），该对称在此合并 sector 内表现
   为两接触 pack 按 b 排序，a 不动，sigma = +1。出处：与旧 e1<->e2 规则
   同一物理交换（对称零点下 378/378），且 2026-10-24 跨 stage 检验中
   收缩扇区是不对称 beta 下唯一存活的交换扇区；此新约定形式为推导
   结论，未单独重做值层认证。

   触发纪律（2026-11-01 加）：包在符号模板层也会应用用户 symmetryRules
   （RelationsParity sectorAwareCanonical -> applySeedCanonicalWithRules），
   而模板层的 b/n 槽仍是符号。值级逻辑（Sort/Which/大小比较）在那里
   要么静默走错分支（把符号类位抹成 0），要么留下未求值的 If 使一项挂
   两个 J 而被 sectorAwareCanonicalTerm 判 $Failed（首跑 lsym 导出
   badEquationCount=1 的根因）。因此两条规则的模式都限定 _Integer，
   只在撒点后的整数积分上触发，与包内 canonicalizeMasslessParallelFold
   的 IntegerQ 守卫同一纪律；符号模板原样通过。

   规则架构：J 模式上的 RuleDelayed，包内单次应用；幂等（规范形不再
   触发非平凡改写）。相位安全：内置折叠与本规则都在 dSIBP 种子模板层
   （Kira 序列化之前）完成，逐积分列相位由包在规范形积分上计算，无
   手工相位记账。 *)


(* ::Chapter:: *)
(*线交换守卫与规范化*)


(* ::Section::Closed:: *)
(*TOP 扇区：类位归 b 小者，b 升序*)


blsTopQ[J[_, {{_Integer, _Integer, 0}, {_Integer, _Integer, 0}}, {}]] := True;
blsTopQ[_] := False;

(* theta fold -> class c (0 = E/J+, 1 = O/J-), then b-sort (lo gets the flip).
   a-list is carried through untouched: line exchange never moves a1,a2. *)
blsCanonTop[J[aList_, {{b1_Integer, n1_Integer, 0}, {b2_Integer, n2_Integer, 0}}, {}]] :=
  Module[{c, s},
    c = Which[
      n1 === 1 && n2 === 1, 0,
      n1 === 0 && n2 === 1, 1,
      n1 === 1 && n2 === 0, 1,
      True, 0];
    s = Sort[{b1, b2}];
    J[aList, {{s[[1]], c, 0}, {s[[2]], 0, 0}}, {}]];


(* ::Section::Closed:: *)
(*接触扇区：两 tadpole pack 按 b 排序*)


blsSubQ[J[{_}, {{_Integer}, {_Integer}}, {}]] := True;
blsSubQ[_] := False;

(* 接触扇区线交换：两 pack 按 b 排序，a 不动，sigma = +1（出处见文件头）。
   Sort 惯用形：整数上求值，即使被符号调用也只返回 J，不悬挂 If。 *)
blsCanonSub[J[aList_, {{b1_}, {b2_}}, {}]] :=
  Module[{s = Sort[{b1, b2}]}, J[aList, {{s[[1]]}, {s[[2]]}}, {}]];


(* ::Section::Closed:: *)
(*规则表*)


bubble2thetaLineSymRules = {
   HoldPattern[(int_J /; blsTopQ[int])] :> blsCanonTop[int],
   HoldPattern[(int_J /; blsSubQ[int])] :> blsCanonSub[int]
   };
