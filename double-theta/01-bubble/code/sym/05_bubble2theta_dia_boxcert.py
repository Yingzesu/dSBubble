#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""05_bubble2theta_dia_boxcert.py —— sym 线（E1==E2 对角折入 bubble）target 认证
（T(Ex) 口径，用户 2026-10-30 方法重置裁定；镜像 generic 线 0101_box_cert.py）。

口径（IBP-DE-CDE-PIPELINE.md 步骤 1.1）：
- target＝T(Ex)＝{积分：a_i≥0（∀i）、b_j≥0（∀j）、Σa＋Σb ≤ max(N_t,N_k)＋Ex}，
  N_t＝N_k＝2（bubble 对角宿主两 tau 槽＋两类传播子槽）→ Ex＝3 时 Σ≤5。
- 认证阶段不强制主积分（无 userMI/master-equations），系统＝04 导出的
  probe.eqns＋reconstruct0 纯数值重构（0 变量不用 FireFly）。
- **target 前置排序（喂入序，ibp-reduce 步骤 4.7）**：盒内 target 优先存活，
  target 集以外的积分排在后面。ratracer 的消元序不由载入序决定，实测
  （01-bubble/test/rr_order_probe{,2}.sh）：①**族优先级＝define-family 的先后**，
  先定义的最后消元＝优先存活，且压过指标幂次；不给 define-family 时族序＝在
  方程文件里的首次出现序；②**族内＝指标值之和升序**，同和按指标元组本身比，
  与文件出现序无关。指标值硬限 [-99,99]（help 写 ±127 不可信，100 即
  `integer out of range`）、每族 ≤26 指标、≤65536 族。故落地为**一个最先
  定义的优先族 T 装全部 target**，指标直接取物理槽（9 个）：

      a1,a2,b1,n11,n12,b2,n21,n22,sector

  contact 扇区只有 1 个 a 槽、每线 1 个 pack，缺位补 0；末位 sector 位防止
  contact J[{0},{{0},{0}}] 与 top J[{0,0},{{0,0,0},{0,0,0}}] 补 0 后撞成同一
  元组。族序管 target/非 target 两块；族内＝这 9 个指标值之和升序，即
  Σa＋Σb＋Σtheta 阶数＋sector 位（同和按元组逐位比），是总幂次升序的可解释近似
  ——不是纯 Σa＋Σb，sector 位让 top 整体比同幂次 contact 靠后 1。非 target 保持
  04 导出的 `B[d1,d2,d3]` 原名不动，只有 target 在方程文件里改名，映射落
  target_map.tsv。define-family 必须显式给 `--indices=<n>`，否则 RR 改用 `T@i`
  紧凑名、下游正则全失配。choose-equation-outputs 不再给 --family（输出跨 T、B
  两族），keep.txt 的嵌套方括号通配 `CO[T[...],*]` 实测按字面匹配。
- 认证只用一个有理数值点（2026-10-27 裁定）：对角 pt1＝ie1=ie2=3/5、dsc3=17/7
  （导出系统只在 E1==E2 切片有效，顶点折入规则）。
- 判据（严格确认盒内全被约化）：盒内 target 四态——①完整约化到 RR 列基（表观
  主积分）；②自身是列（表观主积分，判据取 `show-equation-masters` 的**权威留剩
  集**，不看 CO 列——只看 CO 会把「自身是列但没有任何 target 约化到它」的表观主
  积分误判成闭包破坏）；③恒等于零（solve 后化为单顶点非零系数方程 B*(c)==0，B
  被系统证零；本线 target 前置基准实测 36 个 contact 全属此态，均为 b=0 或
  bS=0——同一批 J 键在 gen 线（E1≠E2）是留剩主积分而非零，故这些零来自 E1==E2
  对角切片带来的额外关系；旧记录"无标度→物理为零"的解释未在新纪元复核，不引用）；
  ④无输出且非列且非零＝闭包破坏，硬失败。判 PASS 当且仅当④为空。
- 每列表观主积分记 parity（线 1/线 2 有效宇称，收缩线按 bS+1 计）与 Σa＋Σb
  总幂次；盒外列（Σ 超盒）只登记不认定（高总幂次表观主积分须用户裁定，红线）。
- subsector 镜像层（SYM_MIRROREQNS，缺省开；SYM_MIRROR_SIGN 缺省 +1）：对角线上
  顶点交换在 subsector＝e1<->e2 镜像恒等式
  J_e1[{n},{{bS},{b,n1,0}}] = J_e2[{n},{{b,n1,0},{bS}}]
  （16b Euler 失配同根因，st02 ST2_MIRROREQNS 先例）。**026 导出已按镜像轨道合并
  接触扇区**（两 pack 均 1 槽 `{{b1},{b2}}`、每轨道只留一个代表元），系统里不再
  存在成对的 e1/e2 分离形，候选数为 0、注入是空操作；该层保留是为了旧导出可复跑。
  方程块写在 B[id]（Kira 序）层，镜像对相位相同（Euler 门禁判定符号 +1），拼进
  system_tfirst.eqns 供 load-equations。
- --ref <work 目录>：与上一台阶的表观主积分集合按 J 键对表（盒内新增/消失、
  盒外换列），供收缩协议的撞墙判定与台账登记。

用法：python -X utf8 01-bubble/code/sym/05_bubble2theta_dia_boxcert.py [--stage sym]
        [--dry] [--ex 3] [--reuse] [--ref 01-bubble/tmp_results/box_work_sym]
输出：01-bubble/tmp_results/box_work_<stage>/（target_map.tsv、system_tfirst.eqns、
      keep.txt、solved_dump.txt、rr_stdout.txt、reconstruct_out.txt、
      ratracer_run.log、apparent_masters.tsv、box_report.txt）。
"""

import os
import re
import subprocess
import sys

# 任务根＝本脚本上溯 3 级（01-bubble/code/sym/）；接统一路径配置。
_TASK_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))
from paths import P  # noqa: E402
PROJECT_ROOT = P("PROJECT_ROOT")
TMP = os.path.join(PROJECT_ROOT, "bubble", "tmp_results")
POINT = ("3/5", "3/5", "17/7")   # 对角 pt1：ie1=ie2=3/5、dsc3=17/7（单点认证）
WSL_REDUCTION_ROOT = "/root/000_working_space/dSibpCDE/reduction"
CCC = "ccc"
N_SLOTS_T = 2   # a 侧（t）槽位数：a[v1], a[v2]
N_SLOTS_K = 2   # b 侧（k）槽位数：b[1], b[2]
# 优先族 T 的指标元组（9 个）：a1,a2,b1,n11,n12,b2,n21,n22,sector
#   sector＝0 接触（J 键形 {n}/{{b1},{b2}}）、1 top（{a1,a2}/{{b,n1,n2},{b,n1,n2}}）
# 接触扇区只有 1 个 a 槽、每线 1 个 pack，缺位补 0；sector 位防止
# 接触 J[{0},{{0},{0}}] 与 top J[{0,0},{{0,0,0},{0,0,0}}] 撞成同一元组。
N_T_INDICES = 9
ORDER_DESC = ("targetFirst(family T defined before B; T indices = "
              "a1,a2,b1,n11,n12,b2,n21,n22,sector; within T by index-sum asc "
              "= Sa+Sb+Stheta+sector)")
# ratracer 积分名：T 族（9 指标）或 04 导出的 B 族（base-99 三指标）
NAME_RE = r"(?:T\[-?\d+(?:,-?\d+){8}\]|B\[\d+,\d+,\d+\])"


def target_tname(a, p1, p2):
    """target 的 J 键指标 -> 优先族 T 的名字（指标自然对应 a/b/theta 槽）。"""
    if len(a) == 2 and len(p1) == 3 and len(p2) == 3:
        idx = [a[0], a[1], p1[0], p1[1], p1[2], p2[0], p2[1], p2[2], 1]
    elif len(a) == 1 and len(p1) == 1 and len(p2) == 1:
        idx = [a[0], 0, p1[0], 0, 0, p2[0], 0, 0, 0]
    else:
        raise RuntimeError("未预期的 J 键形状 (a=%d, p1=%d, p2=%d)"
                           % (len(a), len(p1), len(p2)))
    if any(abs(v) > 99 for v in idx):
        raise RuntimeError("指标越界（ratracer 限 ±99）：%s" % idx)
    return "T[%s]" % ",".join(str(v) for v in idx)


def parse_j(j):
    """J 键 -> (a 列表, pack1 整数列表, pack2 整数列表)；pack 空列表＝收缩。"""
    m = re.match(r"J\[\{([\d,\s\-]*)\}, \{\{([\d,\s\-]*)\}, \{([\d,\s\-]*)\}\}", j)
    if not m:
        return None
    a = [int(x) for x in m.group(1).split(",")] if m.group(1).strip() else []
    p1 = [int(x) for x in m.group(2).split(",")] if m.group(2).strip() else []
    p2 = [int(x) for x in m.group(3).split(",")] if m.group(3).strip() else []
    return a, p1, p2


def parity_str(p1, p2):
    """两线有效宇称（E/O 各一字符）：正常线 π=b+n1+n2 mod 2；收缩线 bS+1 mod 2
    （basis conventions OO 宿主先例）。026 导出的接触扇区两 pack
    均为 1 槽（{{b1},{b2}}），故两线都走 bS+1 分支。"""
    def pi(p):
        return (p[0] + 1) % 2 if len(p) == 1 else sum(p) % 2
    return ("E" if pi(p1) == 0 else "O") + ("E" if pi(p2) == 0 else "O")


def sumpow(a, p1, p2):
    """Σa＋Σb 总幂次（b 侧取各 pack 首槽＝传播子幂）。"""
    return sum(a) + (p1[0] if p1 else 0) + (p2[0] if p2 else 0)


def load_stage_map(stage_dir):
    """integral_map.tsv -> (target 行列表, bname->(flat,sector,jkey) 全表)。"""
    rows, full = [], {}
    for ln in open(os.path.join(stage_dir, "integral_map.tsv"), encoding="utf-8"):
        c = [x.strip('"') for x in ln.rstrip("\r\n").split("\t")]
        if len(c) < 4:
            continue
        flat, bname, sector, jkey = int(c[0]), c[1], c[2], c[3]
        if parse_j(jkey) is None:
            raise RuntimeError("J 键无法解析：%s" % jkey)
        full[bname] = (flat, sector, jkey)
        rows.append((flat, bname, sector, jkey))
    return rows, full


def box_targets(rows, ex):
    """T(Ex)：a_i≥0、b_j≥0、Σa＋Σb ≤ max(N_t,N_k)＋Ex（含 theta 商态与收缩扇区）。"""
    budget = max(N_SLOTS_T, N_SLOTS_K) + ex
    out = []
    for flat, b, sector, jkey in rows:
        a, p1, p2 = parse_j(jkey)
        bs = [t[0] for t in (p1, p2) if t]
        if all(x >= 0 for x in a) and all(x >= 0 for x in bs) and sum(a) + sum(bs) <= budget:
            out.append((flat, b, sector, jkey))
    return out


def build_target_names(targets):
    """target 列表 -> (bname->T 名, T 名->bname)。T 名唯一性即 target 唯一性。"""
    name_of, old_of = {}, {}
    for flat, b, sector, jkey in targets:
        a, p1, p2 = parse_j(jkey)
        t = target_tname(a, p1, p2)
        if t in old_of:
            raise RuntimeError("T 名冲突：%s <- %s / %s" % (t, old_of[t], b))
        name_of[b] = t
        old_of[t] = b
    return name_of, old_of


def build_inputs(work, targets, name_of, n_rest):
    os.makedirs(work, exist_ok=True)
    with open(os.path.join(work, "keep.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("".join("CO[%s,*]\n" % name_of[b] for _, b, _, _ in targets))
    with open(os.path.join(work, "target_map.tsv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("flat\tbname\ttname\tsector\tjkey\n")
        for flat, b, sector, jkey in targets:
            fh.write("%d\t%s\t%s\t%s\t%s\n" % (flat, b, name_of[b], sector, jkey))
    print("[box] T(Ex) target %d 个 -> 优先族 T（自然指标 %d 个）；其余 %d 个积分保持 B 名"
          % (len(targets), N_T_INDICES, n_rest))


def rewrite_targets(text, name_of):
    """把方程文件里属于 target 的 B 名改写成 T 名；非 target 的 B 名原样保留。"""
    return re.sub(r"B\[\d+,\d+,\d+\]", lambda m: name_of.get(m.group(0), m.group(0)), text)


def norm(s):
    return re.sub(r"\s+", "", s)


def build_mirror_eqns(stage_dir, full):
    """subsector 镜像层：e1 - (+1)*e2 == 0 方程块（st02 ST2_MIRROREQNS 同款）。

    full: bname -> (flat, sector, jkey)。返回（方程块文本, 注入对数, 缺镜像数,
    符号, e1 形候选数）。候选数＝0 说明导出已是 026 合并形（接触扇区两 pack 均
    1 槽、每镜像轨道只留一个代表元），注入本就是空操作。
    J 键匹配与构造都在去空白规范形上进行。"""
    mir_sign = int(os.environ.get("SYM_MIRROR_SIGN", "1"))
    id_of = {}
    for b, (_, _, jkey) in full.items():
        id_of[norm(jkey)] = b
    blocks, n_pairs, n_missing, n_cand = [], 0, 0, 0
    for jk in sorted(id_of):
        m = re.match(r"^J\[\{(-?\d+)\},\{\{(-?\d+)\},\{(-?\d+),([01]),0\}\},\{\}\]$", jk)
        if not m:
            continue
        n_cand += 1
        n, bs, b, n1 = (int(g) for g in m.groups())
        jk2 = "J[{%d},{{%d,%d,0},{%d}},{}]" % (n, b, n1, bs)
        i1, i2 = id_of[jk], id_of.get(jk2)
        if i2 is None:
            n_missing += 1
            continue
        if i1 != i2:
            blocks += ["%s*(1)" % i1, "%s*(%d)" % (i2, -mir_sign), ""]
            n_pairs += 1
    return blocks, n_pairs, n_missing, mir_sign, n_cand


def run_rr(stage_dir, work, stage, eqns_file):
    # 资源判定：ratracer 并行≥4 或 MemAvailable<24GiB 让行（0101 先例）。
    n_run = int(subprocess.run(
        ["wsl.exe", "bash", "-lc", "pgrep -c ratracer"],
        capture_output=True, text=True, encoding="utf-8").stdout.strip() or "0")
    mem_kb = subprocess.run(
        ["wsl.exe", "bash", "-lc", "sed -n 's/^MemAvailable:  *//p' /proc/meminfo"],
        capture_output=True, text=True, encoding="utf-8").stdout.split()[0]
    mem_gib = int(mem_kb) // 1048576
    if n_run >= 4 or mem_gib < 24:
        print("[box] 资源不足让行（ratracer×%d、MemAvailable %dGiB）" % (n_run, mem_gib))
        return False

    def to_mount(p):
        return "/mnt/f" + p.replace("F:", "").replace("\\", "/")

    out_win = os.path.join(work, "reconstruct_out.txt")
    dump_win = os.path.join(work, "solved_dump.txt")
    if os.path.exists(out_win):
        os.remove(out_win)
    job = "symbox_%s_rt" % stage
    # 族定义序＝消元优先级：T（target）先定义＝最后消元＝优先存活；B 其余积分。
    # 必须显式给 --indices，否则 RR 改用 T@i 紧凑名、下游正则全失配。
    fams = "define-family T --indices=%d define-family B --indices=3" % N_T_INDICES
    cmd = ("cd %s/%s && ratracer set ie1 %s set ie2 %s set dsc3 %s "
           "%s "
           "load-equations %s solve-equations show-equation-masters "
           "dump-equations --to=%s "
           "choose-equation-outputs --maxr=999 --maxs=999 --maxd=999 "
           "keep-outputs %s optimize finalize reconstruct0 --threads=16 --to=%s"
           % (WSL_REDUCTION_ROOT, job, POINT[0], POINT[1], POINT[2],
              fams,
              to_mount(eqns_file),
              to_mount(dump_win),
              to_mount(os.path.join(work, "keep.txt")), to_mount(out_win)))
    subprocess.run(["wsl.exe", "bash", "-lc", "mkdir -p %s/%s" % (WSL_REDUCTION_ROOT, job)], check=True)
    import time
    t0 = time.monotonic()
    proc = subprocess.run(["wsl.exe", "bash", "-lc", cmd], capture_output=True, text=True,
                          encoding="utf-8", errors="replace", timeout=14400)
    # stdout 里带 show-equation-masters 的权威留剩集（`<序号>) 名字`，不支持 --to）。
    with open(os.path.join(work, "rr_stdout.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(proc.stdout or "")
    with open(os.path.join(work, "ratracer_run.log"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("returncode\t%d\nwallSeconds\t%.1f\n\n== stderr ==\n%s"
                 % (proc.returncode, time.monotonic() - t0, proc.stderr[-8000:]))
    subprocess.run(["wsl.exe", "bash", "-lc", "rm -rf %s/%s" % (WSL_REDUCTION_ROOT, job)],
                   capture_output=True)
    if proc.returncode != 0 or not os.path.exists(out_win):
        return False
    return True


def parse_output(work):
    values = {}
    text = open(os.path.join(work, "reconstruct_out.txt"), encoding="utf-8").read()
    for m in re.finditer(r"CO\[(" + NAME_RE + r"),(" + NAME_RE + r")\]\s*=\s*\n?\s*([^;]+);", text):
        if CCC in m.group(3):
            raise RuntimeError("输出含 %s（应为纯数值系统）：%s" % (CCC, m.group(3)[:50]))
        values.setdefault(m.group(1), {})[m.group(2)] = True
    return values


def parse_zero_set(work):
    """solve 后单顶点非零系数方程 I*(c)==0 的 I 集＝被系统证零的积分。

    dump-equations 的系数是 16 进制（模 2^64）；c != 0x0 即证零。多项块不算。"""
    zeros = set()
    text = open(os.path.join(work, "solved_dump.txt"), encoding="utf-8").read()
    for blk in text.split("\n\n"):
        lines = [ln for ln in blk.split("\n") if ln.strip()]
        if len(lines) == 1:
            m = re.match(r"(" + NAME_RE + r")\*(0x[0-9a-f]+)", lines[0])
            if m and m.group(2) != "0x0":
                zeros.add(m.group(1))
    return zeros


def parse_masters(work):
    """rr_stdout.txt -> show-equation-masters 的权威留剩集（含非 target 的 B 名）。

    留剩集是 stdout 的**全部内容**（进度行走 stderr），逐行 `<序号>) 名字`；该命令
    不支持 --to。文件缺失或无匹配行（--reuse 旧产物）时返回 None，调用方退回 CO
    列集。"""
    path = os.path.join(work, "rr_stdout.txt")
    if not os.path.exists(path):
        return None
    row = re.compile(r"^\d+\)\s+(" + NAME_RE + r")\s*$", re.M)
    text = open(path, encoding="utf-8", errors="replace").read()
    found = {m.group(1) for m in row.finditer(text)}
    return found or None


def read_summary(stage_dir):
    """summary.txt -> 包络/积分数/方程数/导出墙钟（Mathematica InputForm 关联）。"""
    out = {}
    text = open(os.path.join(stage_dir, "summary.txt"), encoding="utf-8").read()
    for key in ("integralCount", "equationCount", "exportedEquationCount", "wallSeconds"):
        m = re.search(r'"%s" -> (\d+)' % key, text)
        if m:
            out[key] = int(m.group(1))
    m = re.search(r'"envelope" -> \{\{(-?\d+), (-?\d+)\}, \{(-?\d+), (-?\d+)\}\}', text)
    if m:
        out["envelope"] = "a[%s,%s] b[%s,%s]" % (m.group(1), m.group(2), m.group(3), m.group(4))
    return out


def main():
    dry = "--dry" in sys.argv
    ex = 3
    if "--ex" in sys.argv:
        ex = int(sys.argv[sys.argv.index("--ex") + 1])
    stage = "sym"
    if "--stage" in sys.argv:
        stage = sys.argv[sys.argv.index("--stage") + 1]
    ref = None
    if "--ref" in sys.argv:
        ref = sys.argv[sys.argv.index("--ref") + 1]
    stage_dir = os.path.join(TMP, "01_numeric_" + stage)
    work = os.path.join(TMP, "box_work_" + stage)

    rows, full = load_stage_map(stage_dir)
    targets = box_targets(rows, ex)
    name_of, old_of = build_target_names(targets)
    build_inputs(work, targets, name_of, len(rows) - len(targets))

    text = open(os.path.join(stage_dir, "probe.eqns"), encoding="utf-8").read()
    if os.environ.get("SYM_MIRROREQNS", "1") == "1":
        blocks, n_pairs, n_missing, mir_sign, n_cand = build_mirror_eqns(stage_dir, full)
        if n_cand == 0:
            print("[box] subsector 镜像：导出无 e1/e2 分离形（026 已按镜像轨道合并接触"
                  "扇区，每轨道一个代表元），无需注入")
        else:
            if not text.endswith("\n\n"):
                text = text.rstrip("\n") + "\n\n"
            text = text + "\n".join(blocks)
            print("[box] subsector 镜像注入：符号 %+d、e1->e2 对 %d（候选 %d、镜像缺失 %d）"
                  % (mir_sign, n_pairs, n_cand, n_missing))
    eqns_file = os.path.join(work, "system_tfirst.eqns")
    with open(eqns_file, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(rewrite_targets(text, name_of))
    print("[box] target 前置改写完成：%s（族序 T 先、B 后；T 指标 %d 个）"
          % (os.path.basename(eqns_file), N_T_INDICES))
    if dry:
        print("[box] DRY：输入已生成于 %s" % work)
        return 0
    reuse = "--reuse" in sys.argv
    out_path = os.path.join(work, "reconstruct_out.txt")
    if reuse and not os.path.exists(out_path):
        print("[box] --reuse 但 %s 不存在，中止" % out_path)
        return 1
    if not reuse and not run_rr(stage_dir, work, stage, eqns_file):
        print("[box] RR 未完成，中止（输入保留于 %s）" % work)
        return 1
    # T 名映回 bname；非 target 的列本就是 B 名，原样保留。
    back = lambda x: old_of.get(x, x)  # noqa: E731
    values = {back(k): {back(c) for c in v} for k, v in parse_output(work).items()}
    # cols＝target 约化**实际用到**的列：盒外列只在这里登记（红线对象是"target 需要
    # 盒外主积分"，不是"系统里存在盒外留剩"）。sur＝show-equation-masters 的全系统
    # 权威留剩集，用作态②判据；只看 CO 列会把「自身是列但没有任何 target 约化到它」
    # 的表观主积分误判成闭包破坏。
    cols = sorted({c for v in values.values() for c in v})
    sur = parse_masters(work)
    if sur is None:
        print("[box] 无 show-equation-masters 留剩集（旧产物？），态②退回 CO 列集判定")
        sur = set(cols)
    else:
        sur = {back(x) for x in sur}
        print("[box] 全系统留剩 %d（权威，与消元序无关）；target 约化用到的列 %d"
              % (len(sur), len(cols)))
        stray = [c for c in cols if c not in sur]
        if stray:
            print("[box] 警告：CO 列不在留剩集内 %d 个：%s" % (len(stray), stray[:5]))
    print("[box] 有 CO 输出的 target %d；列对象 %d" % (len(values), len(cols)))

    masters_in_box, reduced, zeros, broken = [], [], [], []
    zero_set = {back(z) for z in parse_zero_set(work)}
    target_names = {b for _, b, _, _ in targets}
    for flat, b, sector, jkey in targets:
        if b in sur:
            masters_in_box.append((flat, b, sector, jkey))
        elif b in values:
            reduced.append(b)
        elif b in zero_set:
            zeros.append(b)
        else:
            broken.append(b)
    outbox_cols = [c for c in cols if c not in target_names]
    print("[box] 盒内表观主积分 %d 个；盒外列 %d；完整约化 %d；证零 %d；闭包破坏 %d%s"
          % (len(masters_in_box), len(outbox_cols), len(reduced), len(zeros),
             len(broken), "" if not broken else "：" + str(broken[:5])))

    # 全列清单（盒内＋盒外）：flat/bname/sector/parity/Σa+Σb/盒内外/J 键。
    with open(os.path.join(work, "apparent_masters.tsv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("flat\tbname\tsector\tparity\tsumpow\tinbox\tjkey\n")
        all_cols = [(f, b) for f, b, _, _ in masters_in_box] + \
                   [(full[c][0], c) for c in outbox_cols]
        for flat, b in sorted(all_cols):
            _, sector, jkey = full[b]
            a, p1, p2 = parse_j(jkey)
            fh.write("%d\t%s\t%s\t%s\t%d\t%s\t%s\n"
                     % (flat, b, sector, parity_str(p1, p2), sumpow(a, p1, p2),
                        "in" if b in target_names else "out", jkey))

    if broken:
        with open(os.path.join(work, "box_report.txt"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write("status\tBROKEN\nbroken\t%s\n" % ";".join(broken))
            fh.write("ordering\t%s\n" % ORDER_DESC)
        return 1

    summ = read_summary(stage_dir)
    rr_wall = "?"
    log_path = os.path.join(work, "ratracer_run.log")
    if os.path.exists(log_path):
        m = re.search(r"wallSeconds\t([\d.]+)", open(log_path, encoding="utf-8").read())
        if m:
            rr_wall = m.group(1)
    with open(os.path.join(work, "box_report.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("stage\t%s\nex\t%d\ntargets\t%d\nmastersInBox\t%d\ncols\t%d\n"
                 "outBoxCols\t%d\nsystemMasters\t%d\nreduced\t%d\nzeros\t%d\nbroken\t%d\n"
                 % (stage, ex, len(targets), len(masters_in_box), len(cols),
                    len(outbox_cols), len(sur), len(reduced), len(zeros), len(broken)))
        fh.write("envelope\t%s\n" % summ.get("envelope", "?"))
        fh.write("ordering\t%s\n" % ORDER_DESC)
        fh.write("integralCount\t%s\nequationCount\t%s\nrrWallSeconds\t%s\n"
                 % (summ.get("integralCount", "?"), summ.get("equationCount", "?"), rr_wall))
        fh.write("mastersInBoxFlat\t%s\n"
                 % ",".join(str(f) for f, _, _, _ in sorted(masters_in_box)))
        fh.write("mastersInBoxJ\t%s\n"
                 % ",".join(j for _, _, _, j in sorted(masters_in_box)))
        fh.write("outBoxColsJ\t%s\n"
                 % ",".join(full[c][2] for c in outbox_cols))
        fh.write("zerosJ\t%s\n" % ",".join(full[b][2] for b in sorted(zeros)))
        fh.write("status\t%s\n" % ("PASS" if not broken else "FAIL"))

    if ref:
        ref_tsv = os.path.join(ref, "apparent_masters.tsv")
        ref_in, ref_out = set(), set()
        for ln in open(ref_tsv, encoding="utf-8"):
            c = ln.rstrip("\r\n").split("\t")
            if c[0] == "flat":
                continue
            (ref_in if c[5] == "in" else ref_out).add(c[6])
        cur_in = {j for _, _, _, j in masters_in_box}
        cur_out = {full[c][2] for c in outbox_cols}
        add_in, lost_in = cur_in - ref_in, ref_in - cur_in
        add_out, lost_out = cur_out - ref_out, ref_out - cur_out
        print("[box] 对表 %s：盒内 J 键 %s（基准 %d）" % (ref, "全同" if not (add_in or lost_in) else "漂移", len(ref_in)))
        if add_in:
            print("[box] 盒内新增：%s" % sorted(add_in))
        if lost_in:
            print("[box] 盒内消失：%s" % sorted(lost_in))
        print("[box] 盒外列 J 键 %s（基准 %d）" % ("全同" if not (add_out or lost_out) else "换列", len(ref_out)))
        if add_out:
            print("[box] 盒外新增：%s" % sorted(add_out))
        if lost_out:
            print("[box] 盒外消失：%s" % sorted(lost_out))
    print("[box] 报告：%s" % os.path.join(work, "box_report.txt"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
