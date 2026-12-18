#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""0101_box_cert.py —— generic 线（E1≠E2 全宇称族）盒 target 主积分认证。

口径（IBP-DE-CDE-PIPELINE.md 步骤 1；2026-10-31 起加 RR target 前置排序）：

- target＝T(Ex)＝{积分：a_i≥0（∀i）、b_j≥0（∀j）、Σa＋Σb ≤ max(N_t,N_k)＋Ex}，
  N_t/N_k＝a 侧（t）与 b 侧（k）各自槽位数（bubble 均为 2）。t、k 对偶，Σ 预算
  不取总槽位数（那是"全槽填 1"的口径）；Ex 缺省 3（--ex 可调）→ Σ≤5。

- **target 前置排序（喂入序）**：此前 gen 线全程用 RR 默认消元序（载入编号序＝
  dSIBP 有限度序）、不设任何 define-family，target 与非 target 平权竞争存活，
  约化式因此会落到盒外积分上（旧 geew3n 有 9 个盒外列，其中 5 个随包络换血）。
  现改为**一个最先定义的优先族 T 装全部 target**，指标直接取物理槽（9 个）：

      a1,a2,b1,n11,n12,b2,n21,n22,sector

  contact 扇区只有 1 个 a 槽、每线 1 个 pack，缺位补 0；末位 sector 位防止
  contact J[{0},{{0},{0}}] 与 top J[{0,0},{{0,0,0},{0,0,0}}] 撞成同一元组。
  RR 消元序两层：族序（先定义者最后消元＝优先存活）压过指标幂次；族内按**指标
  值之和升序**，同和按元组逐位比。故族序管 target/非 target 两块，族内＝
  Σa＋Σb＋Σtheta 阶数＋sector 位，是总幂次升序的物理可解释近似。非 target 保持
  导出的 `B[d1,d2,d3]` 原名不动，只有 target 在方程文件里改名，映射落
  target_map.tsv。define-family 必须显式给 `--indices=<n>`，否则 RR 改用 `T@i`
  紧凑名、下游正则全失配。

- 判据（四态，严格确认盒内全被约化）：①完整约化到 RR 列基；②自身是列（表观
  主积分，判据取 `show-equation-masters` 的**权威留剩集**，不看 CO 列——只看 CO
  会把「自身是列但没有任何 target 约化到它」的表观主积分误判成闭包破坏）；
  ③被系统证零（solve 后单顶点非零系数方程 I*(c)==0，c≠0，来自 dump-equations
  的 16 进制模 2^64 系数）；④四者皆无＝闭包破坏，硬失败。
  盒外列单独登记（outBoxCols）：红线对象是"target 约化需要盒外主积分"，不是
  "系统里存在盒外留剩"。

- 认证纯数值、单点：pt1＝(ip1,ip2,dsc3)＝(23/9, 29/11, 17/7)；reconstruct0
  0 变量重构（不用 FireFly、无需 ccc 载体）。

用法：python -X utf8 01-bubble/code/generic/01_certification/0101_box_cert.py
         [--dry] [--ex 3] [--reuse] [--point pt1|pt2] [--stage gent0]
         [--ref 01-bubble/tmp_results/box_work_<基准 stage>]
输出：01-bubble/tmp_results/box_work_<stage>/（target_map.tsv、system_tfirst.eqns、
      keep.txt、solved_dump.txt、rr_stdout.txt、reconstruct_out.txt、
      ratracer_run.log、apparent_masters.tsv、box_report.txt）。
"""

import os
import re
import subprocess
import sys

# 任务根＝本脚本上溯 4 级（01-bubble/code/generic/01_certification/）；接统一路径配置。
_TASK_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                           "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))
from paths import P  # noqa: E402
PROJECT_ROOT = P("PROJECT_ROOT")
TMP = os.path.join(PROJECT_ROOT, "bubble", "tmp_results")
WSL_REDUCTION_ROOT = "/root/000_working_space/dSibpCDE/reduction"
CCC = "ccc"
N_SLOTS_T = 2   # a 侧（t）槽位数：a[v1], a[v2]
N_SLOTS_K = 2   # b 侧（k）槽位数：b[1], b[2]
# 优先族 T 的指标元组（9 个）：a1,a2,b1,n11,n12,b2,n21,n22,sector
N_T_INDICES = 9
ORDER_DESC = ("targetFirst(family T defined before B; T indices = "
              "a1,a2,b1,n11,n12,b2,n21,n22,sector; within T by index-sum asc "
              "= Sa+Sb+Stheta+sector)")
# ratracer 积分名：T 族（9 指标）或导出的 B 族（base-99 三指标）
NAME_RE = r"(?:T\[-?\d+(?:,-?\d+){8}\]|B\[\d+,\d+,\d+\])"
POINTS = {"pt1": ("23/9", "29/11", "17/7"), "pt2": ("19/11", "31/13", "25/9")}


def target_tname(a, p1, p2):
    """target 的 J 键指标 -> 优先族 T 的名字（指标自然对应 a/b/theta 槽）。

    026 导出只有两种形状：top＝2 个 a 槽＋每线 3 槽 pack；subsector＝1 个 a 槽＋
    每线 1 槽 pack（接触扇区已按镜像轨道合并）。其余形状一律报错，不静默补 0。"""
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
    """两线有效宇称（E/O 各一字符）：正常线 π=b+n1+n2 mod 2；收缩线 bS+1 mod 2。"""
    def pi(p):
        return (p[0] + 1) % 2 if len(p) == 1 else sum(p) % 2
    return ("E" if pi(p1) == 0 else "O") + ("E" if pi(p2) == 0 else "O")


def sumpow(a, p1, p2):
    """Σa＋Σb 总幂次（b 侧取各 pack 首槽＝传播子幂）。"""
    return sum(a) + (p1[0] if p1 else 0) + (p2[0] if p2 else 0)


def load_stage_map(stage_dir):
    """integral_map.tsv -> (全表行列表, bname->(flat,sector,jkey) 映射)。"""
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


def run_rr(stage_dir, work, stage, eqns_file, point):
    # 资源判定：ratracer 并行≥4 或 MemAvailable<24GiB 让行。
    # wsl.exe 会吃双引号与 awk 的 $n（本机实测 rc=127），故拆两条无 $ 命令。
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
    job = "genbox_%s_rt" % stage
    # 族定义序＝消元优先级：T（target）先定义＝最后消元＝优先存活；B 其余积分。
    # 必须显式给 --indices，否则 RR 改用 T@i 紧凑名、下游正则全失配。
    # choose-equation-outputs 不给 --family＝跨全部族生效（T 与 B 都要取）。
    fams = "define-family T --indices=%d define-family B --indices=3" % N_T_INDICES
    cmd = ("cd %s/%s && ratracer set ip1 %s set ip2 %s set dsc3 %s "
           "%s "
           "load-equations %s solve-equations show-equation-masters "
           "dump-equations --to=%s "
           "choose-equation-outputs --maxr=999 --maxs=999 --maxd=999 "
           "keep-outputs %s optimize finalize reconstruct0 --threads=16 --to=%s"
           % (WSL_REDUCTION_ROOT, job, point[0], point[1], point[2],
              fams,
              to_mount(eqns_file),
              to_mount(dump_win),
              to_mount(os.path.join(work, "keep.txt")), to_mount(out_win)))
    subprocess.run(["wsl.exe", "bash", "-lc", "mkdir -p %s/%s" % (WSL_REDUCTION_ROOT, job)],
                   check=True)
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
    """reconstruct_out.txt -> {target 名: {列名}}（纯数值系统，只取结构不取值）。"""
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
    path = os.path.join(work, "solved_dump.txt")
    if not os.path.exists(path):
        return zeros
    text = open(path, encoding="utf-8").read()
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
    """summary.txt -> 包络/积分数/方程数（Mathematica InputForm 关联，单行）。"""
    out = {}
    path = os.path.join(stage_dir, "summary.txt")
    if not os.path.exists(path):
        return out
    text = open(path, encoding="utf-8").read()
    for key in ("integralCount", "equationCount", "templateCount"):
        m = re.search(r'"%s" -> (\d+)' % key, text)
        if m:
            out[key] = int(m.group(1))
    m = re.search(r'"envelope" -> \{\{a\[v1\], (-?\d+), (-?\d+)\}.*?'
                  r'\{b\[1\], (-?\d+), (-?\d+)\}', text)
    if m:
        out["envelope"] = "a[%s,%s] b[%s,%s]" % m.groups()
    return out


def main():
    dry = "--dry" in sys.argv
    reuse = "--reuse" in sys.argv
    ex = int(sys.argv[sys.argv.index("--ex") + 1]) if "--ex" in sys.argv else 3
    stage = sys.argv[sys.argv.index("--stage") + 1] if "--stage" in sys.argv else "gent0"
    ref = sys.argv[sys.argv.index("--ref") + 1] if "--ref" in sys.argv else None
    point_name = sys.argv[sys.argv.index("--point") + 1] if "--point" in sys.argv else "pt1"
    point = POINTS[point_name]

    stage_dir = os.path.join(TMP, "01_numeric_" + stage)
    work = os.path.join(TMP, "box_work_" + stage)
    if point_name != "pt1":
        work += "_" + point_name

    rows, full = load_stage_map(stage_dir)
    targets = box_targets(rows, ex)
    name_of, old_of = build_target_names(targets)
    build_inputs(work, targets, name_of, len(rows) - len(targets))

    text = open(os.path.join(stage_dir, "probe.eqns"), encoding="utf-8").read()
    eqns_file = os.path.join(work, "system_tfirst.eqns")
    with open(eqns_file, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(rewrite_targets(text, name_of))
    print("[box] target 前置改写完成：%s（族序 T 先、B 后；T 指标 %d 个）"
          % (os.path.basename(eqns_file), N_T_INDICES))
    if dry:
        print("[box] DRY：输入已生成于 %s" % work)
        return 0

    out_path = os.path.join(work, "reconstruct_out.txt")
    if reuse and not os.path.exists(out_path):
        print("[box] --reuse 但 %s 不存在，中止" % out_path)
        return 1
    if not reuse and not run_rr(stage_dir, work, stage, eqns_file, point):
        print("[box] RR 未完成，中止（输入保留于 %s）" % work)
        return 1

    # T 名映回 bname；非 target 的列本就是 B 名，原样保留。
    back = lambda x: old_of.get(x, x)  # noqa: E731
    values = {back(k): {back(c) for c in v} for k, v in parse_output(work).items()}
    # cols＝target 约化**实际用到**的列：盒外列只在这里登记。sur＝show-equation-masters
    # 的全系统权威留剩集，用作态②判据；只看 CO 列会把「自身是列但没有任何 target
    # 约化到它」的表观主积分误判成闭包破坏。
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
        fh.write("stage\t%s\nex\t%d\npoint\t%s\ntargets\t%d\nmastersInBox\t%d\ncols\t%d\n"
                 "outBoxCols\t%d\nsystemMasters\t%d\nreduced\t%d\nzeros\t%d\nbroken\t%d\n"
                 % (stage, ex, point_name, len(targets), len(masters_in_box), len(cols),
                    len(outbox_cols), len(sur), len(reduced), len(zeros), len(broken)))
        fh.write("envelope\t%s\n" % summ.get("envelope", "?"))
        fh.write("ordering\t%s\n" % ORDER_DESC)
        fh.write("templateCount\t%s\nintegralCount\t%s\nequationCount\t%s\nrrWallSeconds\t%s\n"
                 % (summ.get("templateCount", "?"), summ.get("integralCount", "?"),
                    summ.get("equationCount", "?"), rr_wall))
        fh.write("mastersInBoxFlat\t%s\n"
                 % ",".join(str(f) for f, _, _, _ in sorted(masters_in_box)))
        fh.write("mastersInBoxJ\t%s\n"
                 % ",".join(j for _, _, _, j in sorted(masters_in_box)))
        fh.write("outBoxColsJ\t%s\n" % ",".join(full[c][2] for c in outbox_cols))
        fh.write("zerosJ\t%s\n" % ",".join(full[b][2] for b in sorted(zeros)))
        fh.write("status\tPASS\n")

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
        print("[box] 对表 %s：盒内 J 键 %s（基准 %d）"
              % (ref, "全同" if not (add_in or lost_in) else "漂移", len(ref_in)))
        if add_in:
            print("[box] 盒内新增：%s" % sorted(add_in))
        if lost_in:
            print("[box] 盒内消失：%s" % sorted(lost_in))
        print("[box] 盒外列 J 键 %s（基准 %d）"
              % ("全同" if not (add_out or lost_out) else "换列", len(ref_out)))
        if add_out:
            print("[box] 盒外新增：%s" % sorted(add_out))
        if lost_out:
            print("[box] 盒外消失：%s" % sorted(lost_out))
    print("[box] 报告：%s" % os.path.join(work, "box_report.txt"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
