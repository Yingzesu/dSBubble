# -*- coding: utf-8 -*-
"""general E1≠E2 双 theta bubble dlog 候选表构造（步骤 3.1）。

lsym 线交换纪元（2026-11-01，dSIBP final＋17 主积分 lsym 基）：
- 宿主 stage＝`02_de_lsde`（全宇称、symmetryRules＝线交换、对称幂次零点探针），
  **所有宇称类候选都做 integral_map 映射**；canon_j 输出 lsym 规范形
  （类比特骑 b 较小线、subsector 槽 b 升序），镜像候选规范化后同签名自动折叠；
- 商表示 n2≡0 仍成立（top 整线 pack 只有 (b,0,0)/(b,1,0)）；
- subsector 为两 pack 各 1 槽的 `J[{a},{{s1},{s2}},{}}]`，(s1,s2) b 排序后
  (s2,s1) 形自动并轨；
- 宇称口径（与 masters_t3.tsv 实测一致）：top 每线 π＝(b+n1+n2) mod 2，
  subsector 每槽 π＝(s+1) mod 2（收缩线口径），首字母＝线 1；但 fold 会搬运 θ 位，
  **逐线 π 不是 fold 不变量**，候选齐次性按全宇称 Σ(b+n1+n2) mod 2（subsector 为
  (s1+s2) mod 2）判，逐线标签只作规范表示下的信息列 perLine。

五类系数出处与商映射规则沿用 basis conventions
（2604.14549 eq.27-31 v3 核实）：14 代表过 σ 坍缩成 6 个独立 top 对象
（tA、tB_I、tB_C、tC、tD、tE）＋真空锚点 t0，全部 EE；奇宇称伴由逐线离散态翻转
n1 -> 1-n1 生成（b 幂不动）。tB_C/tB_full 系数只含 ss11 与常数，按商移植原样
转录到 general（general 下是否需要 E_i 修正是 dlog DE 试探阶段的检验项，不预改）。

输入：--stage <02_de_de>（读 <stage>/integral_map.tsv 做 J 键→B 名映射）
输出：--outdir（缺省 reduction/bubble/generic/dlog_candidates/）
  candidates.tsv   列: name class2604 sector parity perLine jExpr bCombo status
  summary.txt      统计（按宇称类、映射状态）
  note_table.md    完整 markdown 表
"""

import argparse
import re
import sys
from pathlib import Path

# 任务根＝本脚本上溯 4 级（01-bubble/code/generic/03_dlog_basis/）；接统一路径配置。
_TASK_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(_TASK_ROOT / "common"))
from paths import P
PROJECT_ROOT = Path(P("PROJECT_ROOT"))
TMP_ROOT = PROJECT_ROOT / "bubble" / "tmp_results"


def norm_j(j_str: str) -> str:
    return re.sub(r"\s+", "", j_str)


def read_integral_map(stage_dir: Path) -> dict:
    mapping = {}
    path = stage_dir / "integral_map.tsv"
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line.startswith('"') and line.endswith('"'):
            line = line[1:-1].replace('\\"', '"')
        parts = line.split("\t")
        if len(parts) >= 4 and parts[0].isdigit():
            mapping[norm_j(parts[3])] = (parts[1], parts[2])
    return mapping


# ---------------------------------------------------------------------------
# J 记号构造（新纪元 026 口径）：top J[{a1,a2},{{b1,n11,n12},{b2,n21,n22}},{}]
# （商表示 n2≡0）；subsector J[{a},{{s1},{s2}},{}}]（两 pack 各 1 槽）。
# 候选格式：(name, class2604, sector, [(系数字符串, J 字符串), ...])
# ---------------------------------------------------------------------------

def j_sub(a, s1, s2):
    return "J[{" + f"{a}" + "},{{" + f"{s1}" + "},{" + f"{s2}" + "}},{}]"


def j_top(a1, a2, l1, l2):
    return "J[{" + f"{a1},{a2}" + "},{" + l1 + "," + l2 + "},{}]"


def flip_line(l_str: str) -> str:
    """单线离散态翻转 {b,n1,0} -> {b,1-n1,0}（宇称伴；b 幂不动）。"""
    m = re.fullmatch(r"\{(-?\d+),(\d+),0\}", l_str)
    if not m:
        raise ValueError("flip_line 只接受商表示整线 {b,n1,0}: %s" % l_str)
    return "{%s,%d,0}" % (m.group(1), 1 - int(m.group(2)))


TOP_RE = re.compile(
    r"J\[\{-?\d+,-?\d+\},\{(\{-?\d+,-?\d+,-?\d+\}),(\{-?\d+,-?\d+,-?\d+\})\},\{\}\]")
SUB_RE = re.compile(
    r"J\[\{-?\d+\},\{\{(-?\d+)\},\{(-?\d+)\}\},\{\}\]")
TOP_FULL_RE = re.compile(
    r"J\[\{(-?\d+),(-?\d+)\},\{\{(-?\d+),(\d+),(\d+)\},\{(-?\d+),(\d+),(\d+)\}\},\{\}\]")


def canon_j(j_str: str) -> str:
    """lsym 线交换规范形（2026-11-01 纪元；bubble2theta_line_sym.wl 同口径）。

    026 内置 fold（canonicalDirection＝parityToFirstLine）先把 θ 位搬到线 1：
        F[id1,1,0]F[id2,0,0] == F[id1,0,0]F[id2,1,0]
        F[id1,1,0]F[id2,1,0] == F[id1,0,0]F[id2,0,0]
    （均不带符号）；线交换规则再 b 排序、类比特 c 骑 b 较小的线（blsCanonTop：
    {{min(b1,b2), c, 0}, {max(b1,b2), 0, 0}}，c=n1+n2 mod 2），subsector 槽
    b 升序（blsCanonSub）。σ=+1 无符号相位，规范化不改系数。镜像候选
    （tA_mirror 等）规范化后与本体同签名，被 combo_signature 去重自动折叠。"""
    s = norm_j(j_str)
    m = re.fullmatch(r"J\[\{(-?\d+)\},\{\{(-?\d+)\},\{(-?\d+)\}\},\{\}\]", s)
    if m:
        a = int(m.group(1))
        s1, s2 = sorted((int(m.group(2)), int(m.group(3))))
        return "J[{%d},{{%d},{%d}},{}]" % (a, s1, s2)
    m = TOP_FULL_RE.fullmatch(s)
    if not m:
        return s
    a1, a2, b1, n11, n12, b2, n21, n22 = map(int, m.groups())
    if n12 or n22:
        raise ValueError("canon_j 只接受商表示 n2≡0: %s" % j_str)
    c = (n11 + n21) % 2
    lo, hi = sorted((b1, b2))
    return "J[{%d,%d},{{%d,%d,0},{%d,0,0}},{}]" % (a1, a2, lo, c, hi)


def _p(x: int) -> str:
    return "E" if x % 2 == 0 else "O"


def per_line_label(j_str: str) -> str:
    """逐线宇称标签（商表示 n2≡0）：
    top：按线 b+n1+n2 奇偶给 EE/EO/OE/OO（首字母=线1）；
    subsector：按收缩线口径 π=(s+1) mod 2 逐槽给（与 masters_t3.tsv 的 parity 列一致）。
    注意：fold（parityToFirstLine）会搬运 θ 位、改变逐线标签，故此标签**不是**
    fold 不变量，只作规范表示下的信息列；齐次性一律按 total_label 判。"""
    s = norm_j(j_str)
    m = SUB_RE.fullmatch(s)
    if m:
        g = list(map(int, m.groups()))
        return _p(g[0] + 1) + _p(g[1] + 1)
    m = TOP_RE.fullmatch(s)
    if m:
        def lp(l):
            g = list(map(int, l.strip("{}").split(",")))
            return _p(g[0] + g[1] + g[2])
        return lp(m.group(1)) + lp(m.group(2))
    raise ValueError("per_line_label 无法解析: %s" % j_str)


def total_label(j_str: str) -> str:
    """fold 不变的全宇称（全体 b+n1+n2 之和的奇偶；subsector 为 (s1+s2) mod 2）。"""
    s = norm_j(j_str)
    m = SUB_RE.fullmatch(s)
    if m:
        g = list(map(int, m.groups()))
        return _p(g[0] + g[1])
    m = TOP_FULL_RE.fullmatch(s)
    if m:
        g = list(map(int, m.groups()))
        return _p(g[2] + g[3] + g[4] + g[5] + g[6] + g[7])
    raise ValueError("total_label 无法解析: %s" % j_str)


def flip_terms(terms, which):
    """组合候选的宇称伴：which ∈ {1,2,'both'}，逐项翻转对应线。"""
    out = []
    for coeff, j in terms:
        s = norm_j(j)
        m = TOP_RE.fullmatch(s)
        if not m:
            raise ValueError("flip_terms 只处理 top 候选: %s" % j)
        l1, l2 = m.group(1), m.group(2)
        if which in (1, "both"):
            l1 = flip_line(l1)
        if which in (2, "both"):
            l2 = flip_line(l2)
        a_part = s[: s.index(",{{")]  # "J[{a1,a2}"（已含 a-list 闭括号）
        out.append((coeff, a_part + ",{" + l1 + "," + l2 + "},{}]"))
    return out


def add_parity_partners(c, name, cls, sector, terms):
    """为候选补全三个奇宇称伴（翻线1/线2/双翻），命名 name_o1/_o2/_oo。"""
    for tag, which in (("_o1", 1), ("_o2", 2), ("_oo", "both")):
        c.append((name + tag, cls + "~parity", sector, flip_terms(terms, which)))


def build_top_candidates(all_parity: bool):
    """top 候选：五类商像＋镜像＋锚点＋邻域池；all_parity 时附奇宇称伴。"""
    c = []
    singles = []
    combos = []

    def add_single(name, cls, expr):
        singles.append((name, cls, expr))

    def add_combo(name, cls, terms):
        combos.append((name, cls, terms))

    # (a) Gram×dlog 商像＋线镜像
    add_single("tA", "(a)", j_top(0, 0, "{0,0,0}", "{1,1,0}"))
    add_single("tA_mirror", "(a)", j_top(0, 0, "{1,1,0}", "{0,0,0}"))
    # (b) I 项与 C_n 项（eq.28 系数 v3 核实）；a-镜像在 general 为独立候选
    add_single("tB_I", "(b)I", j_top(0, 1, "{0,0,0}", "{0,0,0}"))
    add_single("tB_I_amirror", "(b)I~amirror", j_top(1, 0, "{0,0,0}", "{0,0,0}"))
    add_combo("tB_C", "(b)C", [
        ("ss11", j_top(0, 1, "{1,1,0}", "{1,1,0}")),
        ("-1", j_top(0, 1, "{-1,1,0}", "{1,1,0}")),
        ("-1", j_top(0, 1, "{1,1,0}", "{-1,1,0}")),
    ])
    add_combo("tB_C_amirror", "(b)C~amirror", [
        ("ss11", j_top(1, 0, "{1,1,0}", "{1,1,0}")),
        ("-1", j_top(1, 0, "{-1,1,0}", "{1,1,0}")),
        ("-1", j_top(1, 0, "{1,1,0}", "{-1,1,0}")),
    ])
    add_combo("tB_full", "(b)I+1/2C", [
        ("1", j_top(0, 1, "{0,0,0}", "{0,0,0}")),
        ("ss11/2", j_top(0, 1, "{1,1,0}", "{1,1,0}")),
        ("-1/2", j_top(0, 1, "{-1,1,0}", "{1,1,0}")),
        ("-1/2", j_top(0, 1, "{1,1,0}", "{-1,1,0}")),
    ])
    add_combo("tB_full_amirror", "(b)I+1/2C~amirror", [
        ("1", j_top(1, 0, "{0,0,0}", "{0,0,0}")),
        ("ss11/2", j_top(1, 0, "{1,1,0}", "{1,1,0}")),
        ("-1/2", j_top(1, 0, "{-1,1,0}", "{1,1,0}")),
        ("-1/2", j_top(1, 0, "{1,1,0}", "{-1,1,0}")),
    ])
    # (c) dlog x1∧dlog x2 商像＋a 抬升
    add_single("tC", "(c)", j_top(0, 0, "{2,0,0}", "{2,0,0}"))
    add_single("tC_a1", "(c)+", j_top(0, 1, "{2,0,0}", "{2,0,0}"))
    add_single("tC_a2", "(c)+", j_top(1, 1, "{2,0,0}", "{2,0,0}"))
    # (d) ∂P2 fiber×dlog x2 商像；线/顶点镜像全列（general 下均独立）
    add_single("tD", "(d)", j_top(0, 1, "{1,1,0}", "{2,0,0}"))
    add_single("tD_linmirror", "(d)~linmirror", j_top(0, 1, "{2,0,0}", "{1,1,0}"))
    add_single("tD_amirror", "(d)~amirror", j_top(1, 0, "{1,1,0}", "{2,0,0}"))
    add_single("tD_both", "(d)~both", j_top(1, 0, "{2,0,0}", "{1,1,0}"))
    # (e) ∂x2 Ω^ex 商像＋线镜像
    add_single("tE", "(e)", j_top(0, 0, "{1,1,0}", "{3,1,0}"))
    add_single("tE_mirror", "(e)~linmirror", j_top(0, 0, "{3,1,0}", "{1,1,0}"))
    # 真空锚点（对角线 noparw1 EE 幸存者 #1 同构；gee 认证 t0=J[{0,0}] 真锚点）
    add_single("t0_vacuum", "anchor", j_top(0, 0, "{0,0,0}", "{0,0,0}"))
    # 邻域冗余池（U·Φ/字母核小指标变体；稳定性检验负责裁剪）
    for name, a1, a2, l1, l2 in [
        ("x_c2v1", 0, 0, "{3,1,0}", "{2,0,0}"),
        ("x_c2v2", 0, 0, "{2,0,0}", "{3,1,0}"),
        ("x_e33", 0, 0, "{3,1,0}", "{3,1,0}"),
        ("x_e33a", 0, 1, "{3,1,0}", "{3,1,0}"),
        ("x_d13", 0, 1, "{1,1,0}", "{3,1,0}"),
        ("x_d13m", 0, 1, "{3,1,0}", "{1,1,0}"),
        ("x_u11", 0, 0, "{1,1,0}", "{1,1,0}"),
        ("x_u11a", 0, 1, "{1,1,0}", "{1,1,0}"),
        ("x_u22a", 1, 1, "{2,0,0}", "{1,1,0}"),
        ("x_u22b", 1, 1, "{1,1,0}", "{2,0,0}"),
        ("x_u44", 0, 1, "{4,0,0}", "{2,0,0}"),
        ("x_u44m", 0, 1, "{2,0,0}", "{4,0,0}"),
    ]:
        add_single(name, "extra", j_top(a1, a2, l1, l2))

    c.extend((n, cl, "top", e if isinstance(e, list) else [("1", e)])
             for n, cl, e in [(x[0], x[1], x[2]) for x in singles])
    c.extend((n, cl, "top", t) for n, cl, t in combos)
    if all_parity:
        for name, cls, expr in singles:
            add_parity_partners(c, name, cls, "top",
                                [("1", expr)])
        for name, cls, terms in combos:
            add_parity_partners(c, name, cls, "top", terms)
    return c


def build_sub_candidates(smax: int):
    """subsector 池：`J[{a},{{s1},{s2}},{}}]`，a∈{0,1}、s1,s2∈[0,smax]。
    026 已按镜像轨道合并旧的 e1/e2 形；lsym 规范形 b 排序后 (s2,s1) 代表
    在签名去重处自动并轨；遍历 s1,s2 即覆盖四个宇称类，无需另造宇称伴。"""
    c = []
    for a in (0, 1):
        for s1 in range(0, smax + 1):
            for s2 in range(0, smax + 1):
                c.append((f"sub_a{a}_s{s1}s{s2}", "subpool", "subsector",
                          [("1", j_sub(a, s1, s2))]))
    return c


def combo_signature(terms):
    return tuple(sorted((norm_j(j), c) for c, j in terms))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="02_de_lsde")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--smax", type=int, default=3,
                    help="subsector 池的槽幂上限 s1,s2∈[0,smax]（缺省 3）")
    ap.add_argument("--ee-only", action="store_true",
                    help="只生成 EE 候选（旧行为；新纪元宿主全宇称，缺省全生成）")
    args = ap.parse_args()

    stage_dir = TMP_ROOT / args.stage
    if not (stage_dir / "integral_map.tsv").exists():
        print(f"[0301] 失败：{stage_dir / 'integral_map.tsv'} 不存在")
        return 1
    stage = stage_dir.name
    outdir = Path(args.outdir) if args.outdir else \
        PROJECT_ROOT / "reduction" / "bubble" / "generic" / "dlog_candidates"
    outdir.mkdir(parents=True, exist_ok=True)

    imap = read_integral_map(stage_dir)
    print(f"[0301] stage={stage}  integrals={len(imap)}")

    raw = build_top_candidates(all_parity=not args.ee_only) \
        + build_sub_candidates(args.smax)

    rows, seen = [], {}
    for name, cls, sector, raw_terms in raw:
        terms = [(c, canon_j(j)) for c, j in raw_terms]
        sig = combo_signature(terms)
        if sig in seen:
            continue
        seen[sig] = name
        totals = {total_label(j) for _c, j in terms}
        if len(totals) > 1:
            raise RuntimeError("候选 %s 全宇称不齐次: %s" % (name, totals))
        total = totals.pop()
        perline = "/".join(sorted({per_line_label(j) for _c, j in terms}))
        j_list, b_list, miss = [], [], 0
        for coeff, j in terms:
            key = norm_j(j)
            j_list.append(f"{coeff}*{j}" if coeff != "1" else j)
            hit = imap.get(key)
            if hit is None:
                miss += 1
                b_list.append(f"{coeff}*MISSING({j})")
            else:
                bname, _sec = hit
                b_list.append(f"{coeff}*{bname}" if coeff != "1" else bname)
        status = "ok" if miss == 0 else f"missing{miss}"
        rows.append((name, cls, sector, total, perline,
                     " + ".join(j_list), " + ".join(b_list), status))

    tsv = outdir / "candidates.tsv"
    with tsv.open("w", encoding="utf-8", newline="\n") as f:
        f.write("name\tclass2604\tsector\tparity\tperLine\tjExpr\tbCombo\tstatus\n")
        for r in rows:
            f.write("\t".join(r) + "\n")

    md = outdir / "note_table.md"
    with md.open("w", encoding="utf-8", newline="\n") as f:
        f.write("| name | 2604类 | sector | 全宇称 | 逐线宇称 | 表达式 | 映射 | 状态 |\n")
        f.write("|---|---|---|---|---|---|---|---|\n")
        for name, cls, sector, total, perline, jexpr, bcombo, status in rows:
            f.write(f"| {name} | {cls} | {sector} | {total} | {perline} | "
                    f"`{jexpr}` | {bcombo} | {status} |\n")

    by_parity, by_sector = {}, {}
    for r in rows:
        by_parity.setdefault(r[3], []).append(r)
        by_sector.setdefault(r[2], []).append(r)
    ok_rows = [r for r in rows if r[7] == "ok"]
    lines = [
        f"stage: {stage} ({len(imap)} integrals, 全宇称宿主)",
        f"候选总数（去重后）: {len(rows)}   全部成员可映射 ok: {len(ok_rows)}   "
        f"有缺失: {len(rows) - len(ok_rows)}",
        "按 sector: " + ", ".join(f"{k}={len(v)}" for k, v in sorted(by_sector.items())),
        "按全宇称: " + ", ".join(f"{k}={len(v)}" for k, v in sorted(by_parity.items())),
        "ok 按全宇称: " + ", ".join(
            f"{k}={sum(1 for r in v if r[7] == 'ok')}"
            for k, v in sorted(by_parity.items())),
        "缺失名单: " + (", ".join(r[0] for r in rows if r[7] != "ok") or "无"),
        "说明: parity＝fold 不变的全宇称；perLine＝规范表示下的逐线标签（fold 搬运 θ 位，"
        "同一候选各成员可不同，仅作信息列）。MISSING＝该 J 键不在 stage 撒点包络内"
        "（E_DE 外的构造候选），只记录不进约化；候选是否 dlog 由步骤 3/4 的解析约化判定，"
        "本表不做判定。",
    ]
    (outdir / "summary.txt").write_text("\n".join(lines) + "\n",
                                        encoding="utf-8", newline="\n")
    print("[0301] " + " | ".join(lines[:5]))
    print(f"[0301] written: {tsv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
