# -*- coding: utf-8 -*-
"""general 线步骤 4.2 的第二道装配判据：符号 Ω 与步骤 2 的数值 DE 逐元对表。

两条路径独立：
  0210_de_matrix.py  —— DV 对象入 IBP、`reconstruct0` 数值求解，得 de_matrices.tsv；
  0410_de_symbolic.wl —— 解析 CO 表代入 ds 展开，得符号 Ω，再取 stage 数值点。
同一数值点上必须逐元精确相等（Fraction 比较，不用浮点容差）。不过即说明解析
装配（相位、backend 实现、CO 代入）与数值装配至少有一条错。

输入：
  --sym   0410 的 omega_numeric.tsv（缺省 01-bubble/test/check_04_analytic/gen_full/）
  --num   0210 的 de_matrices.tsv（缺省 reduction/bubble/generic/de/）
输出：check_report.txt（逐变量一致元数、首个不符元位置与两侧值）
退出码：0 全等；1 输入缺失／解析失败；2 存在不符元。
"""

import argparse
import re
import sys
from fractions import Fraction
from pathlib import Path

_TASK_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(_TASK_ROOT / "common"))
from paths import P

PROJECT_ROOT = Path(P("PROJECT_ROOT"))

ENTRY_RE = re.compile(r"^(-?\d+(?:/\d+)?)(\*I)?$")


def parse_entry(text: str):
    """de_matrices.tsv 的矩阵元 -> (re, im) 精确有理对。

    实测该文件只出现纯实（a、a/b）与纯虚（a*I、a/b*I）两类写法，无 a+b*I 复合元。
    """
    m = ENTRY_RE.match(text.strip())
    if m is None:
        raise ValueError("无法解析矩阵元: %r" % text[:80])
    val = Fraction(m.group(1))
    return (Fraction(0), val) if m.group(2) else (val, Fraction(0))


def read_numeric(path: Path) -> dict:
    """de_matrices.tsv -> {var: {(i,j): (re, im)}}；基序一并返回供校验。"""
    mats = {}
    basis = []
    var = None
    row = 0
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip().strip('"')
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if f[0] == "nBasis":
            continue
        if f[0] == "basis":
            basis.append((int(f[1]), f[2]))
            continue
        if f[0] == "omega":
            var = f[1]
            mats[var] = {}
            row = 0
            continue
        if f[0] == "row":
            row += 1
            cells = f[1:]
            if len(cells) != len(basis):
                raise ValueError("行宽 %d ≠ 基长 %d（var=%s row=%d）"
                                 % (len(cells), len(basis), var, row))
            for j, c in enumerate(cells, start=1):
                mats[var][(row, j)] = parse_entry(c)
    return mats, basis


def read_symbolic(path: Path) -> dict:
    """omega_numeric.tsv -> {var: {(i,j): (re, im)}}。"""
    mats = {}
    with path.open(encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header != ["var", "i", "j", "re", "im"]:
            raise ValueError("omega_numeric.tsv 表头异常: %r" % header)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 5:
                continue
            v, i, j, re_s, im_s = f
            mats.setdefault(v, {})[(int(i), int(j))] = (
                Fraction(re_s), Fraction(im_s))
    return mats


def fail(code: int, msg: str):
    print("[0411] 失败：" + msg)
    sys.exit(code)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sym", default=None)
    ap.add_argument("--num", default=None)
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()

    sym_dir = Path(args.sym) if args.sym else (
        PROJECT_ROOT / "bubble" / "test" / "check_04_analytic" / "gen_full")
    num_path = Path(args.num) if args.num else (
        PROJECT_ROOT / "reduction" / "bubble" / "generic" / "de" / "de_matrices.tsv")
    sym_path = sym_dir / "omega_numeric.tsv"
    for p in (sym_path, num_path):
        if not p.is_file():
            fail(1, "找不到 %s" % p)

    try:
        num, basis = read_numeric(num_path)
        sym = read_symbolic(sym_path)
    except ValueError as exc:
        fail(1, str(exc))

    if set(num) != set(sym):
        fail(1, "变量集不一致：数值 %s vs 符号 %s" % (sorted(num), sorted(sym)))

    lines = ["# 符号 Ω（0410）与数值 DE（0210）逐元精确对表",
             "sym\t%s" % sym_path, "num\t%s" % num_path,
             "nBasis\t%d" % len(basis)]
    bad_total = 0
    for var in ("ss11", "P1", "P2"):
        if var not in num:
            continue
        n = len(basis)
        bad = []
        for i in range(1, n + 1):
            for j in range(1, n + 1):
                if num[var][(i, j)] != sym[var][(i, j)]:
                    bad.append((i, j))
        bad_total += len(bad)
        lines.append("var\t%s\t元数\t%d\t不符\t%d" % (var, n * n, len(bad)))
        if bad:
            i, j = bad[0]
            lines.append("firstBad\t%s\t(%d,%d)\tnumeric\t%s\t%si\tsymbolic\t%s\t%si"
                         % (var, i, j, num[var][(i, j)][0], num[var][(i, j)][1],
                            sym[var][(i, j)][0], sym[var][(i, j)][1]))
    lines.append("status\t%s" % ("PASS" if bad_total == 0 else "FAIL"))

    out_dir = Path(args.outdir) if args.outdir else sym_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    report = out_dir / "numeric_consistency_report.txt"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print("[0411] 报告 -> %s" % report)
    sys.exit(0 if bad_total == 0 else 2)


if __name__ == "__main__":
    main()
