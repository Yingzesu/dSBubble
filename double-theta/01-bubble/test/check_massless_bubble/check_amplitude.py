# check_amplitude.py —— 结果 check：双 theta 主线 05 振幅 vs 论文 massless χ³ 印刷值。
# 只读主线 0506 产物（CHI3_AMPRT/06_assemble 的 run_data_{a,b}.json＋finals.json），
# 做 [f] s₋₃(t) 精确有理、[h] sₙ(0) vs 论文 sₙ(δ=7)、[g] 双网格一致＋VERDICT。
# 计算管线在 01-bubble/code/generic/05_chi3_amplitude/（主线闭环）；本脚本只做对表。
import os
import sys
import json
import importlib.util
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
_TASK_ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(_TASK_ROOT, "common"))
from paths import PATHS  # noqa: E402
from flint import acb, ctx  # noqa: E402

# 载入主线 0506（取 paper_sn/paper_s3_exact/fa/阈值；模块级会加载 0501/0503/0508）
_spec = importlib.util.spec_from_file_location(
    "amp0506", os.path.join(_TASK_ROOT, PATHS["CHI3_AMP"], "0506_assemble.py"))
M = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(M)
ctx.prec = 440

OUT = os.path.join(PATHS["CHI3_AMPRT"], "06_assemble")
RESULTS = os.path.join(PATHS["CHK_MLCHI3"], "results")


def load_run(tag):
    d = json.load(open(os.path.join(OUT, "run_data_%s.json" % tag),
                       encoding="utf-8"))
    ts = [Fraction(s) for s in d["ts"]]
    e1 = [Fraction(s) for s in d["E1"]]
    e2 = [Fraction(s) for s in d["E2"]]
    return ts, e1, e2, d["sA"], d["sB"]


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    os.makedirs(RESULTS, exist_ok=True)
    log = []

    def say(s):
        log.append(s)
        print(s)

    paper = M.paper_sn()
    say("结果 check：主线 05_chi3_amplitude 产物 vs 论文 massless χ³（δ=7）")
    say("输入：%s" % OUT)

    # [f] s₋₃(t) vs 论文 general-E leading 精确有理（逐 t）
    worst_s3 = 0.0
    ok_s3 = True
    for tag in ("a", "b"):
        ts, e1, e2, sA, sB = load_run(tag)
        for i in range(len(ts)):
            ex = M.paper_s3_exact(e1[i], e2[i])
            for sc in (sA, sB):
                v = acb(sc[i]["-3"][0])
                rel = float(abs(v - M.fa(ex))) / float(abs(M.fa(ex)))
                worst_s3 = max(worst_s3, rel)
                if rel > M.S3_EXACT_REL:
                    ok_s3 = False
    say("[f] s−3(t) vs 论文精确有理: max rel %.3e（阈 %g）"
        % (worst_s3, M.S3_EXACT_REL))

    # [h] sₙ(0)（主线 finals.json）vs 论文 sₙ(δ=7)
    finals = json.load(open(os.path.join(OUT, "finals.json"), encoding="utf-8"))
    say("")
    say("[h] sₙ(0) vs 论文 sₙ(δ=7)（manuscript ），阈 %g：" % M.PAPER_REL)
    ok_paper = True
    s0 = {}
    for tag in ("A", "B"):
        s0[tag] = {}
        for n in range(-3, 1):
            v = acb(finals[tag][str(n)][0])
            s0[tag][n] = v
            pv = paper[n]
            rel = float(abs(v - pv)) / float(abs(pv))
            say("  [%s] s%d(0) = %s   paper rel %.3e %s"
                % (tag, n, v.str(16), rel,
                   "OK" if rel <= M.PAPER_REL else "FAIL"))
            if rel > M.PAPER_REL:
                ok_paper = False

    # [g] 双网格一致
    ok_grid = True
    for n in range(-3, 1):
        d = float(abs(s0["A"][n] - s0["B"][n])) / float(abs(paper[n]))
        say("  [g] 网格 A vs B s%d: rel %.3e" % (n, d))
        if d > M.PAPER_REL:
            ok_grid = False

    verdict = ok_s3 and ok_paper and ok_grid
    say("")
    say("[v] VERDICT: %s" % ("PASS" if verdict else "FAIL"))
    with open(os.path.join(RESULTS, "06_assemble_report.md"), "w",
              encoding="utf-8", newline="\n") as f:
        f.write("# 06 振幅结果 check（主线 05_chi3_amplitude vs 论文）\n\n")
        f.write("结论：**%s**\n\n```\n" % ("PASS" if verdict else "FAIL"))
        f.write("\n".join(log) + "\n```\n")
    return 0 if verdict else 1


if __name__ == "__main__":
    sys.exit(main())