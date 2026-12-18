// 0508_fast_gpl.cpp —— 06 之 (c)：快速 GPL 词嵌套和求值器（纯 cln，WSL）。
//
// 用途：对给定（有理）(u,v) 点批量求值词表的 G 值，替代 06b 的逐词 GiNaC 求值
//   （GiNaC 对尾零词走符号变换/展开/求值，实测远慢于数值需求）。u 侧字母
//   ["0","-1","1/v","-1/v"]（宗量 u），v 侧 ["0","1","-1"]（宗量 v），词长 0..6；
//   本程序只算"无尾零"词；全零词与尾零词由 Python 端 shuffle 归约 DP 补齐。
//   P2（u>1 破坏 |u|<min|字母| 收敛域）走 Chen 链式拆分：输出 U1＝G(w;3/5)
//   全词表（原字母，收敛快，供装配的后缀段用）与 U2＝β 移位值（宗量 1、
//   字母 β_a=(a−3/5)/(u−3/5)，全部 |β|>1，供装配的前缀段用），Python 端按
//   G(w;u)=Σ_r G_β(w[:r];1)·G(w[r:];3/5) 装配（Chen 路径拼接：前缀走
//   [3/5,u] 的 β 拉回帧、后缀在 [0,3/5]；1-形式拉回恒等，无 Δ 因子）。
//   T± 模式（2026-11-27）：u 跨越字母 −1 的点（σP3/σP4，u<−1 且为钳缩字母
//   对 (−1,−1/v) 的中点）：输出 U1＝G(w;z_start) 直接表（z_start＝
//   −17/20±7i/20）＋逐段 β 帧 F00..Fnn（路径 z_start→u±2i/5→折半链→u，
//   每段宗量 1、字母 (a−P)/(Q−P) 全 |β|>1），Python 端按
//   G(w;u)=Σ_{r1≤…} Π 帧 逐步成对装配；tsign＝±1 选 i0 分支（链在 u 的
//   上/下半平面）。
//
// 数学：词＝ℓ 个前导零＋非零字母 b_1..b_m＋间隔 z_1..z_m（z_m=0），
//   G(w;u) = (−1)^m Σ_{N_1>…>N_m≥1} Π_j x_j^{N_j}·N_j^{−p_j}，
//   x_1=u/b_1、x_j=b_{j−1}/b_j；p_1=ℓ+1、p_j=z_{j−1}+1。
//   收敛条件：全部前缀积 |u/b_j|<1（直接式）／|1/β_j|<1（β 帧，宗量 1）。
//   迭代格式（同 q 同步、自外向内更新，内层用 q−1 时值）：
//   A_j += x_j^q·q^{−p_j}·A_{j+1}（A_{m+1}≡1），幂 x_j^q 逐步自乘维护；
//   A_1 即和。截断解析界：N=⌈((D+5)ln10+42)/δ⌉+32，δ=min_j(1−|u/b_j|)
//   （有理精确计算；界保守，含 lnN 修正与 32 步裕量）。
//   精度：工作 D+15 位（cl_default_float_format）；中间量溢出无虞（cl_F 指数
//   域极大，中间增长 ≤ e^{170}）。
//
// 输入（argv）：stagedir digits [ulo uhi vlo vhi [pidx]]（缺省全词/全点）。
//   stagedir/points.txt：pid un ud vn vd [D|S|T+|T-]（u=un/ud、v=vn/vd 精确
//   有理）；words_u.txt/words_v.txt：每行一词的 token 下标（U：0..3；V：0..2）。
// 输出（stdout）：每点 "P pid" 起头，随后 "U|U1|U2|V|F%02d id re im"（id＝
//   词全局序号，U1 仅无尾零词、U2/F 帧全词、U/V 无尾零词；re/im＝实/虚部
//   分开打印的 cln 十进制串，S/F/D/L/E 指数记号——cl_N 整体打印是
//   "re+imi" 复合串，Python 端无法直接解析）。
//
// 依赖：WSL Ubuntu-22.04 /usr/local 的 cln（g++ -O2 … -lcln）；无 GiNaC。
// 验证：对 06b（GiNaC）全词交叉对照＋闭式 log(1∓uv)＋Li2 级数＋shuffle 恒等式
//   ＋P1 点直接/拆分双算对照（驱动端 _main）。

#include <cln/cln.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace cln;

namespace {

// 求值点：精确有理 (u,v)＋求值模式（S＝一段 Chen 拆分；T±＝多段链，
//   tsign＝+1/−1 给出链在 u 上/下侧，对应字母 −1 的 ±i0 分支）
struct Point {
    std::string pid;
    cl_RA u, v;
    bool split;
    int tsign;
};

// 一词的嵌套和求值状态
struct WordProb {
    std::vector<cl_N> x;   // x_1..x_m（浮点）
    std::vector<cl_N> pw;  // x_j^q（维护幂）
    std::vector<cl_N> A;   // A_1..A_m（结果 = sign·A[0]）
    std::vector<int> p;    // p_j ∈ 1..6
    int sign;              // (−1)^m
    long Nbound;           // 截断步数（解析界）
};

// 带重试的文件打开：新写入的 stage 文件可能被 AV/9p 瞬时锁住
bool open_retry(std::ifstream& f, const std::string& path) {
    for (int attempt = 0; attempt < 6; attempt++) {
        f.open(path.c_str());
        if (f) return true;
        f.clear();
        std::this_thread::sleep_for(std::chrono::seconds(2));
    }
    return false;
}

// 读词表：每行 token 下标序列（空行＝空词）
std::vector<std::vector<int> > read_words(const std::string& path) {
    std::vector<std::vector<int> > out;
    std::ifstream f;
    if (!open_retry(f, path)) {
        std::cerr << "cannot open " << path << "\n";
        std::exit(2);
    }
    std::string line;
    while (std::getline(f, line)) {
        std::vector<int> w;
        std::istringstream ss(line);
        int t;
        while (ss >> t) w.push_back(t);
        out.push_back(w);
    }
    return out;
}

// 构造一词的求值状态；全零/尾零词返回 false（交 Python 端处理）。
// 字母零判定按字母值（β 帧无零字母，token 0 也非零）。
// Lr/zr 均为 cl_N（实字母与实宗量也走复型：S/T 拆分点的 m0、z2 可为
// 复有理精确值；b_1..b_m 仍限实非零字母＋复 z 的组合由调用方保证收敛）。
bool build_prob(const std::vector<int>& w, const std::vector<cl_N>& Lr,
                const cl_N& zr, int D, const std::string& tag,
                WordProb& P) {
    const int n = (int)w.size();
    if (n == 0) return false;
    int trail = 0;
    while (trail < n && Lr[w[n - 1 - trail]] == 0) trail++;
    if (trail > 0) return false;          // 尾零词：Python shuffle DP
    int lead = 0;
    while (lead < n && Lr[w[lead]] == 0) lead++;
    std::vector<cl_N> b;                  // 非零字母
    std::vector<int> z;                   // z_i＝b_i 之后的零个数
    int i = lead;
    while (i < n) {
        b.push_back(Lr[w[i]]);
        ++i;
        int zz = 0;
        while (i < n && Lr[w[i]] == 0) { ++zz; ++i; }
        z.push_back(zz);
    }
    const int m = (int)b.size();
    if (m == 0) return false;             // 全零词（已被 trail>0 拦截，防御）
    // δ = min_j (1−|z/b_j|)：|·| 取复模（有理精确，前缀积 Π_{i≤j}x_i = z/b_j）
    double dmin = 1.0;
    for (int j = 0; j < m; j++) {
        double apr = double_approx(abs(zr / b[j]));
        double d = 1.0 - apr;
        if (d < dmin) dmin = d;
    }
    if (dmin <= 0.0) {
        std::cerr << "发散: " << tag << " 前缀积≥1 (δ=" << dmin << ")\n";
        std::exit(3);
    }
    const double ln10 = std::log(10.0);
    P.Nbound = (long)std::ceil(((D + 5) * ln10 + 42.0) / dmin) + 32;
    P.x.resize(m);
    P.pw.resize(m);
    P.A.assign(m, cl_float(0));
    P.p.resize(m);
    P.sign = (m % 2 == 1) ? -1 : 1;
    P.x[0] = complex(cl_float(realpart(zr / b[0])),
                     cl_float(imagpart(zr / b[0])));
    P.p[0] = lead + 1;
    for (int j = 1; j < m; j++) {
        cl_N r = b[j - 1] / b[j];
        P.x[j] = complex(cl_float(realpart(r)), cl_float(imagpart(r)));
        P.p[j] = z[j - 1] + 1;
    }
    for (int j = 0; j < m; j++) P.pw[j] = P.x[j];
    return true;
}

// 批量扫描：q 外层（共享 1/q^p），词按截断降序排活跃表；每步自外向内更新。
void sweep(std::vector<WordProb>& probs) {
    std::vector<WordProb*> act;
    act.reserve(probs.size());
    for (size_t i = 0; i < probs.size(); i++) act.push_back(&probs[i]);
    std::sort(act.begin(), act.end(),
              [](const WordProb* a, const WordProb* b) {
                  return a->Nbound > b->Nbound;
              });
    size_t nactive = act.size();
    long q = 0;
    cl_F qp[7];
    while (nactive > 0) {
        ++q;
        cl_F qf = cl_float(cl_I(q));
        cl_F qi1 = cl_float(1) / qf;
        qp[1] = qi1;
        for (int p = 2; p <= 6; p++) qp[p] = qp[p - 1] * qi1;
        while (nactive > 0 && act[nactive - 1]->Nbound < q) --nactive;
        for (size_t wi = 0; wi < nactive; ++wi) {
            WordProb& P = *act[wi];
            const int m = (int)P.x.size();
            for (int j = 0; j < m; j++) {
                if (j + 1 == m) {
                    P.A[j] = P.A[j] + P.pw[j] * qp[P.p[j]];
                } else {
                    P.A[j] = P.A[j] + P.pw[j] * qp[P.p[j]] * P.A[j + 1];
                }
                P.pw[j] = P.pw[j] * P.x[j];
            }
        }
    }
}

// 求值一个字母侧：词区间 [lo,hi)，输出 "<tag> id 值" 行
void eval_side(const std::vector<std::vector<int> >& words,
               const std::vector<cl_N>& Lr, const cl_N& zr,
               const char* tag, long lo, long hi, int D) {
    std::vector<WordProb> probs;
    std::vector<int> ids;
    for (long i = lo; i < hi; i++) {
        WordProb P;
        if (build_prob(words[i], Lr, zr, D, tag, P)) {
            probs.push_back(P);
            ids.push_back((int)i);
        }
    }
    sweep(probs);
    for (size_t k = 0; k < probs.size(); k++) {
        cl_N val = (probs[k].sign < 0) ? -probs[k].A[0] : probs[k].A[0];
        std::cout << tag << " " << ids[k] << " " << realpart(val) << " "
                  << imagpart(val) << "\n";
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "用法: prog stagedir digits [ulo uhi vlo vhi [pidx]]\n";
        return 2;
    }
    std::string dir = argv[1];
    int D = std::atoi(argv[2]);
    long ulo = 0, uhi = 1 << 30, vlo = 0, vhi = 1 << 30;
    long pidx = -1;
    if (argc >= 7) {
        ulo = std::atol(argv[3]);
        uhi = std::atol(argv[4]);
        vlo = std::atol(argv[5]);
        vhi = std::atol(argv[6]);
    }
    if (argc >= 8) pidx = std::atol(argv[7]);
    default_float_format = float_format(D + 15);   // 工作精度 D+15 位

    // 读点表
    std::vector<Point> pts;
    {
        std::ifstream f;
        if (!open_retry(f, dir + "/points.txt")) {
            std::cerr << "cannot open " << dir << "/points.txt\n";
            return 2;
        }
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty()) continue;
            std::istringstream ss(line);
            std::string pid, un, ud, vn, vd, mode("D");
            ss >> pid >> un >> ud >> vn >> vd;
            if (!(ss >> mode)) mode = "D";
            Point p;
            p.pid = pid;
            p.u = cl_I(un.c_str()) / cl_I(ud.c_str());
            p.v = cl_I(vn.c_str()) / cl_I(vd.c_str());
            p.split = (mode == "S");
            p.tsign = (mode == "T+") ? 1 : (mode == "T-") ? -1 : 0;
            pts.push_back(p);
        }
    }
    std::vector<std::vector<int> > wu = read_words(dir + "/words_u.txt");
    std::vector<std::vector<int> > wv = read_words(dir + "/words_v.txt");
    if (uhi > (long)wu.size()) uhi = (long)wu.size();
    if (vhi > (long)wv.size()) vhi = (long)wv.size();

    for (size_t pi = 0; pi < pts.size(); pi++) {
        if (pidx >= 0 && (long)pi != pidx) continue;
        const Point& pt = pts[pi];
        std::vector<cl_N> Lv(3);
        Lv[0] = 0;
        Lv[1] = 1;
        Lv[2] = -1;
        std::vector<cl_N> Lu(4);
        Lu[0] = 0;
        Lu[1] = -1;
        Lu[2] = 1 / pt.v;      // 1/v
        Lu[3] = -(1 / pt.v);   // -1/v
        std::cout << "P " << pt.pid << "\n";
        // v 侧：宗量 |v|<1，直接式
        eval_side(wv, Lv, pt.v, "V", vlo, vhi, D);
        if (!pt.split && pt.tsign == 0) {
            // u 侧直接式（|u|<min|非零字母|）
            eval_side(wu, Lu, pt.u, "U", ulo, uhi, D);
        } else if (pt.split) {
            // S 模式 Chen 拆分：U1＝G(w;3/5) 全词表（原字母，收敛快，供后缀段）
            cl_N m0 = cl_I(3) / cl_I(5);
            eval_side(wu, Lu, m0, "U1", ulo, uhi, D);
            // U2＝β 移位（宗量 1、字母 (a−3/5)/(u−3/5)，供前缀段，须全 |β|>1）
            cl_N du = pt.u - m0;
            std::vector<cl_N> Lb(4);
            for (int t = 0; t < 4; t++) Lb[t] = (Lu[t] - m0) / du;
            for (int t = 0; t < 4; t++) {
                double ab = double_approx(abs(Lb[t]));
                if (ab <= 1.0) {
                    std::cerr << "警告: beta(token " << t << ")=" << ab
                              << " <=1, pid=" << pt.pid << "\n";
                }
            }
            eval_side(wu, Lb, cl_I(1), "U2", ulo, uhi, D);
        } else {
            // T± 模式：u 跨越字母 −1（如 σP3/σP4 的 u<−1 钳缩几何），单段拆分
            //   被垂直平分线论证排除，改走多段链：
            //   0 → z_start(−17/20±7i/20) → u±2i/5 → 折半链 → u。
            //   入口帧 β 判据（z_start 到各字母距离 vs 帧长）与链帧（纯垂降，
            //   帧长 h/2 < sqrt((gap/2)²+h²)≥h）逐点全过；尾帧高 h≤gap，
            //   δ=1−h/sqrt((gap/2)²+h²)≥0.106 为 O(1)。全程同一半平面，
            //   tsign 给出字母 −1/−1/v 的 ±i0 分支。
            cl_N sgn_i = complex(cl_I(0), cl_I(pt.tsign));
            cl_N zstart = complex(cl_I(-17) / cl_I(20),
                                  cl_I(pt.tsign * 7) / cl_I(20));
            // 钳缩字母对间距：取 ±1/v 中离 −1 更近者（v>0 时＝|−1/v−(−1)|
            // ＝2t/(1−2t) 随 t→0 归零；v<0 时夹 u 的是 1/v，须取 min 才能
            // 正确触发折半链，否则尾帧 h=2/5 而 |−1−u|≈t，δ≈t²/2 爆慢）
            double g2 = double_approx(abs(Lu[2] - Lu[1]));
            double g3 = double_approx(abs(Lu[3] - Lu[1]));
            double gapd = (g2 < g3) ? g2 : g3;
            std::vector<cl_RA> hs;   // 链高度（自顶向下，全部 > gap）
            cl_RA h = cl_I(2) / cl_I(5);
            while (double_approx(h) > gapd) {
                hs.push_back(h);
                h = h / cl_I(2);
            }
            std::vector<cl_N> nodes; // 路径节点：z_start, z(2/5), …, z(h≤gap), u
            nodes.push_back(zstart);
            for (size_t k = 0; k < hs.size(); k++)
                nodes.push_back(pt.u + sgn_i * hs[k]);
            nodes.push_back(pt.u + sgn_i * h);
            nodes.push_back(pt.u);
            // U1：z_start 直接表（|z_start|=0.919<1 收敛；尾零词缺口 Python DP 补）
            eval_side(wu, Lu, zstart, "U1", ulo, uhi, D);
            // F00..Fnn：逐段 β 帧（宗量 1，字母 (a−P)/(Q−P)，须全 |β|>1）
            for (size_t fi = 0; fi + 1 < nodes.size(); fi++) {
                const cl_N Pn = nodes[fi];
                const cl_N Qn = nodes[fi + 1];
                std::vector<cl_N> Lb(4);
                for (int t = 0; t < 4; t++)
                    Lb[t] = (Lu[t] - Pn) / (Qn - Pn);
                for (int t = 0; t < 4; t++) {
                    double ab = double_approx(abs(Lb[t]));
                    if (ab <= 1.0) {
                        std::cerr << "警告: T帧" << fi << " beta(token " << t
                                  << ")=" << ab << " <=1, pid=" << pt.pid
                                  << "\n";
                    }
                }
                char tag[8];
                std::snprintf(tag, sizeof(tag), "F%02d", (int)fi);
                eval_side(wu, Lb, cl_I(1), tag, ulo, uhi, D);
            }
        }
        std::cout.flush();
    }
    return 0;
}
