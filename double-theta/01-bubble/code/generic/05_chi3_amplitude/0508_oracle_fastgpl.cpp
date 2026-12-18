// 0508_oracle_fastgpl.cpp —— 06 之 (c)：FastGPL 独立 oracle 驱动（WSL）。
//
// 用途：对 stage 点的 u 侧全词表（含空词/尾零词）用第三方库 FastGPL
//   （Wang/Yang/Zhou, arXiv:2112.04122；源码 ref/ref-code/FastGPL，LGPL，
//   weight≤6，双精度）求值，作为 06c 手写求值器在 |u|>1（P2 拆分区、
//   σP3/σP4 跨字母区）的独立交叉验证——GiNaC 在该区间瘫痪（超时/拒值），
//   FastGPL 的 VW 迭代变换原生覆盖该几何。
// 分支：FastGPL 约定宗量 x≥0 实数、字母复型、字母 ±i0 用符号向量 s 指定
//   （GiNaC 同款）。u<0 时按 G(a;u)=G(λa;λu) 取 λ=−1 归一到正实宗量
//   （λ=−1 翻转字母 i0 符号语义）。驱动对 s 全 +1 / 全 −1 各跑一遍
//   （"U+"/"U-"）：未跨越字母的符号不影响取值，跨越字母（路径 [0,x] 穿过的
//   实字母）的符号给出 ±iπ 两支，故两表恰为两支分支值。
// 输出（stdout）：每点 "P pid" 起头，"U+|U- id re im"（%.17g）；个别词抛
//   FastGPL_error 打 "E id" 计数不中止；末行 "X errcount"。
// 输入（argv）：stagedir [pidx]（复用 06c stage 的 points.txt＋words_u.txt，
//   mode 列被忽略——归一/分支由本驱动自定；pidx 缺省全点）。
// 依赖：WSL /root/000_working_space/dSibpCDE/FastGPL/build/src/libFastGPL.a
//   （06c .py 的 _ensure_fastgpl 从 ref/ref-code/FastGPL 复制并 cmake 构建）。

#include <chrono>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "FastGPL.h"

namespace {

// 带重试的文件打开（AV/9p 瞬锁）
bool open_retry(std::ifstream& f, const std::string& path) {
    for (int i = 0; i < 6; i++) {
        f.open(path.c_str());
        if (f) return true;
        f.clear();
        std::this_thread::sleep_for(std::chrono::seconds(2));
    }
    return false;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "用法: prog stagedir [pidx]\n";
        return 2;
    }
    std::string dir = argv[1];
    long pidx = (argc >= 3) ? std::atol(argv[2]) : -1;

    // 读点表（pid un ud vn vd [mode]）
    std::vector<std::string> pids;
    std::vector<double> uu, vv;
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
            std::string pid, un, ud, vn, vd;
            ss >> pid >> un >> ud >> vn >> vd;
            pids.push_back(pid);
            uu.push_back(std::atof(un.c_str()) / std::atof(ud.c_str()));
            vv.push_back(std::atof(vn.c_str()) / std::atof(vd.c_str()));
        }
    }
    // 读 u 侧词表（token 0..3）
    std::vector<std::vector<int> > wu;
    {
        std::ifstream f;
        if (!open_retry(f, dir + "/words_u.txt")) {
            std::cerr << "cannot open " << dir << "/words_u.txt\n";
            return 2;
        }
        std::string line;
        while (std::getline(f, line)) {
            std::vector<int> w;
            std::istringstream ss(line);
            int t;
            while (ss >> t) w.push_back(t);
            wu.push_back(w);
        }
    }

    long err = 0;
    for (size_t pi = 0; pi < pids.size(); pi++) {
        if (pidx >= 0 && (long)pi != pidx) continue;
        const double u = uu[pi], v = vv[pi];
        // 归一：λ=−1（u<0）／+1（u≥0）；x=λu≥0，字母 a'=λa
        const double lam = (u < 0) ? -1.0 : 1.0;
        const double x = lam * u;
        std::vector<std::complex<double> > L(4);
        L[0] = 0.0;
        L[1] = -1.0 * lam;
        L[2] = (1.0 / v) * lam;
        L[3] = -(1.0 / v) * lam;
        std::printf("P %s\n", pids[pi].c_str());
        for (int sgn = 1; sgn >= -1; sgn -= 2) {
            const char tag = (sgn > 0) ? '+' : '-';
            for (size_t wi = 0; wi < wu.size(); wi++) {
                if (wu[wi].empty()) {
                    std::printf("U%c %zu 1 0\n", tag, wi);  // 空词＝1
                    continue;
                }
                std::vector<std::complex<double> > a;
                std::vector<int> s;
                for (size_t k = 0; k < wu[wi].size(); k++) {
                    a.push_back(L[wu[wi][k]]);
                    s.push_back(sgn);
                }
                try {
                    std::complex<double> val = FastGPL::G(a, s, x);
                    std::printf("U%c %zu %.17g %.17g\n", tag, wi, val.real(),
                                val.imag());
                } catch (const FastGPL::FastGPL_error& e) {
                    std::printf("E %zu\n", wi);
                    err++;
                }
            }
        }
        std::fflush(stdout);
    }
    std::printf("X %ld\n", err);
    return 0;
}
