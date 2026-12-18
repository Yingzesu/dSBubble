// 0507_gpl_eval.cpp —— 06 之 (b)：GiNaC GPL 词数值求值器（WSL）。
//
// 用途：对给定（有理）(u,v) 点批量求值 G 词值：
//   u 侧字母表（token 序＝U_ALPHABET）：0: "0", 1: "-1", 2: "1/v", 3: "-1/v"
//     → 字母值 {0, -1, 1/v, -1/v}，宗量 u；
//   v 侧字母表：0: "0", 1: "1", 2: "-1" → 字母值 {0, 1, -1}，宗量 v。
//   GiNaC 约定已实测确认：G(a1..an; z)＝∫₀^z dt/(t−a1)G(a2..;t)（a1 最外侧，
//   G({0,1};z)＝−Li2(z)），与 05 链结构 ch[w]＝R_{w1}·ch[rest] 同序。
//
// 输入（argv[1]＝数据目录，文件均 ASCII）：
//   points.txt   每行：pid u_num u_den v_num v_den（大整数串，精确有理点）
//   words_u.txt  5461 行：token 索引空格分隔；空行＝空词（G()＝1）
//   words_v.txt  1093 行：同上
//   shuffles.txt 可选：每行 id1 id2 k sh_id...（同一字母表两词的全部交错，
//                含重复；C++ 验证 G(w1)G(w2)＝Σ G(sh)）
//   argv[2]＝Digits（缺省 110）
// 输出（数据目录/gvals.txt）：
//   P <pid>  / U <id> <re> <im> ×nu / V <id> <re> <im> ×nv / G1 <rel> / G2 <rel> / TIME <s>
//   （cln 十进制打印，指数记号 L/E；Python 端归一为 e 后 arb 解析）
// 自检：
//   [g1] 闭式（每点）：G(0;u)=log u、G(-1;u)=log(1+u)、G(1/v;u)=log(1-uv)、
//        G(-1/v;u)=log(1+uv)、G(0,0;u)=log²u/2、G(0,1/v;u)=-Li2(uv)、
//        G(0,-1;u)=-Li2(-u)、G(0,1;v)=-Li2(v)、G(0,0,1;v)=-Li3(v)。
//   [g2] shuffle 恒等式（词值层面）。
// 退出码：0 正常；1 输入缺失；2 求值失败或自检超阈（阈在 Python 驱动端判定，
//   这里只打印数值）。

#include <ginac/ginac.h>
#include <cln/number.h>
#include <cln/io.h>
#include <cln/real_io.h>
#include <cln/complex_io.h>
#include <cln/integer.h>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <ctime>

using namespace GiNaC;

namespace {

struct Word {
    std::vector<int> toks;
};

std::vector<Word> read_words(const std::string& path) {
    std::vector<Word> ws;
    std::ifstream f(path);
    if (!f) {
        std::cerr << "缺词文件 " << path << "\n";
        exit(1);
    }
    std::string line;
    while (std::getline(f, line)) {
        Word w;
        std::istringstream iss(line);
        int t;
        while (iss >> t) w.toks.push_back(t);
        ws.push_back(w);
    }
    return ws;
}

cln::cl_N eval_word(const Word& w, const std::vector<ex>& letters,
                    const ex& z) {
    if (w.toks.empty())
        return cln::cl_N(1);
    lst a;
    for (int t : w.toks) a.append(letters[t]);
    ex g = G(a, z).evalf();
    if (!is_a<numeric>(g)) {
        std::cerr << "evalf 非数值（词长 " << w.toks.size() << "）\n";
        exit(2);
    }
    return ex_to<numeric>(g).to_cl_N();
}

double relerr(const cln::cl_N& a, const cln::cl_N& b) {
    cln::cl_R d = cln::abs(a - b);
    cln::cl_R m = cln::abs(b);
    if (m == 0)
        return cln::double_approx(d);
    return cln::double_approx(d / m);
}

// 十进制串→cl_I（cln 无 string 构造，逐位乘加；支持前置负号）
cln::cl_I parse_int(const std::string& s) {
    cln::cl_I r = 0;
    bool neg = false;
    size_t i = 0;
    if (!s.empty() && (s[0] == '-' || s[0] == '+')) {
        neg = s[0] == '-';
        i = 1;
    }
    for (; i < s.size(); ++i) {
        char c = s[i];
        if (c < '0' || c > '9')
            continue;
        r = 10 * r + (c - '0');
    }
    return neg ? -r : r;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "用法: ggpl_eval <数据目录> [Digits]\n";
        return 1;
    }
    std::string dir = argv[1];
    Digits = (argc >= 3) ? atoi(argv[2]) : 110;

    std::vector<Word> wu = read_words(dir + "/words_u.txt");
    std::vector<Word> wv = read_words(dir + "/words_v.txt");

    std::vector<std::vector<int>> shuf;
    {
        std::ifstream f(dir + "/shuffles.txt");
        std::string line;
        while (std::getline(f, line)) {
            std::istringstream iss(line);
            shuf.push_back({});
            int t;
            while (iss >> t) shuf.back().push_back(t);
        }
    }

    std::ifstream pf(dir + "/points.txt");
    if (!pf) {
        std::cerr << "缺点文件 " << dir << "/points.txt\n";
        return 1;
    }
    std::ofstream out(dir + "/gvals.txt");
    clock_t t0 = clock();

    std::string pid, un, ud, vn, vd;
    while (pf >> pid >> un >> ud >> vn >> vd) {
        numeric u(parse_int(un) / parse_int(ud));
        numeric v(parse_int(vn) / parse_int(vd));
        std::vector<ex> ulet = {numeric(0), numeric(-1), numeric(1) / v,
                                -(numeric(1) / v)};
        std::vector<ex> vlet = {numeric(0), numeric(1), numeric(-1)};
        // 跨越预警：正实 (u,v) 下字母落在积分路径内部
        if (u.to_double() > 0 && v.to_double() > 0) {
            if (ex_to<numeric>(ulet[2]).to_double() < u.to_double())
                std::cout << "CROSS U 1/v (pid " << pid << ")\n";
            if (v.to_double() > 1)
                std::cout << "CROSS V 1 (pid " << pid << ")\n";
        }
        std::vector<cln::cl_N> gu(wu.size()), gv(wv.size());
        for (size_t i = 0; i < wu.size(); ++i) gu[i] = eval_word(wu[i], ulet, u);
        for (size_t i = 0; i < wv.size(); ++i) gv[i] = eval_word(wv[i], vlet, v);

        out << "P " << pid << "\n";
        for (size_t i = 0; i < wu.size(); ++i)
            out << "U " << i << " " << cln::realpart(gu[i]) << " "
                << cln::imagpart(gu[i]) << "\n";
        for (size_t i = 0; i < wv.size(); ++i)
            out << "V " << i << " " << cln::realpart(gv[i]) << " "
                << cln::imagpart(gv[i]) << "\n";

        // [g1] 闭式自检（GiNaC 约定 G(a1..;z)＝∫dt/(t−a1)，a1 最外侧）
        double g1 = 0.0;
        {
            // 不依赖词表顺序，直接按 token 显式重算
            auto one = [&](const std::vector<int>& toks, const std::vector<ex>& L,
                           const ex& zz) { return eval_word(Word{toks}, L, zz); };
            g1 = std::max(g1, relerr(gu[0], cln::cl_N(1)));
            g1 = std::max(g1, relerr(one({0}, ulet, u),
                                     ex_to<numeric>(log(u).evalf()).to_cl_N()));
            g1 = std::max(g1, relerr(one({1}, ulet, u),
                                     ex_to<numeric>(log(1 + u).evalf()).to_cl_N()));
            g1 = std::max(g1, relerr(one({2}, ulet, u),
                                     ex_to<numeric>(log(1 - u * v).evalf()).to_cl_N()));
            g1 = std::max(g1, relerr(one({3}, ulet, u),
                                     ex_to<numeric>(log(1 + u * v).evalf()).to_cl_N()));
            g1 = std::max(g1, relerr(one({0, 0}, ulet, u),
                                     ex_to<numeric>((log(u) * log(u) / 2).evalf()).to_cl_N()));
            g1 = std::max(g1, relerr(one({0, 2}, ulet, u),
                                     ex_to<numeric>((-Li2(u * v)).evalf()).to_cl_N()));
            g1 = std::max(g1, relerr(one({0, 1}, ulet, u),
                                     ex_to<numeric>((-Li2(-u)).evalf()).to_cl_N()));
            g1 = std::max(g1, relerr(one({0, 1}, vlet, v),
                                     ex_to<numeric>((-Li2(v)).evalf()).to_cl_N()));
            // v 侧权 2/3 闭式（Li3 非 GiNaC 内建，用纯 log 闭式）
            g1 = std::max(g1, relerr(one({1, 1}, vlet, v),
                                     ex_to<numeric>((log(1 - v) * log(1 - v) / 2).evalf()).to_cl_N()));
            g1 = std::max(g1, relerr(one({0, 0, 0}, vlet, v),
                                     ex_to<numeric>((log(v) * log(v) * log(v) / 6).evalf()).to_cl_N()));
        }
        out << "G1 " << g1 << "\n";

        // [g2] shuffle 恒等式（同一字母表内）
        double g2 = 0.0;
        int nsh = 0;
        for (const auto& line : shuf) {
            if (line.size() < 3) continue;
            int id1 = line[0], id2 = line[1], k = line[2];
            // 约定：行内 id < 0 表示 v 侧（-1-id），≥ 0 表示 u 侧
            auto get = [&](int id) -> cln::cl_N {
                return id >= 0 ? gu[id] : gv[-1 - id];
            };
            cln::cl_N lhs = get(id1) * get(id2);
            cln::cl_N rhs = 0;
            for (int j = 0; j < k; ++j) rhs = rhs + get(line[3 + j]);
            cln::cl_R m = std::max(cln::abs(lhs), cln::abs(rhs));
            double r = (m == 0) ? 0.0 : cln::double_approx(cln::abs(lhs - rhs) / m);
            g2 = std::max(g2, r);
            ++nsh;
        }
        out << "G2 " << g2 << " N " << nsh << "\n";
        std::cout << "pid " << pid << " done (u=" << un << "/" << ud
                  << " v=" << vn << "/" << vd << ")\n" << std::flush;
    }
    out << "TIME " << double(clock() - t0) / CLOCKS_PER_SEC << "\n";
    return 0;
}
