// 0507_gpl_smoke.cpp —— GiNaC G 函数约定冒烟（06 之 (b) 前置）。
//
// 目的：确认 GiNaC G(字母表, 宗量) 的字母序约定与闭式：
//   G({0}; z)   = log z                    （两约定同）
//   G({-1}; z)  = log(1+z)                 （两约定同）
//   G({0,0}; z) = log^2 z / 2              （两约定同）
//   G({0,1}; z) = -Li2(z)（a1 在外侧约定） 或 Li2(1-z) 组合（a1 在内侧）
// 输出与 GiNaC 自带 Li2 对照，决定词序是否需要反转。
#include <ginac/ginac.h>
#include <iostream>

using namespace GiNaC;
using namespace std;

int main() {
    Digits = 60;
    ex z = numeric(3) / 10;
    cout << "G({0}; 0.3)   = " << G(lst({0}), z).evalf() << "\n";
    cout << "log(0.3)      = " << log(z).evalf() << "\n";
    cout << "G({-1}; 0.3)  = " << G(lst({-1}), z).evalf() << "\n";
    cout << "log(1.3)      = " << log(1 + z).evalf() << "\n";
    cout << "G({0,0}; 0.3) = " << G(lst({0, 0}), z).evalf() << "\n";
    cout << "log^2/2       = " << (log(z) * log(z) / 2).evalf() << "\n";
    cout << "G({0,1}; 0.3) = " << G(lst({0, 1}), z).evalf() << "\n";
    cout << "-Li2(0.3)     = " << (-Li2(z)).evalf() << "\n";
    cout << "G({1,0}; 0.3) = " << G(lst({1, 0}), z).evalf() << "\n";
    // 任意字母（字母可取 1/v 型数值）
    ex a = numeric(1) / 7;
    cout << "G({1/7}; 0.3) = " << G(lst({a}), z).evalf() << "\n";
    cout << "log(1-0.3/(1/7))*(-1/7)... 手算: log((a-z)/a)*(-1) = "
         << (log((a - z) / a) * (-1)).evalf() << "\n";
    return 0;
}
