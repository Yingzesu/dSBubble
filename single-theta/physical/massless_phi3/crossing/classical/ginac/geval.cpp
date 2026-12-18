// reads lines: n a1 ... an y (rationals p/q), prints Re Im of G(a1..an;y) to 40 digits
#include <ginac/ginac.h>
#include <iostream>
#include <sstream>
using namespace GiNaC;
int main(){ Digits=45; std::string line; parser rd;
 while(std::getline(std::cin,line)){ std::istringstream is(line); int n; is>>n; lst a; std::string s;
  for(int i=0;i<n;i++){is>>s; a.append(rd(s));} is>>s; ex y=rd(s);
  ex val = (n==0)? ex(1) : G(a,y).evalf();
  std::cout.precision(40); std::cout<<ex_to<numeric>(val.real_part())<<" "<<ex_to<numeric>(val.imag_part())<<"\n"; }
}
