// Test points for arithmetic.py. Print the exact binary inputs and bounds.
#include "../outward.hpp"
#include <cstdio>
#include <cmath>
int main() {
    using namespace outward;
    if (std::fegetround()!=FE_TONEAREST) return 1;
    auto L=[](double x) {
        std::printf("L %a %a %a %a %a\n",x,logdn(x),logup(x),rootdn(x),rootup(x));
    };
    auto E=[](double x) {
        std::printf("E %a %a %a\n",x,expdn(x),expup(x));
    };
    for(int k=-900;k<=900;++k)L(std::ldexp(1.,k));
    for(int i=0;i<=128;++i) {
        double a=1+i/128.;
        L(std::nextafter(a,0.));L(a);L(std::nextafter(a,3.));
    }
    for(int k=-600;k<=600;++k) E(k);
    for(int k=-865;k<=865;k+=17) {
        double a=(k+.5)*twolog;
        E(std::nextafter(a,-601.));E(a);E(std::nextafter(a,601.));
    }
    for(int k=1;k<=120;k++) {E(-std::ldexp(1.,-k));E(std::ldexp(1.,-k));}
}
