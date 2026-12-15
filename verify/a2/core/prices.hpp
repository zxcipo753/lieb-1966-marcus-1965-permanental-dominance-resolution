#pragma once
#include "outward.hpp"
#include <vector>
#include <cstdio>
#include <algorithm>
#include <stdexcept>
namespace hull {
#include "cert/lower.inc"
using namespace outward;
using namespace std;
void need(bool a,const char* msg){if(!a)throw runtime_error(msg);}
Bound xl(Bound z){return z*natural(z);}
constexpr int grid=50000, stop=22*grid/100, start=36*grid/1000;
struct M {
 int l,h; // 0<=l<h<=stop
 double left()const{return l?down(l/double(grid)):0;}
 double right()const{return up(h/double(grid));}
};
struct I {double l=0,h=1;};
double Bmax(M m,I a){
 double v=up(1.5-down(6*a.l));
 return min(up(1.42),up(up(1.813)+up((v>=0?m.right():m.left())*v)));
}
double angle_price(double d,M m,I a){
 // Lower bound for (D-K)/r + log(1-U/m) on a whole row box.
 double b=Bmax(m,a);
 double lo=expdn(down(down(.54)-b));
 double hi=expup(up(up(.54)-b));
 auto endpoint=[&](double x){
    if(x==1)return d>b?1.e6:-1.e6;
    double t=down(1-x),T=up(1-x);
    double c=1.e6;
    if(x<=hi)c=down(down(down(d-up(up(.54)*x))/T)+logdn(t));
    if(x>=lo){
       double v=down(d-up(x*up(b+logup(x))));
       c=min(c,down(down(v/(v>=0?T:t))+logdn(down(1-hi))));
    }
    return c;
 };
 double v=min(endpoint(a.l),endpoint(a.h));
 double z=down(d-up(.54)),Z=up(d-down(.54));
 if(Z>=down(1-a.h)&&z<=up(1-a.l)&&z<=1) v=min(v,down(down(1+down(.54))+logdn(z)));
 return v;
}
}
