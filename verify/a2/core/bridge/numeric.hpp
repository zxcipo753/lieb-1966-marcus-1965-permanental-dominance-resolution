#pragma once
#include "../outward.hpp"
#include <cmath>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <limits>
#include <stdexcept>
#include <algorithm>
#include <cassert>
#include <tuple>

namespace bridge {
using namespace std;
using namespace outward;
inline void ensure(bool ok,const char* m){
 if(!ok)throw runtime_error(m);
}
struct Box{
 double l,h;
 Box(double a=0):l(a),h(a){}
 Box(double a,double b):l(a),h(b){}
 Box(Bound b):l(b.lower()),h(b.upper()){}
 double mid()const{return l+(h-l)*.5;}
 double gap()const{return h-l;}
 Box lower(double x)const{return {l,x};}
 Box upper(double x)const{return {x,h};}
 Box lo()const{return {l,mid()};}
 Box hi()const{return {mid(),h};}
};
inline Box rect(double a,double b){return {down(a),up(b)};}
inline Box operator+(Box a,Box b){return rect(a.l+b.l,a.h+b.h);}
inline Box operator-(Box a,Box b){return rect(a.l-b.h,a.h-b.l);}
inline Box operator-(Box a){return {-a.h,-a.l};}
inline Box operator*(Box a,Box b){
 if(a.l>=0&&b.l>=0)return rect(a.l*b.l,a.h*b.h);
 double l=a.l*b.l,h=a.h*b.h,s=a.l*b.h,t=a.h*b.l;
 return rect(min(min(l,h),min(s,t)),max(max(l,h),max(s,t)));
}
inline Box operator/(Box a,Box b){
 ensure(b.l>1.e-100,"denominator");
 return a*rect(1./b.h,1./b.l);
}
inline Box nn(Box a){return {positive(a.l),positive(a.h)};}
inline Box sq(Box a){return a.l>=0?nn(a*a):a.h<=0?nn((-a)*(-a)):Box(0.,up(max(a.l*a.l,a.h*a.h)));}
inline Box rt(Box a){ensure(a.h>=0,"root");return {rootdn(positive(a.l)),rootup(a.h)};}
inline Box ln(Box a){return {logdn(a.l),logup(a.h)};}
inline Box ex(Box a){return {expdn(a.l),expup(a.h)};}
inline Box xl(Box a){return a*ln(a);}
inline Box min2(Box a,Box b){return {min(a.l,b.l),min(a.h,b.h)};}
inline Box max2(Box a,Box b){return {max(a.l,b.l),max(a.h,b.h)};}
inline Box hull(Box a,Box b){return {min(a.l,b.l),max(a.h,b.h)};}
inline Box fraction(int a,int b=1000){return rect(double(a)/b,double(a)/b);}
inline array<double,2> ends(Box z){return {z.l,z.h};}
inline double guessv(double x){
 if(x<=0)return 1.;
 double s=x*x,v=1+sqrt(2.)*x+s;
 for(int i=0;i<7;i++){
   if(v<=1.)break;
   v+=(s+1.-v+log(v))*v/(v-1.);
 }
 return max(1.,v);
}
// Inverse of v-1-log v, with argument x^2. No assumption on the initial guess.
inline double varlo(double x){
 if(x<=0.)return 1.;
 double v=guessv(x);
 double eps=1.e-13*(1.+v)*(1.+1./max(1.e-12,x));
 for(int i=0;i<48;i++){
   double a=max(1.,v-eps);
   if(a<=1.)return 1.;
   if(up(up(a-1.)-logdn(a))<=down(x*x))return a;
   eps*=2.;
 }
 return 1.;
}
inline double varhi(double x){
 if(x<=0.)return 1.;
 double v=guessv(x);
 double eps=1.e-13*(1.+v)*(1.+1./max(1.e-10,x));
 for(int i=0;i<48;i++){
   double a=v+eps;
   if(a>=1.&&down(down(a-1.)-logup(a))>=up(x*x))return a;
   eps*=2.;
 }
 throw runtime_error("varhi");
}
inline Box var(Box x){return {varlo(x.l),varhi(x.h)};}
// lower slope d log v / d log x. As a function of v this is increasing.
inline double elasticity(double v){
 if(v<=1.)return 0.;
 return positive((2*(1-ln(Box(v))/(Box(v)-1.))).l);
}
inline Box slopelog(Box x,Box v){
 if(x.h<=0.)return Box(0.);
 if(x.l<=0.||v.l<=1.0000001)return {0.,min(2.,up(2.*x.h))};
 return min2(Box(2.),nn(2*sq(x)/(v-1.)));
}
inline double gammaUpper(double x){
 if(x<=0.)return 0.;
 ensure(x<1.,"conflict");
 if(x<1.e-5)return up(x/down(4*down(1.-x)));
 return ((1.+xl(1.-Box(x))/x)*.5).h;
}
}
