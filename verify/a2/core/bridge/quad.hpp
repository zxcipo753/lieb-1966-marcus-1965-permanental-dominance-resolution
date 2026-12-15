#pragma once
#include "numeric.hpp"
namespace bridge {
struct Pt{double v,w;};
struct Grid{
 vector<Pt> pts;
 double factor;
 Grid(double width,int n){
   // 5-point Gauss-Legendre on each translated unit interval, scaled by width.
   auto l=rt(Box(10)/7),s=rt(70);
   auto a=rt(5+2*l)/3,b=rt(5-2*l)/3;
   auto u=(322-13*s)/1800,v=(322+13*s)/1800;
   Box x[5]={(1-a)*.5,(1-b)*.5,.5,(1+b)*.5,(1+a)*.5};
   Box w[5]={u,v,Box(64)/225,v,u};
   Box f=0.;
   for(int j=0;j<n;j++){
      // Fourth, sixth, eighth etc are unnecessary. Use degree nine exactness.
      Box l=Box(width)*j;
      for(int k=0;k<5;k++){
         Box y=l+width*x[k],wt=width*w[k]*ex(-y);
         ensure(y.l>0.&&wt.l>0.&&y.h<27.,"quadrature node");
         pts.push_back({y.l,wt.l});
      }
      f=f+ex(-l);
   }
   Box a0=width;
   for(int k=0;k<10;k++)a0=a0*width;
   factor=(f*a0/(11*252*252)).h;
 }
};
inline const Grid& grid(int mode){
 static const Grid a(2.,12),b(1.,23),c(.5,44),d(.25,84);
 return mode<=0?a:mode==1?b:mode==2?c:d;
}
using Coefs=array<double,4>;
struct Tangent{double value;Coefs v;};
// The four inputs are nonnegative coefficients in
// 1 + a E + b F + e E^2 + f F^2, before phase averaging.
inline Tangent tangent(const Grid& t,Coefs c){
 double g=0.,pa=0.,pb=0.,pu=0.,pv=0.;
 for(double q:c)ensure(q>=0.&&q<=16.,"internal quadrature point");
 for(auto i:t.pts){
   const double X=i.v,A=c[0]*X,U=c[2]*X*X;
   double z=0.,a=0.,b=0.,u=0.,v=0.;
   for(auto j:t.pts){
     const double Y=j.v,B=c[1]*Y,V=c[3]*Y*Y;
     const double K=1.+A+B,W=U+V,H=U-V;
     const double D=sqrt(K*K+2*K*W+H*H),M=.5*(K+W+D);
     const double f=j.w/D;
     z+=j.w*logarithm(M);
     a+=f*A;b+=f*B;u+=.5*f*((D-K)+H);v+=.5*f*((D-K)-H);
   }
   g+=i.w*z;pa+=i.w*a;pb+=i.w*b;pu+=i.w*u;pv+=i.w*v;
 }
 return {g,{pa,pb,pu,pv}};
}
inline Box quaderr(double dx,double dy,int mode){
 // dx = a + sqrt(e), dy = b + sqrt(f), after normalizing the constant.
 auto per=[](Box x){
   Box s=Box(1.)/5;
   int f=1;
   for(int k=9;k>=1;k--){
     f*=10-k;
     s=s*x+Box(2)/(k*f);
   }
   return s*x+Box(16)/3628800;
 };
 return (per(dx)+per(dy))*grid(mode).factor*(1.+1.e-5);
}
#ifndef QUICK
// A second, fully directed implementation. Check the enclosure used by
// the optimized rule on every successful leaf, even on omitted axes.
inline void enclose_tangent(const Grid& grid0,Coefs c,const Tangent& t,double pad){
 using Vec=array<Box,5>;
 Vec res{};
 for(auto i:grid0.pts){
   auto A=nn(Box(c[0])*i.v),U=nn(Box(c[2])*sq(Box(i.v)));
   Vec row{};
   for(auto j:grid0.pts){
     auto B=nn(Box(c[1])*j.v),V=nn(Box(c[3])*sq(Box(j.v)));
     auto K=1.+A+B,W=U+V,H=U-V;
     auto D=rt(sq(K)+2.*K*W+sq(H)),M=(K+W+D)*.5;
     auto weight=Box(j.w)/D;
     row[0]=row[0]+ln(M)*j.w;
     row[1]=row[1]+weight*A;
     row[2]=row[2]+weight*B;
     row[3]=row[3]+weight*((D-K+H)*.5);
     row[4]=row[4]+weight*((D-K-H)*.5);
   }
   for(int k=0;k<5;k++)res[k]=res[k]+i.w*row[k];
 }
 for(int k=0;k<5;k++){
   Box err=res[k]-(k?t.v[k-1]:t.value);
   ensure(err.l>=-pad&&err.h<=pad,"tangent not enclosed");
 }
}
#endif
}
