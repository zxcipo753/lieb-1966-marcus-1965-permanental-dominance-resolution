#pragma once
#include "prices.hpp"
namespace hull {
double U(double w,double r,double y){
 // On g=w/r <=1 an upper bound is log(2r) (B2 is increasing).
 if(w<=r)return logup(up(2*r));
 double ratio=up(r/w);
 auto A=[&](int k){
  // A_k = (1+u) log(1+u)/(ku),  u=(r/w)^k
  double u=up(ratio*ratio);if(k==3)u=up(u*ratio);
  return min(up(up(1+u)/k),up(up(up(1+u)*logup(up(1+u)))/down(k*u)));
 };
 double d=min(1.,up(y/w));
 return up(logup(w)+up(up(d*A(2))+up(up(1-d)*A(3))));
}
struct Upper{double price,w,y,r,f;};
Upper endpoint(M m,M n,I a,I b,I j,double energy=3){
 double t=up(1-a.l),T=up(1-b.l);
 double R=rootup(up(t*T));
 double f=down(down(1-n.right())-up(up(1-j.l)*m.right()));
 double F=up(up(1-n.left())-down(down(1-j.h)*m.left()));
 double Y=up(f/rootdn(down(down(energy*n.left())*down(down(2.125*f)-up(1.125*up(1-m.left()))))));
 double V=up(up(j.h*F)/n.left());
 double l=rootup(up(up(1-j.l)*up(1-down(down(j.l*m.left())/n.right()))));
 double k=down(down(down(n.left()*T)+down(m.left()*t))/up(2*up(F*R)));
 need(f>.55&&k>0&&up(2*k*R)<1,"monotonicity");
 double y0=min(Y,rootup(V));
 double z=down(R-up(k*V));
 double z1=min(z,l);
 double C=min(y0,up(rootup(up(V+up(z1*z1)))-z1));
 double X=min(l,positive(up(up(R-down(down(k*C)*C))/down(1+down(2*k*C)))));
 return {U(up(C+X),R,y0),up(C+X),y0,R,f};
}
}
