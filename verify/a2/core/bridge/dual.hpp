#pragma once
#include "numeric.hpp"
namespace bridge {
// A sentinel upper endpoint means that the coordinate is unbounded.
constexpr double huge=1.e70;
inline Box positive_ratio(Box a, Box b){
 ensure(b.h>0.&&b.h<huge&&a.h>=0.,"ratio");
 return {positive(down(a.l/b.h)),b.l<=1.e-50||a.h>=huge?huge:min(huge,up(a.h/b.l))};
}
struct Duel{
 Box b[4];
 double k[4],ti,tj,fi,fj,D;
 struct Shot{double l=0.,n=0.,value=0.;};
 // Certified upper support on a single interval.
 double parabola(int i,double l,double n)const{
   double c=positive(down(k[i]+4.*n));
   double x=b[i].l,y=b[i].h;
   if(c>0.&&l<=down(2.*c*x))return positive(up(x*up(l-down(c*x))));
   if(y<huge&&l>=up(2.*c*y))return positive(up(y*up(l-down(c*y))));
   if(c<=1.e-60)return huge;
   return up(up(l*l)/(4.*c));
 }
 // Optimize crossed entries independently up to r, with full diagonal
 // capacity 1-r. The only knots are 0,t_i,t_j,1.
 double bound(double l,double n)const{
   if((D>=huge&&n!=0.)||!(l>0.&&l<1.e10&&n>=0.&&n<1.e10&&ti>=0.&&ti<1.&&tj>=0.&&tj<1.))return -1.e60;
   double a=parabola(1,l,n),b0=parabola(2,l,n);
   double d=up(parabola(0,l,n)+parabola(3,l,n));
   if(max({a,b0,d})>=1.e50)return -1.e60;
   auto cross=[](double y,double t,double f,double r){
      if(r<=t)return up(y*r);
      double v=positive(up(y-down(f/up(1.-t))));
      return up(up(t*y)+up(up(r-t)*v));
   };
   double cost=d;
   for(double r:{ti,tj,1.}){
     double u=cross(a,ti,fj,r),v=cross(b0,tj,fi,r);
     cost=max(cost,up(up(u+v)+up(up(1.-r)*d)));
   }
   return down(down(l-up(n*D))-cost);
 }
 // Untrusted search. The returned prices are re-evaluated by bound.
 struct Pair{double f,x,m;};
 static Pair scale(Pair p,double a){return {p.f*a,p.x*a,p.m*a};}
 static Pair add(Pair a,Pair b){return {a.f+b.f,a.x+b.x,a.m+b.m};}
 Pair view(double l,double n)const{
   Pair v[4];
   for(int i=0;i<4;i++){
     double c=k[i]+4.*n;
     double x=min(b[i].h,max(b[i].l,c>0.?l/(2.*c):huge));
     x=min(1.e12,x);
     double p=x*(l-c*x);
     v[i]=p>0.?Pair{p,x,4.*x*x}:Pair{0.,0.,0.};
   }
   auto cross=[](Pair a,double t,double p,double r){
      Pair q=scale(a,min(r,t));
      if(r>t){
        a.f-=p/(1-t);if(a.f>0.)q=add(q,scale(a,r-t));
      }
      return q;
   };
   auto d=add(v[0],v[3]),e=d;
   for(double r:{ti,tj,1.}){
      auto w=add(scale(d,1.-r),add(cross(v[1],ti,fj,r),cross(v[2],tj,fi,r)));
      if(w.f>e.f)e=w;
   }
   return {l-n*D-e.f,1.-e.x,e.m-D};
 }
 // Search by supporting lines in lambda for fixed nu. Each view yields
 // a supporting plane, valid as an upper heuristic even at a kink.
 Shot propose(double target,int loops=7)const{
   Shot best;
   auto solve=[&](double n){
      double L=0.,U=0.,X=L;
      Pair a{-n*D,1.,-D},d{};
      double v=-n*D,g=-D;
      double l=max(.07,1.45*target+3.*n*D);
      for(int it=0;it<loops+1;it++){
        Pair w=view(l,n);
        if(w.f>v){v=w.f;X=l;g=w.m;}
        if(w.f>target)break;
        if(w.x>=0.){
          L=l;a=w;
          if(w.x<.000001)break;
        }else{U=l;d=w;}
        if(U<=0.)l*=2.2;
        else{
          double f=((d.f-a.f)+a.x*L-d.x*U)/(a.x-d.x);
          l=max(L+.035*(U-L),min(U-.035*(U-L),f));
          if(U-L<1.e-5*(1.+U))break;
          if(L>0.){
             double t=a.x/(a.x-d.x);g=(1.-t)*a.m+t*d.m;
          }
        }
      }
      if(v>best.value)best={X,n,v};
      return Pair{v,g,0.};
   };
   Pair a=solve(0.);
   if(best.value>target||D>1.e8||D<=0.)return best;
   if(a.x<=0.&&best.value>.01)return best;
   double L=0.,U=0.,n=.25/max(1.,D);Pair d;
   for(int i=0;i<loops+1;i++){
      auto f=solve(n);
      if(best.value>target)break;
      if(f.x>0.){a=f;L=n;}else{U=n;d=f;}
      if(U==0.){
         n*=5.;continue;
      }
      double w=U-L;
      if(w<.00001)break;
      double t=((d.f-a.f)+a.x*L-d.x*U)/(a.x-d.x);
      n=min(U-.1*w,max(L+.1*w,t));
      if(L==0.&&i%2)n=U*.23;
   }
   return best;
 }
};
}
