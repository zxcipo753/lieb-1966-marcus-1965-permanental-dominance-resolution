#pragma once
#include "profiles.hpp"
#include "quad.hpp"
namespace bridge {
inline double fz(double x){return max(0.,x);}
inline Box fz(Box x){return nn(x);}
inline double clipmin(double a,double b){return min(a,b);}
inline Box clipmin(Box a,Box b){return min2(a,b);}
inline double bzero(double z){return z<=.24?2.:.48/z;}
inline Box bzero(Box z){
 auto f=[](double t)->Box{return t<.23999?Box(2.):min2(Box(2),fraction(480)/t);};
 return {f(z.h).l,f(z.l).h};
}
inline double constR(double,int i){return i/1000.;}
inline Box constR(Box,int i){return fraction(i);}
template<class T>struct Basis{
 T F,d,V,g,g0,p2,z;
 Basis(T w,double c,double boost){
   z=w;p2=1.-z;g0=bzero(z);g=g0+boost;
   T k=c==0?T(0):T(boost)*boost/(T(8.)*c);
   T delta=(1.+T(4.)*c)*k+boost*.5+T(c)/(2.+T(8.)*c);
   F=1.-delta*z;d=constR(z,950)*(F-g*z);
   V=2.*(1.-T(c))*p2-k*z;
 }
};
template<class T>struct Rates{
 T a,b,e,L,H;
 T val[5];
 Rates(const Basis<T>&u,T aa,T bb,T ee){
   a=aa;b=bb;e=ee;L=1.-e;
   auto F=u.F,d=u.d,V=u.V,g=u.g,g0=u.g0,p2=u.p2,z=u.z;
   T a1=L*d,b1=L*g;H=L*F-a-b*z;
   T r=constR(z,420),s=constR(z,620),ell=constR(z,785);
   val[0]=F*((a1-a)+r*L*(V-d))/p2;
   val[3]=F*((b1-b)+s*L*(2.-g0));
   auto eval=[&](T C,T h,T k,T t){
     T m=C*(h+2.*ell*t*p2)+ell*h*k*z+t*(h*.5+p2*k*z);
     T n=C*(k+2.*ell*t)+ell*h*k+t*(k*.5+h);
     return array<T,2>{m/p2,n};
   };
   auto f0=eval(H,a,b,e);
   auto f1=eval(L*F-a-b1*z,a,b1,e);
   auto f2=eval(L*(F-d-g*z),a1,b1,e);
   auto m1=eval(L*F-a-.5*(b+b1)*z,a,.5*(b+b1),e);
   auto m2=eval(L*F-.5*(a+a1)-b1*z,.5*(a+a1),b1,e);
   auto m3=eval(.5*L*(F-d-g*z),.5*a1,.5*b1,(1.+e)*.5);
   T l1=(f0[1]+4.*m1[1]+f1[1])/6.;
   T l2=(f1[1]+4.*m2[1]+f2[1])/6.;
   T l3=(f2[1]+4.*m3[1])/6.;
   T h2=(f1[0]+4.*m2[0]+f2[0])/6.;
   T h3=(f2[0]+4.*m3[0])/6.;
   val[1]=clipmin(l2,l3/r);
   val[2]=clipmin(h2,h3/r);
   val[4]=clipmin(l1,l3/s);
 }
};
struct Pilot{double c=0,boost=0,a=0,b=0,e=0;};
struct Need{
 const Profile& site;
 bool high;
 Box u,u2,xi;
 struct Line{Box cut,t;};
 Line lines[10];int n=0;
 Need(const Profile& P,bool h):site(P),high(h){
   xi=P.xi;u2=P.z/(high?fraction(545):Box(1.));u=rt(u2);
   if(!high)lines[n++]={P.c-u2,Box(1)};
   else{
     ensure((fraction(540)-ln(1.-fraction(545))).h<fraction(1330).l,"path charge");
     int p[]={400,600,650,700,770,1000};
     int b[]={1420,1390,1365,1350,1330};
     for(int i=0;i<5;i++)for(int h=0;h<2;h++){
        Box a=fraction(p[i+h]),t=nn(1.-a);
        lines[n++]={t*P.c-u2-a*(1.+ln(u2/a)-fraction(b[i])-P.eta),t};
     }
   }
 }
 double gamma(double m)const{return gammaUpper((4*xi*m*(high?fraction(600):Box(1.))).h);}
 // The right side for J/m, using a single upper bound on the conflict charge.
 double target(Box m,Box sig,double lwr,double gam)const{
   double w=0.;
   for(int j=0;j<n;j++){
     Box a=2*u*sig+lines[j].cut,tx=xi*lines[j].t;
     w=max({w,a.h,((a+tx*(Box(lwr)+gam))/(1.-2*m*tx)).h});
   }
   return w;
 }
};
// Floating trial quadrature is used only to propose a starting symbol.
// All proposals are independently checked with intervals.
inline double fast_log(double K,double a,double b,double u,double v){
 static const Pt t[]={
 {0.17027963230510099,0.3691885893416374},{0.90370177679937991,0.41878678081434312},
 {2.2510866298661307,0.17579498663717177},{4.2667001702876588,0.0333434922612156},
 {7.0459054023934655,0.0027945362352256686},{10.758516010180996,9.0765087733582039e-05},
 {15.740678641278004,8.4857467162725557e-07},{22.863131736889265,1.0480011748715083e-09}};
 double g=0.;
 for(auto i:t){
   double sum=0.,L=K+a*i.v,U=u*i.v*i.v;
   for(auto j:t){
     double A=L+b*j.v,V=v*j.v*j.v;
     double x=A+U+V;
     sum+=j.w*logarithm(.5*(x+sqrt(max(0.,x*x-4.*U*V))));
   }
   g+=i.w*sum;
 }
 return g;
}
struct Proposal{
 const Need &N;
 double m,Q,z,x,y,gam,vx,vy,ss,base=0.,xi;
 array<double,10> cuts,tx;
 double best=-1.e60;
 Pilot p;
 int reason=-1;
 Proposal(const Need &n,double a,double b,double s,double h):N(n),m(a),Q(b),z(m*b*b){
   x=(1.-h)*s*sqrt(m/(1.-z));y=s*h/Q;
   gam=N.gamma(m);vx=guessv(x);vy=guessv(y);
   ss=2*N.u.mid()*s;xi=N.xi.mid();
   for(int i=0;i<N.n;i++){
     cuts[i]=ss+N.lines[i].cut.mid();tx[i]=N.lines[i].t.mid()*xi;
     base=max(base,cuts[i]);
   }
 }
 double test(const Basis<double>& w,double c,double A,double a,double b,double e,bool affine=false){
   e=affine?0.:min(.65,max(0.,e));
   double L=1.-e;
   a=min(.998*L*w.d,max(.0,a));b=min((1.-2.e-8)*L*w.g,max(0.,b));
   if(a<0.||b<0.||w.V<w.d||w.d<=0.||L*w.F-a-b*z<=.012)return -1.e60;
   Rates<double> R(w,a,b,e);
   double ratio=1.e-30;int r=-1;
   for(int k=0;k<5;k++)if(N.site.rate[k]>0.){
     if(R.val[k]<=0.)return -1.e60;
     double u=N.site.rate[k]/R.val[k];if(u>ratio){ratio=u;r=k;}
   }
   double lwr=logarithm(ratio)+gam;
   double J=fast_log(R.H,min(2.5*R.H,a*vx),min(2.5*R.H,b*z*vy),min(9.*R.H,.5*e*(1.-z)*vx*vx),min(9.*R.H,.5*e*z*vy*vy));
   double F=base;
   for(int i=0;i<N.n;i++)F=max(F,(cuts[i]+tx[i]*lwr)/(1.-2*m*tx[i]));
   double sc=J/m-F;
   if(sc>best){p=Pilot{c,A,a,b,e};best=sc;reason=F==base?-1:r;}
   return sc;
 }
 void start(double c,double A,bool deep,bool affine){
   Basis<double>w(z,c,A);
   double amax=max(.005,w.d);
   double bfac=min(.999999,max(.20,1.-.29*max(.0,Q-.82)));
   double b1=min(1.32*y/z,.245/z);
   auto trial=[&](double e,double fac,double coef){
     e=min(e,.61);
     double a=1.37*x/(1.+x*.39)-e*coef;
     test(w,c,A,min(.38,a),min(b1,w.g*(1.-e)*fac),e,affine);
   };
   trial(0.,bfac,1.);
   if(!affine){
     trial(1.5*x*x,bfac,1.7);trial(.78*x*x,bfac,1.66);trial(2.55*x*x,bfac,1.95);
     trial(1.7*x*x,1.,1.55);
   }
   for(double factor:{.5,.88,1.}){
     test(w,c,A,min(.34,1.35*x),w.g*factor,0.,affine);
   }
   if(deep){
     for(double e:{.0,.45*x*x,1.2*x*x,2.1*x*x,3.5*x*x}){
       if(e!=0.&&affine)continue;
       for(double factor:{.25,.5,.75,1.}){
         trial(e,factor,1.27);trial(e,factor,2.25);
       }
     }
   }
 }
 void refine(int steps,bool affine){
   double da=min(.095,1.2*sqrt(m)),db=min(1.25,.35*(2.+p.boost)),de=min(.077,2.3*m);
   for(int j=0;j<steps;j++){
     double gain=best;
     Basis<double>w(z,p.c,p.boost);
     for(int i=0;i< (affine?2:4);i++){
       Pilot s=p;
       for(double t:{-1.,1.}){
         double a=s.a,b=s.b,e=s.e;
         if(i==0)a+=t*da;
         if(i==1)b+=t*db;
         if(i==2)e+=t*de;
         if(i==3){e+=t*de;a-=t*1.7*de;}
         test(w,s.c,s.boost,a,b,e,affine);
       }
     }
     if(gain==best||j%2==1){da*=.48;db*=.48;de*=.48;}
   }
 }
 void solve(bool deep,bool affine=false){
   double c=N.site.trade*.001,A=N.site.boost*.001;
   start(c,A,false,affine);refine(3,affine);
   if(!deep)return;
   start(0.,0.,true,affine);
   if(Q<1.35){
     start(c,A,true,affine);
     for(double r:{.68,.88,1.13,1.38})start(min(.46,c*sqrt(r)+.01),A*r,false,affine);
     if(Q>.64)start(.05,.1,true,affine);
   }
   refine(7,affine);
 }
};
inline double ratecheck(Box z,Box a,Box b,Box e,double c,double boost,const Profile &P,Box *H){
 ensure(0.<=c&&c<1.&&boost>=0.&&(c>0.||boost==0.),"exchange");
 Basis<Box> w(z,c,boost);
 Rates<Box> R(w,a,b,e);
 *H=R.H;
 if(a.l<0.||b.l<0.||e.l<0.||e.h>=1.||(R.L*w.g).l<b.h||(R.L*w.d).l<a.h||w.V.l<w.d.h||w.d.l<=0.||R.H.l<=0.)return 1.e20;
 double ratio=1.e-60;
 for(int k=0;k<5;k++)if(P.R[k]){
    if(R.val[k].l<=0.)return 1.e20;
    ratio=max(ratio,up(P.rate[k]/R.val[k].l));
 }
 return logup(ratio);
}
}
