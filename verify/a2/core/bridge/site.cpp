#include "pilot.hpp"
#include <iomanip>
using namespace bridge;
namespace {
constexpr double emax=3.015625;
struct Cell{Box m,Q,s,h;};
constexpr double pad=1.e-9;
struct Corner{Box m,Q,z;};
struct AxisNode{Box x;double w;};
struct Partition{
 vector<AxisNode> d;
 Partition(double step,int n){
   for(int i=0;i<n;i++){
     double l=step*i,h=step*(i+1);
     d.push_back({{l,h},(ex(Box(-l))-ex(Box(-h))).l});
   }
 }
};
// Derivative of log M with respect to log U, at fixed K,V.
double dlow(Box k,double u,double v){
 if(u<=0.)return 0.;
 Box h=u-k-v;
 Box D=rt(sq(h)+4*u*k);
 return positive((.5*(1.+h/D)).l);
}
using Arr=array<Box,4>;
bool derivative(const Partition& p,const Arr& c,double l,double r,double price){
 double sum=0.;
 for(auto i:p.d){
   auto A=c[0]*i.x,U=nn(c[2]*sq(i.x));
   for(auto j:p.d){
     auto B=c[1]*j.x,V=nn(c[3]*sq(j.x));
     Box K=1.+A+B;
     double u=min(dlow(K.l,U.l,V.h),dlow(K.h,U.l,V.h));
     double v=min(dlow(K.l,V.l,U.h),dlow(K.h,V.l,U.h));
     double D=rt(sq(K)+2*K*(U+V)+sq(U-V)).h;
     Box gain=(l*A+r*B)/D+2.*(Box(l)*u+Box(r)*v);
     sum=down(sum+down(positive(gain.l)*down(i.w*j.w)));
   }
   if(sum>=price)return true;
 }
 return false;
}
long long total=0,leaves=0,excluded=0,diag[8]={},passes[4]={},ntan[4]={};
double slack=1.e9;
int depth=0;
struct Trial{
 const Need& N;
 Cell C;
 Box m,Q,z,s,h;
 bool strip,fourth;
 double m0,Q0,z0,gam;
 Corner V[9];int n=0;
 Trial(const Need& n0,Cell a):N(n0),C(a){
   m=a.m;Q=a.Q;s=a.s;h=a.h;
   z=min2(Box(.5),nn(m*sq(Q)));
   m0=m.mid();Q0=max(.0000001,min(Q.mid(),sqrt(.5/m0)));
   z0=m0*Q0*Q0;
   gam=N.gamma(m.h);
   strip=Q.l<=0.;fourth=(s.mid()*h.mid()>=2.*Q.h);
   if(strip){
      for(double t:ends(m))V[n++]={t,Box(Q.h),Box(t)*sq(Box(Q.h))};
   }else{
      // Rectangle in log m, log Q cut by log m + 2 log Q <= log(.5).
      for(double t:ends(m)){
         for(double u:ends(Q)){
             auto f=t*sq(Box(u));
             if(f.l<=.5)V[n++]={Box(t),Box(u),min2(.5,f)};
         }
         auto b=rt(Box(.5)/t);
         if(b.l<=Q.h&&b.h>=Q.l)V[n++]={t,b,.5};
      }
      for(double u:ends(Q)){
         auto b=Box(.5)/sq(Box(u));
         if(b.l<=m.h&&b.h>=m.l)V[n++]={b,u,.5};
      }
   }
 }
 struct Data{
   Pilot p;
   Coefs cen;
   Arr range;
   double wr,lx,ly,dx,dy;
   Box H;
   int drop;
 };
 bool setup(Pilot p,Data&f)const{
   f.p=p;
   f.wr=ratecheck(z,p.a,p.b,p.e,p.c,p.boost,N.site,&f.H);
   if(f.wr>1.e7)return false;
   Box x=nn(s*(1.-h)*rt(m/(strip?Box(1.):1.-z)));
   Box vx=var(x);
   f.lx=elasticity(vx.l);
   double X=s.mid()*(1.-h.mid())*sqrt(m0/(strip?1.:1.-z0)),ax=guessv(X);
   Basis<double> at(z0,p.c,p.boost);
   double t=(1.-p.e)*at.F-p.a-p.b*z0;
   if(!(t>0.))return false;
   auto insert=[&](int k,Box coef,double value){
      double cap=k<2?2.5:9.;
      f.range[k]=min2(nn(coef/f.H),cap);
      f.cen[k]=min(value/t,cap);
      if(f.cen[k]<=1.e-18){
         f.range[k]=0.;
         f.cen[k]=0.;
      }
   };
   insert(0,p.a*vx,p.a*ax);
   insert(2,.5*p.e*(1.-z)*sq(vx),.5*p.e*(1.-z0)*ax*ax);
   if(strip){
      Box u=m*sq(s*h);
      double u0=m0*square(s.mid()*h.mid());
      if(h.l==0.){u=0.;u0=0.;}
      insert(1,p.b*u,p.b*u0);
      if(fourth)insert(3,.5*p.e*u*sq(s*h/Q.h),.5*p.e*u0*square(s.mid()*h.mid()/Q.h));
      else insert(3,2.*p.e*u,2.*p.e*u0);
      f.ly=1.;
   }else{
      Box y=nn(s*h/Q);
      Box vy=var(y);
      double ay=guessv(s.mid()*h.mid()/Q0);
      f.ly=elasticity(vy.l);
      insert(1,p.b*z*vy,p.b*z0*ay);
      insert(3,.5*p.e*z*sq(vy),.5*p.e*z0*ay*ay);
   }
   f.dx=up(f.range[0].h+rootup(f.range[2].h));
   f.dy=up(f.range[1].h+rootup(f.range[3].h));
   return true;
 }
 bool tail(const Data& f)const{
   if(s.h!=emax)return true;
   static const Partition p(.5,18),q(.125,80),r(.03125,336);
   double rhs=(2.5*m/(1.-2.*m*N.xi*(N.high?fraction(600):Box(1.)))).h;
   return derivative(p,f.range,f.lx,f.ly,rhs)||derivative(q,f.range,f.lx,f.ly,rhs)||
     ((m.gap()<.02*m.l&&Q.gap()<.02*max(.01,Q.l)&&h.gap()<.02)&&derivative(r,f.range,f.lx,f.ly,rhs));
 }
 // Fast rejections only. Claims of feasibility use certify below.
 double cheap(const Data &f)const{
   auto p=f.p;
   double v=1.e20;
   for(double d:ends(s)){
    double rhs=N.target(m.h,d,f.wr,gam);
    for(double b:ends(h))for(int k=0;k<n;k++){
      auto c=V[k];double t=c.m.mid(),q=c.Q.mid(),r=c.z.mid();
      double x=d*(1.-b)*sqrt(t/(strip?1.:1.-r));
      double y=d*b/q;
      double u=guessv(x),a=guessv(y);
      Basis<double> w(r,p.c,p.boost);
      double L=(1.-p.e)*w.F-p.a-p.b*r;
      if(L<.005)return -1.e30;
      double A=p.a*u,B=p.b*r*a,U=.5*p.e*(1.-r)*u*u,Z=.5*p.e*r*a*a;
      if(strip){B=h.l==0.?0.:p.b*t*square(d*b);Z=h.l==0.?0.:(fourth?.5*square(d*b/Q.h):2)*p.e*t*square(d*b);}
      auto cap=[&](int i,double a){return f.cen[i]==0.?0.:min(a,(i<2?2.5:9.)*L);};
      double j=fast_log(L,cap(0,A),cap(1,B),cap(2,U),cap(3,Z));
      v=min(v,j/t-rhs);
    }
   }
   return v;
 }
 // True lower tangent of the finite, positive quadrature in log inputs.
 double certify(const Data&f,int mode,double err,Tangent& t)const{
   ntan[mode]++;
   t=tangent(grid(mode),f.cen);
   auto p=f.p;
   Box v[4];
   for(int k=0;k<4;k++)v[k]=nn(Box(t.v[k])+Box(-pad,pad));
   Box M0=m0,R0=M0*sq(Box(Q0));
   double result=1.e30;
   for(double d:ends(s)){
     for(double b:ends(h)){
       Box xx=nn(Box(d)*(1.-Box(b))*rt(M0/(strip?Box(1.):1.-R0)));
       Box vx=var(xx),lx=ln(vx),dx=slopelog(xx,vx);
       Box ly,dy;
       if(!strip){
          Box yy=nn(Box(d)*b/Q0);
          Box vy=var(yy);
          ly=ln(vy);dy=slopelog(yy,vy);
       }
       for(int l=0;l<n;l++){
          auto a=V[l];Box r=a.z;
          Basis<Box>w(r,p.c,p.boost);
          Box H=(1.-Box(p.e))*w.F-p.a-p.b*r;
          ensure(H.l>0.,"quadrature constant");
          Box hlog=ln(H);
          Box input[4];
          Box center=ln(a.m/M0);
          if(!strip)center=center+R0/(1.-R0)*ln(r/R0);
          Box y=lx+.5*dx*center;
          if(f.cen[0]>0.)input[0]=ln(p.a)+y;
          if(f.cen[2]>0.)input[2]=ln(.5*p.e*(1.-r))+2.*y;
          if(strip){
             Box u=a.m*sq(Box(d)*b);
             if(f.cen[1]>0.)input[1]=ln(p.b*u);
             if(f.cen[3]>0.)input[3]=fourth?ln(.5*p.e*u*sq(Box(d)*b/Q.h)):ln(2.*p.e*u);
          }else{
             Box x=ly-dy*ln(a.Q/Q0);
             if(f.cen[1]>0.)input[1]=ln(p.b*r)+x;
             if(f.cen[3]>0.)input[3]=ln(.5*p.e*r)+2.*x;
          }
          Box J=hlog+t.value-pad-err;
          for(int k=0;k<4;k++)if(f.cen[k]>0.)
             J=J+v[k]*(min2(input[k]-hlog,ln(k<2?2.5:9.))-ln(f.cen[k]));
          double tgt=N.target(a.m,d,f.wr,gam);
          double gain=(J/a.m-tgt).l;
          ensure(isfinite(gain),"nonfinite Gaussian gain");
          result=min(result,gain);
          if(gain<=0.)return gain;
       }
     }
   }
   return result;
 }
 int test(int dep)const{
   if(!n){excluded++;return -1;}
   if(strip&&Q.h>.021)return 1;
   if(m.h>m.l*1.6&&dep<6)return 0;
   if(s.gap()>1.2&&dep<5)return 2;
   if(h.gap()>.51&&dep<6)return 3;
   Proposal a(N,m0,Q0,s.mid(),h.mid());
   for(int step=0;step<2;step++){
     if(step&&dep<6)break;
     a.solve(step);
     auto p=a.p;
     // Move the proposal just inside the admissible range on this box.
     Basis<Box> w(z,p.c,p.boost);
     p.a=min(p.a,positive((w.d*(1.-Box(p.e))).l)*(1.-1.e-8));
     p.b=min(p.b,positive((w.g*(1.-Box(p.e))).l)*(1.-1.e-8));
     Data f;
     if(!setup(p,f)){diag[1]++;continue;}
     double g=cheap(f);
     if(g<(dep>20?-.006:0.)){diag[2]++;if(g<-.22&&dep<14)break;continue;}
     int mode=0;double err;
     double goal=max(5.e-5,.2*g)*m.l;
     while((err=quaderr(f.dx,f.dy,mode).h)>goal&&mode<3)mode++;
     Tangent t;double b=certify(f,mode,err,t);
     if(!(b>0.)){diag[3]++;continue;}
     if(!tail(f)){diag[4]++;if(dep<12)break;continue;}
#ifndef QUICK
     enclose_tangent(grid(mode),f.cen,t,pad);
#endif
     passes[mode]++;slack=min(slack,b);
     return -1;
   }
   array<double,4> sizes={m.gap()/m.h*.56,Q.gap()/max(.21,Q.h)*1.42,s.gap()*.85,h.gap()*5.1};
   if(z.h>.09)sizes[0]*=1.6;
   if(z.h>.19){sizes[1]*=1.47;sizes[0]*=1.35;}
   if(strip)sizes[1]*=1.1;
   if(h.l>.42)sizes[3]*=.69;
   int k=max_element(sizes.begin(),sizes.end())-sizes.begin();
   if(dep>=46){
     auto p=a.p; Data f; Tangent t;
     printf("failure depth %d m %.12g:%.12g Q %.12g:%.12g s %.12g:%.12g h %.12g:%.12g prop %.8g %.8g %.8g %.8g %.8g score %.8g\n",
       dep,m.l,m.h,Q.l,Q.h,s.l,s.h,h.l,h.h,p.c,p.boost,p.a,p.b,p.e,a.best);
     if(setup(p,f)){
        printf("price %.8g err %.8g %.8g rate %.8g tail %d\n",cheap(f),quaderr(f.dx,f.dy,3).h,
          certify(f,3,quaderr(f.dx,f.dy,3).h,t),f.wr,int(tail(f)));
     }
     return -2;
   }
   return k;
 }
};
bool visit(const Need&n,Cell a,int d=0){
 total++;depth=max(depth,d);
 Trial t(n,a);int k=t.test(d);
 if(k==-1){leaves++;return true;}
 if(k==-2)return false;
 Cell l=a,r=a;
 if(k==0){l.m=a.m.lo();r.m=a.m.hi();}
 if(k==1){l.Q=a.Q.lo();r.Q=a.Q.hi();}
 if(k==2){l.s=a.s.lo();r.s=a.s.hi();}
 if(k==3){l.h=a.h.lo();r.h=a.h.hi();}
 return visit(n,l,d+1)&&visit(n,r,d+1);
}
}
int main(int argc,char**argv){
#ifndef QUICK
 puts("Checking all accepted positive-rule tangents with directed intervals");
#endif
 auto P=getprofiles();bool ok=true;
 int id=0,cnt=0;
 for(auto& p:P){
   id++;if(p.ml==0)continue;
   if(argc>1&&id<atoi(argv[1]))continue;
   if(argc>2&&id>atoi(argv[2]))continue;
   ensure(p.lo==0&&p.hi==708,"unexpected shape");
   for(int i=0;i<=int(p.ml<36000);i++){
     if(argc>3&&i!=atoi(argv[3]))continue;
     Need n(p,i);cnt++;auto start=leaves;
     Box q=p.Q;q.h=min(q.h,(rt(Box(.5)/p.m)).h);
     ensure(q.h>=q.l&&(!i||p.mh<=36000),"disjoint movement");
     bool result=visit(n,{p.m,q,{n.u.l,emax},{0.,1.}});
     if(argc>1||!result||id%25==0){
       printf("%s id %d mode %d leaves %lld total %lld depth %d calls %lld %lld %lld %lld trial-rejections %lld %lld %lld %lld\n",result?"pass":"failed",id,i,leaves-start,leaves,depth,ntan[0],ntan[1],ntan[2],ntan[3],diag[1],diag[2],diag[3],diag[4]);
       fflush(stdout);
     }
     ok=ok&&result;
   }
 }
 ensure(leaves==excluded+passes[0]+passes[1]+passes[2]+passes[3],"Gaussian leaf counts");
 ensure(total+cnt==2*leaves||!ok,"Gaussian tree counts");
 printf("Gaussian leaf classification: %lld geometric exclusions, %lld positive quadrature tests\n",excluded,leaves-excluded);
 printf("%s Gaussian %d profiles %lld leaves %lld tests depth %d slack %.7g modes %lld %lld %lld %lld\n",ok?"PASS":"FAIL",cnt,leaves,total,depth,slack,passes[0],passes[1],passes[2],passes[3]);
 return !ok;
}
