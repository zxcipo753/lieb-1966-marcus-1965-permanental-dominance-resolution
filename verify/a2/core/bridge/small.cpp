#include "pilot.hpp"
using namespace bridge;
namespace {
struct Cell{Box t,w,s,h;};
// In the first cells t=sqrt(m), w=q/t. In the last two w=q.
// s is the normalized exposure, h the share on the weak axis.
const double emax=3.015625;
const Box lin=fraction(14142,10000),quad=Box(2.)/3.;
double margin=1.e99;long long passed=0,tries=0;int depth=0;
// Lower bound on c y^2 + d y, y in the given nonnegative interval.
double qmin(Box c,Box d,Box y){
   double a=positive(c.l),b=d.l;
   double z=down(b*y.h);
   if(b>=0.)return (Box(y.l)*(Box(a)*y.l+b)).l;
   if(a<=1.e-20)return z;
   if((2.*Box(a)*y.l+b).l>=0.)return (Box(y.l)*(Box(a)*y.l+b)).l;
   if((2.*Box(a)*y.h+b).h<=0.)return (Box(y.h)*(Box(a)*y.h+b)).l;
   return (-sq(Box(b))/(4.*a)).l;
}
struct Check {
 const Need& N;
 bool far;
 Cell C;
 Box t,w,m,s,h,p,q,r,x,y,iw;
 double gam;
 Check(const Need& n,Cell a):N(n),far(n.site.L>=5200),C(a){
   t=C.t;w=C.w;s=C.s;h=C.h;m=sq(t);
   q=far?w:nn(w*t);
   r=sq(q);p=rt(1.-r);
   x=nn(s*(1.-h));y=nn(s*h);
   if(far){
     if(w.h<=0.||w.h<down(5.2*t.l))iw=Box(0.);
     else iw={positive((Box(t.l)/w.h).l),min((Box(5)/26).h,w.l>0.?(Box(t.h)/w.l).h:1.)};
   }
   gam=N.gamma(m.h);
 }
 double tryone(double A,double B,double c,double boost,bool trace=false)const{
   tries++;
   if(!(A>=0.&&B>=0.))return -1.e8;
   // a=A*p*t. b=B*q*q in the bounded branch, B*q*t in the other.
   Box aa=nn(A*p),bb=nn(far?B*q:B*q*w),a=nn(t*aa),b=nn(far?B*iw:Box(B)),H;
   double wr=ratecheck(r,a,b,0.,c,boost,N.site,&H);
   if(wr>1.e7)return -1.e8;
   Box d=0.;
   if(c>0.)d=(1.+4*Box(c))*sq(Box(boost))/(8*Box(c))+.5*boost+Box(c)/(2.+8*Box(c));
   if(far)ensure(!c&&!boost,"unbounded defect");
   Box D=far?Box(0.):nn(d*sq(w));
   Box d1=nn(A*quad*t*sq(x)/p),d2,cy;
   if(far)d2=nn(B*quad*iw*sq(y));
   else{
      // y/(w+.235y) is increasing in y and decreasing in w.
      double l=0.,u=0.;
      if(y.l>0.)l=(Box(y.l)/(Box(w.h)+fraction(235)*y.l)).l;
      if(y.h>0.)u=(Box(y.h)/(Box(w.l)+fraction(235)*y.h)).h;
      cy=B*(quad+fraction(78)*Box(l,u));d2=nn(sq(y)*cy);
   }
   Box b0=far?Box(B):B*w;
   Box X=nn(A*lin*x+d1),Y=nn(b0*lin*y+d2);
   Box T=X+Y-D;
   // T is the mean increment divided by t^2. R,S are centered amplitudes over t.
   Box R=aa+t*X,S=bb+t*Y;
   Box R2=sq(R),S2=sq(S),R3=R2*R,S3=S2*S,R4=sq(R2),S4=sq(S2);
   Box V=R2+S2,W=2.*(R3+S3),Z=9.*(R4+S4)+6.*R2*S2;
   Box U=44.*(R4*R+S4*S)+20.*(R3*S2+S3*R2);
   Box G=265.*(R4*R2+S4*S2)+135.*(R4*S2+S4*R2)+80.*R3*S3;
   Box v=t*T,v2=sq(v),v3=v2*v,v4=sq(v2),v5=v4*v,v6=sq(v3);
   Box l2=V+v2,l3=W+3.*v*V+v3,l4=Z+4.*v*W+6.*v2*V+v4;
   Box l5=U+5.*v*Z+10.*v2*W+10.*v3*V+v5;
   Box l6=G+6.*v*U+15.*v2*Z+20.*v3*W+15.*v4*V+v6;
   Box loss=-.5*l2+t*(l3/3.+t*(-l4/4.+t*(l5/5.-t*l6/(6.*H))));
   // Also use the fourth-degree lower polynomial when sharper.
   Box low=-.5*l2+t*(l3/3.-t*l4/(4.*H));
   loss=max2(loss,low);
   // Leading terms are combined before interval evaluation.
   Box gain=(A*lin-2.*N.u)*x+(b0*lin-2.*N.u)*y+d1+d2-D+loss;
   // Collect the lower-order coefficients before taking endpoints.
   Box R1=-.5*t*sq(T)-aa*X-bb*Y-.5*t*(sq(X)+sq(Y))+
     max2(l3/3.+t*(-l4/4.+t*(l5/5.-t*l6/(6.*H))),l3/3.-t*l4/(4.*H));
   Box rr=R1+A*quad*sq(x)/p;
   if(far){
      Box g=(A*lin-2.*N.u)*s+((Box(B)-A)*lin)*y+d2
           -.5*(sq(Box(A))+r*(sq(Box(B))-sq(Box(A))))+t*rr;
      gain=max2(gain,g);
   }else{
      double zmin=1.e100;
      for(double y0:ends(w))zmin=min(zmin,(Box(qmin(cy,B*lin*y0-2.*N.u,y))-d*sq(Box(y0))).l);
      Box g=(A*lin-2.*N.u)*x+zmin-.5*sq(Box(A))
             +t*(rr+.5*t*sq(w)*(sq(Box(A))-sq(B*w)));
      gain.l=max(gain.l,g.l);
   }
   double val=1.e20;
   for(int i=0;i<N.n;i++){
     Box cut=N.lines[i].cut;
     val=min(val,(gain-cut).l);
     val=min(val,(gain-cut-N.xi*N.lines[i].t*(2*m*(T+loss)+gam+wr)).l);
   }
   if(s.h==emax){
     // Lower radial derivative of the reduced affine symbol at the join.
     Box xx=nn(emax*(1.-h)),yy=nn(emax*h);
     Box lx=A*lin*xx+d1,ly=b0*lin*yy+d2;
     Box der=(lx+d1)/(1.+m*T+t*R)+(ly+d2)/(1.+m*T+t*S);
     val=min(val,(der*(1.-2.*m*N.xi*(N.high?fraction(600):Box(1.)))-2.5).l);
   }
   if(trace)printf(" A B %.8g %.8g wr %.6g gain %.8g..%.8g loss %.6g..%.6g val %.8g\n",A,B,wr,gain.l,gain.h,loss.l,loss.h,val);
   return val;
 }
 double test(int dep)const{
   if(far&&w.h<(fraction(5200)*t.l).l)return 1.;
   double u=N.u.mid();
   double v=tryone(1.395*u,1.395*u,0.,0.);
   if(far){
     if(v>0.)return v;
     for(double a:{1.31,1.49,1.68,1.85}){
       v=max(v,tryone(a*u,a*u,0.,0.));if(v>0.)return v;
     }
     return v;
   }
   auto &P=N.site;
   double c=P.trade*.001,A=P.boost*.001;
   double a=1.38*u;
   double bfac=min(1.,max(.36,1.-.29*max(.0,w.mid()-.80)));
   double b=(2.+A)*bfac*(1.-1.e-9);
   v=max(v,tryone(a,b,c,A));if(v>0.)return v;
   if(dep<4)return v;
   double x0=x.mid()/(p.mid()*p.mid()),g=min(5.2,1.34*x0);
   for(double f:{.94,1.,.86}){
      v=max(v,tryone(g*f,b,c,A));if(v>0.)return v;
   }
   if(w.h>1.){
      double b0=min(b,max(.4,1.32*y.mid()/max(1.e-9,w.mid()*sq(q).mid())));
      for(double f:{.5,.72,.90}){
         v=max(v,tryone(g,b0*f,c,A));if(v>0.)return v;
      }
   }
   if(dep<10||v<-.45)return v;
   double T=max(.00005,t.mid()),Q=max(.00005,w.mid());
   Proposal S(N,T*T,Q,s.mid(),h.mid());S.solve(dep>17,true);
   auto p0=S.p;
   double a1=p0.a/(T*sqrt(1.-Q*Q*T*T));
   v=max(v,tryone(a1,p0.b,p0.c,p0.boost));
   return v;
 }
};
bool visit(const Need& n,Cell x,int dep=0){
 Check a(n,x);
 double v=a.test(dep);depth=max(depth,dep);
 if(v>0.){margin=min(margin,v);passed++;return true;}
 if(dep>=53){
   printf("FAIL %.7g t %.10g..%.10g w %.10g..%.10g s %.9g..%.9g h %.7g..%.7g\n",v,x.t.l,x.t.h,x.w.l,x.w.h,x.s.l,x.s.h,x.h.l,x.h.h);
   return false;
 }
 double w=x.w.mid();
 array<double,4> size={x.t.gap()*(a.far?13.:24.),x.w.gap()*(a.far?4.5:max(1.,3./(.6+w))),x.s.gap()*.69,x.h.gap()*4.3};
 int k=int(max_element(size.begin(),size.end())-size.begin());
 Cell l=x,r=x;
 if(k==0){l.t=x.t.lo();r.t=x.t.hi();}
 if(k==1){l.w=x.w.lo();r.w=x.w.hi();}
 if(k==2){l.s=x.s.lo();r.s=x.s.hi();}
 if(k==3){l.h=x.h.lo();r.h=x.h.hi();}
 return visit(n,l,dep+1)&&visit(n,r,dep+1);
}
}
int main(int argc,char**argv){
 auto P=getprofiles();int id=0,cnt=0;bool ok=true;
 for(auto& p:P){
    id++;if(p.ml!=0)continue;
    if(argc>=2&&id<atoi(argv[1]))continue;
    if(argc>=3&&id>atoi(argv[2]))continue;
    for(int i=0;i<2;i++){
      Need n(p,i);cnt++;long long g=passed;
      bool r=visit(n,{rt(p.m),p.L>=5200?p.q:p.Q,{n.u.l,emax},{0.,1.}});
      if(!r||argc>1){printf("id %d mode %d %s %lld %d\n",id,i,r?"pass":"failed",passed-g,depth);fflush(stdout);}
      ok=ok&&r;
    }
 }
 printf("%s small affine %d profiles %lld leaves %lld tests depth %d slack %.8g\n",ok?"PASS":"FAIL",cnt,passed,tries,depth,margin);
 return !ok;
}
