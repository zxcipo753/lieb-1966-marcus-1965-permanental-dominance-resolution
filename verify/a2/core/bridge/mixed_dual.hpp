#pragma once
#include "dual.hpp"
namespace bridge {

struct Mix{
 M m,n;
 I alpha;
 Box j,x,w,Q;
};
struct MixedTrial{
 Mix a;
 Duel D;
 double gap=0.,score=0.,charge=0.;
 int code=0;
 bool prepare(const Parameters& P){
   auto &m=a.m,&n=a.n;auto&b=a.alpha;
   if(m.l>=n.h)return false;
   m.h=min(m.h,n.h);n.l=max(m.l,n.l);
   auto slab=P.first?n:m;
   if(down(slab.left()*b.l)>up(.1))return false;
   if(slab.left()>.1)b.h=min(b.h,up(up(.1)/slab.left()));
   hull::Profile p=get_prof(slab);
   double price=angle_price(p.d,slab,b);
   if(price<-999.){code=1;score=-1.e6;return true;}
   Box g{m.left(),m.right()},G{n.left(),n.right()};
   auto &x=a.x;auto &j=a.j;
   Box ratio=min2(1.,positive_ratio(g,G));
   Box fm=1.-G-(1.-j)*g;
   j.l=max(j.l,(fm*sq(x)).l);
   if(j.l>j.h)return false;
   auto r=ratio.l;
   double t0=up(1.-b.l),t=P.first?1.:t0,T=P.first?t0:1.;
   double H=up(p.upper*max(t0,up(.586))),Gamma=down(p.g/t0);
   double base=rootup(up(P.a.z.h*H));
   Box E=1.-g-2.125*G+2.125*j*g;
   double J=min(j.h,min(t,r>0.?up(T/r):1.));
   x.h=min({x.h,rootup(up(1./down(3.*E.l))),rootup(up(J/fm.l))});
   if(x.l>x.h||x.h<=0.)return false;
   Box sqx=sq(x),v=rt(G);
   double h=positive(down(sqx.l*fm.l));
   if(h>J)return false;
   double l=rootup(up(up(1.-j.l)*up(1.-down(j.l*r))));
   double c=positive(down(2.*x.l*v.l));
   if(c>0.)l=min(l,up(up(J-h)/c));
   // X^2 <= (t-h-cX)(T-rh-rcX), with h=f*x*x, c=2*x*sqrt(M).
   // AM-GM with any positive trial slope.
   double A=positive(up(t-h)),B=positive(up(T-down(r*h)));
   double h0=c*(r*A+B);
   double mid=(2.*A*B)/(sqrt(max(0.,4.*A*B*(1.-c*c*r)+h0*h0))+h0+1.e-20);
   double slope=sqrt(max(1.e-15,B-r*c*mid)/max(1.e-15,A-c*mid));
   double X=min(l,((sq(Box(slope))*A+B)/(2.*Box(slope)+(sq(Box(slope))+r)*c)).h);
   double R=rootup(t0);
   double Y=up(up(fm.h*x.h)/v.l);
   double W=min(down(4.34),up(Y+X));
   double cost=hull::U(W,R,Y);
   double fee=psi(P.m,up(base/W),Gamma);
   charge=(2.*Box(cost)+fee-P.a.A-price+P.a.eta+p.eta).h;
   if(charge<=0.)return false;
   double hm=min({J,up(up(x.h*v.h)*W),up(.5*up(J+up(fm.h*sqx.h)))});
   charge=up(charge*hm);
   score=-charge;
   if(x.l<=1.e-15){code=2;return true;}
   Box tm=rt(g);
   Box qa=nn(a.Q*(P.first?tm:v));
   if(a.Q.h>=huge)qa.h=huge;
   qa={max(qa.l,P.a.q.l),min(qa.h,P.a.q.h)};
   if(qa.l>qa.h)return false;
   Box qp=a.w;
   auto strong=[](Box q){return rt(max2(.5,1.-sq(q)));};
   auto pa=strong(qa),pp=strong(qp);
   Box i=P.first?pa:pp,jp=P.first?pp:pa;
   D.b[0]=positive_ratio(i*jp,tm*x.l);
   Box scaled=P.first?a.Q:positive_ratio(qa,tm);
   Box f1=positive_ratio(pa*qp,tm*x.l),f2=positive_ratio(scaled*pp,x.l);
   if(scaled.h>=huge)f2.h=huge;
   D.b[1]=P.first?f1:f2;
   D.b[2]=P.first?f2:f1;
   D.b[3]=positive_ratio(scaled*qp,x.l);
   if(scaled.h>=huge)D.b[3].h=huge;
   for(auto&k:D.k)k=0.;
   D.ti=hull::tau(g.h,max(.5,sq(i).l));
   D.tj=hull::tau(G.h,max(.5,sq(jp).l));
   double ge=positive(down(positive(down(1.-b.h))*p.e));
   double ei=P.first?P.a.eta.l:ge;
   double ej=P.first?ge:P.a.eta.l;
   D.fi=positive(down(ei/up(x.l*x.l)));
   D.fj=positive(down(ej/up(up(x.l*x.l)*ratio.h)));
   D.D=up(up(1./down(sqx.l*E.l))-1.);
   charge=up(charge/sqx.l);
   ensure(D.ti<1.&&D.tj<1.&&D.D>=0.&&D.fi>=0.&&D.fj>=0.,"mixed edge");
   return true;
 }
 bool test(const Parameters& P,int scale){
   if(!prepare(P)){gap=20.;return true;}
   if(code)return false;
   auto shot=D.propose(charge,scale);
   if(shot.value>charge){
      gap=down(D.bound(shot.l,shot.n)-charge);
      if(gap>0.)return true;
   }
   score=(shot.value-charge)*a.x.l*a.x.l;return false;
 }
};
long long mtests=0,mnodes=0,mcuts[7]={},mstart=0,mpaid=0,mleaves=0;
int mdepth=0;
double mslack=1.;
bool divide(const Parameters& P,MixedTrial y,int d=0,bool paid=false){
 mnodes++;mdepth=max(mdepth,d);
 if(paid||(mtests++,y.test(P,d<23?6:10))){
    mleaves++;
    if(y.gap!=20.){mpaid++;mslack=min(mslack,y.gap);}
    return true;
 }
 auto c=y.a;
 if(d>=73||mnodes-mstart>=150000){
   printf("unresolved d %d nodes %lld score %.8g charge %.8g m %d %d M %d %d a %.8g %.8g j %.8g %.8g x %.8g %.8g qp %.8g %.8g Q %.8g %.8g\n",d,mnodes-mstart,y.score,y.charge,c.m.l,c.m.h,c.n.l,c.n.h,c.alpha.l,c.alpha.h,c.j.l,c.j.h,c.x.l,c.x.h,c.w.l,c.w.h,c.Q.l,c.Q.h);
   return false;
 }
 double best=-1.e99;
 int k=-1;
 MixedTrial A{},B{};
 bool p=false,q=false;
 for(int l=0;l<7;l++){
   MixedTrial u{c},v{c};
   double width;
   if(y.code==2&&l!=4&&(c.x.h>.125||l>2))continue;
   if(y.code==1&&l>2)continue;
   if(l<2){
      M &a=l==0?u.a.m:u.a.n,&b=l==0?v.a.m:v.a.n;
      if(a.h-a.l<=1)continue;
      width=double(a.h-a.l)/max(100,a.h);
      a.h=b.l=(a.l+a.h)/2;
   }else if(l==2){
      width=c.alpha.h-c.alpha.l;
      if(width<1.e-9)continue;
      u.a.alpha.h=v.a.alpha.l=(c.alpha.l+c.alpha.h)*.5;
   }else{
      auto get=[&](Mix &x)->Box&{return l==3?x.j:l==4?x.x:l==5?x.w:x.Q;};
      Box a=get(c);
      if(a.h>=huge||a.gap()<1.e-10)continue;
      width=a.gap()*(l==3?.49:l==4?3.:l==5?1.5:1./max(.5,a.h));
      get(u.a).h=get(v.a).l=a.mid();
   }
   mtests+=2;
   bool b1=u.test(P,4),b2=v.test(P,4);
   double z=b1?.0005:u.score,r=b2?.0005:v.score;
   double score=min(z,r)+.48*max(z,r)+.003*width;
   if(y.code==1||y.code==2)score=(max(z,r)>-99?10.:0.)+width;
   if(b1&&b2||score>best){best=score;A=u;B=v;k=l;p=b1;q=b2;}
   if(b1&&b2)break;
 }
 if(k<0){printf("no split code %d [%d,%d] [%d,%d] a %.8g %.8g x %.8g %.8g score %.7g\n",y.code,c.m.l,c.m.h,c.n.l,c.n.h,c.alpha.l,c.alpha.h,c.x.l,c.x.h,y.score);return false;}
 mcuts[k]++;
 return divide(P,A,d+1,p)&&divide(P,B,d+1,q);
}
}
