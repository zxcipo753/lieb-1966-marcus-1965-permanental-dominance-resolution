#pragma once
#include "contact.hpp"
namespace hull {
struct Profile{double d=50,g=50,eta=0,e=50,upper=0;};
Profile env[16][stop];
Profile merge(Profile a,Profile b){
 return {min(a.d,b.d),min(a.g,b.g),max(a.eta,b.eta),min(a.e,b.e),max(a.upper,b.upper)};
}
int passive_rate(int i){
 // Interpolate the integer rate at the left endpoint of the movement cell.
 int x[]={0,60,80,100,130,150,170,190,210,220};
 int y[]={80,80,67,61,50,45,35,28,22,17};
 for(int k=1;k<10;k++){
    int l=x[k-1]*(grid/1000),h=x[k]*(grid/1000);
    if(i<h)return (y[k-1]*(h-i)+y[k]*(i-l)+(h-l)/2)/(h-l);
 }
 throw runtime_error("passive rate");
}
Profile price_cell(int i){
 // Lower movement endpoints in units 1/50000 and slope numerators in units 1/1000.
 static_assert(grid==50000 && start==1800 && stop==11000);
 constexpr int cut[]={1800,2870,5113,5623,6108,7625,8621,9570,9986};
 constexpr int slope[]={200,340,365,395,430,460,490,520,545};
 int k=0;
 while(k<8&&cut[k+1]<=i)k++;
 int h=passive_rate(i);
 Bound a=Bound(i)/grid,b=Bound(i+1)/grid;
 for(auto &v:plans)if(v[0]==slope[k]){
   Bound l=Bound(v[0])/1000,c=Bound(v[1])/1000000;
   need(l.lower()>b.upper(),"ineligible price");
   Bound q=c-l+2*xl(l);
   // The concave total price divided by movement is bounded
   // from below by the smaller of the two endpoint ratios.
   double d=min(((q-xl(l-a)-xl(a))/a).lower(),((q-xl(l-b)-xl(b))/b).lower());
   double g=(l/b-1).lower(),G=(l/a-1).upper();
   need(d>.9&&g>=up(1.47)&&G<5.,"passive slope");
   return {d,g,up(h/1000.),down(h/1000.),G};
 }
 throw runtime_error("missing price");
}
void profile_start(){
 for(int i=start;i<stop;i++)env[0][i]=price_cell(i);
 for(int d=1;(1<<d)<=stop;d++){
   int k=1<<(d-1);
   for(int j=start;j+2*k<=stop;j++)env[d][j]=merge(env[d-1][j],env[d-1][j+k]);
 }
}
Profile get_prof(M m){
 need(m.l>=start&&m.l<m.h&&m.h<=stop,"bad mass");
 int e=31-__builtin_clz(m.h-m.l);
 return merge(env[e][m.l],env[e][m.h-(1<<e)]);
}
// gap at a trial tilt xi. The chosen xi is a binary rational.
double bonus(Profile i,Profile j,I a,I b,double w){
 double l=down(i.g/up(1-a.l)),L=down(j.g/up(1-b.l));
 double R=down(i.g*max(down(.55),down(1-a.h))),T=down(j.g*max(down(.55),down(1-b.h)));
 double B=down(rootdn(down(R*T))/w);
 if(B<1.001)return 0;
 double q=B*B;
 double v=q*(1/l+1/L)+2;
 double d=v*v-4*(q/(l*L)-1)*(q-1);
 double p=min(.91*min(l,L),2*(q-1)/(v+sqrt(max(0.,d))));
 if(!(p>0&&p<l&&p<L))return 0;
 // xi log B - Phi(1+xi) - gamma/2 Phi(1-xi/gamma) at each end
 Bound x=p, y=1+x, u=1-x/l, z=1-x/L;
 return max(0.,(x*natural(B)-xl(y)-(l*xl(u)+L*xl(z))/2).lower());
}
double tau(double m,double p2){
 return up(rootup(m)/down(2*down(p2*rootdn(down(1-up(3.125*m))))));
}
double omega(double o,double t){
 need(t<1,"frame threshold");
 return positive(down(down(o-t)/up(1-t)));
}
struct Orient{double energy,x,y;};
Orient geometry(M i,M j,I o,I f){
 double m=i.right(),M0=j.right();
 double D=up(m/down(down(down(1-m)-up(2.125*M0))+down(down(2.125*f.l)*i.left())));
 double p=.5;
 if(o.l>1.e-12)for(int k=0;k<3;k++)p=max(p,down(1-up(D/down(4*down(o.l*p)))));
 double ss=up(D/down(4*down(p*p)));
 double e=max(3.,down(1+down(4/up(up(1+o.h)+ss))));
 return {e,omega(o.l,tau(M0,p)),omega(o.l,tau(m,p))};
}
double coeff(Profile i,double w,double h,I a){
 double delta=down(down(positive(down(1.-a.h))*down(w/h))-1.);
 return down((delta>0?i.e:i.eta)*delta);
}
}
