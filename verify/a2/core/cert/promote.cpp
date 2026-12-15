// Standalone continuous comparison for charged edges with compressed movement >= .084.  C++17.
// The interval proof adapts the eight divergence forms from quadratic
// notes section 15. New terms depend jointly on the fraction and return.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <vector>
#include "promote.inc"
using namespace std;
using I=__int128_t;
using Z=long long;
constexpr I Q=10000000000LL,Q6=Q/1000000,cut=Q*84/1000;
constexpr I F=10000000000000000LL;
void test(bool c,const char* why){if(!c)throw runtime_error(why);}
I dn(I a,I b){test(b>0,"denominator");return a/b-(a%b<0);}
I up(I a,I b){return -dn(-a,b);}
I clip(I x,I b=Q){return min(b,max(I(0),x));}
constexpr int N=4096;
I table[N+1];
void build_logs(){
 for(int i=0;i<=N;i++){
  I a=F*i/(2*N+i),s=a,h=a*a/F,y=0;
  for(int j=1;j<49;j+=2){y+=2*(s/j);s=s*h/F;}
  table[i]=y;
 }
}
I ln(I a,I b=Q){
 test(a>0&&b>0,"log domain");if(a==b)return 0;
 int k=0;
 while(a<b){a*=2;--k;}while(a>=b*2){b*=2;++k;}
 test(abs(k)<=100,"exponent");
 // Reduce to [1,2), floor at scale F before selecting table entry.
 test(a<=(I(1)<<126)/F,"log input too large");
 I m=a*F/b;
 int i=int((m-F)*N/F);
 test(0<=i&&i<N,"mantissa index");
 I d=(m*N-(N+i)*F)/(N+i);
 I corr=d-up(d*d,2*F);
 return dn(table[i]+k*table[N]+corr-2000*abs(k),F/Q);
}
I lu(I a,I b=Q){return ln(a,b)+2;}
struct Iv{I l,h;I operator[](int i)const{return i?h:l;}};
const int G=20000;
constexpr I ds=Q/G;
I price[16][G];
void prepare(){
 build_logs();
 test(weights[0]*Q6==cut&&weights[NM-1]*Q6==Q,"movements");
 test(cutpoints[0]==0&&cutpoints[NX-1]==500000,"fractions");
 for(int i=0;i<NM;i++){
  test(i==0||weights[i-1]<weights[i],"row knots");
  test(ell[i][NX-1]==0&&ret[i][NX-1]==0,"at half");
  for(int j=0;j<NX-1;j++){
   Z h=cutpoints[j+1]-cutpoints[j];test(h>0,"knots");
   test(100*(ell[i][j]-ell[i][j+1])<=59*h,"split slope");
   test(ret[i][j]>=ret[i][j+1],"nonreturn adjustment");
  }
 }
 const I lg=ln(2,1);
 for(int i=G*84/1000;i<G;i++){
   I l=ds*i,r=l+ds,best=-1000*Q;
   for(auto &p:plans){
      I b=p[0]*(Q/1000),v=p[1]*Q6;if(b<=r)continue;
      I B=6*((v-b)*Q+2*b*ln(b));
      auto h=[&](I x){
        I f=r==Q?ds:Q-x;
        return B+2*x*lg+4*f*ln(f)-(2*Q-x)*lu(2*Q-x,2*Q)-3*x*lu(x)-6*(b-x)*lu(b-x);
      };
      I er=r<Q?up(ds*ds*Q,2*(Q-r)):0;
      best=max(best,min(dn(h(l)-er,l),dn(h(r)-er,r)));
   }
   if(i<G/10){
     // 6(C_m(1/2)-.275), increasing in m
     I z=2*l*lg+(Q-l)*ln(Q-l)-(2*Q-l)*lu(2*Q-l,2*Q);
     best=dn(z,l)-165*Q/100;
   }
   price[0][i]=best;
 }
 for(int j=0;(2<<j)<=G;j++)
  for(int i=G*84/1000;i+(2<<j)<=G;i++)
   price[j+1][i]=min(price[j][i],price[j][i+(1<<j)]);
}
I low_price(I l,I r){
 int i=min(int(l/ds),G-1),e=max(i+1,int(up(r,ds)));
 if(r==Q/10)e=G/10+1; // Include the price at the discontinuity.
 test(i>=G*84/1000&&e<=G,"price table request");
 int j=31-__builtin_clz(unsigned(e-i));
 return min(price[j][i],price[j][e-(1<<j)]);
}
I cost(I m,I x){
 if(x<=Q/2)return 0;
 I a=Q*Q-m*x,b=Q*Q-m*(Q-x),p=Q*Q-(m*Q)/2;
 I H=2*(Q*lu(2,1)+x*lu(x)+(x==Q?0:(Q-x)*lu(Q-x)));
 I J=(a?a*lu(a,p):0)+b*lu(b,p);
 return dn(-up(J,m)-H,x);
}
struct Bill{I base,u;};  // lower bound base + u(1-d)
Bill row(I l,I r,I a,I b){
 test(cut<=l&&l<=r&&r<=Q&&0<=a&&a<=b&&b<=Q,"row box");
 I lo=Q,w=Q;
 auto part=[&](I x,I y,bool above){
    I ei=10*Q,ej=-10*Q,wi=10*Q,wj=-10*Q;
    int i=max(0,int(upper_bound(weights,weights+NM,Z(l/Q6))-weights)-1);
    int k=max(0,int(upper_bound(cutpoints,cutpoints+NX,Z(x/Q6))-cutpoints)-1);
    i=min(i,NM-2);k=min(k,NX-2);
    for(;i<NM-1 && weights[i]*Q6<=r;i++){
      I a0=weights[i]*Q6,a1=weights[i+1]*Q6;
      for(int j=k;j<NX-1&&cutpoints[j]*Q6<=y;j++){
        I c0=cutpoints[j]*Q6,c1=cutpoints[j+1]*Q6;
        for(I m:{max(a0,l),min(a1,r)})for(I u:{max(c0,x),min(c1,y)}){
          auto work=[&](const Z t[][NX]){
             I s=(a1-m)*((c1-u)*t[i][j]+(u-c0)*t[i][j+1])
                 +(m-a0)*((c1-u)*t[i+1][j]+(u-c0)*t[i+1][j+1]);
             return dn(s*Q6,(a1-a0)*(c1-c0));
          };
          I e=work(ell),d=work(ret);
          ei=min(ei,e);ej=max(ej,e+1);
          wi=min(wi,d);wj=max(wj,d+1);
        }
      }
    }
    test(ei<=ej&&0<=wi&&wi<=wj,"charge coefficients");
    if(above){
       I t=ej>=0?y:x;
       lo=min(lo,dn(-t*ej,Q-t));w=min(w,wi);
    }else{
       lo=min(lo,ei);w=min(w,-wj);
    }
 };
 if(a<=Q/2)part(a,min(Q/2,b),false);
 if(b>Q/2)part(Q-b,min(Q/2,Q-a),true);
 return {low_price(l,r)+6*lo,6*w};
}
struct Box{Iv x,v,c; Iv& axis(int i){return i==0?x:(i==1?v:c);}};
struct Plan{I d,h,t,k[8];};
struct Lin{I A,B,C,D,J;};
constexpr int forms[16][6]={
 {0,0,1,0,0,1},{0,1,0,0,-1,0},
 {0,0,2,3,0,-1},{0,2,0,0,1,0},
 {0,0,0,1,0,-1},{0,0,0,0,0,1},
 {1,0,0,0,-1,-1},{0,0,1,0,0,1},
 {0,0,0,0,0,1},{0,1,0,0,-1,0},
 {0,0,0,3,0,-1},{0,2,0,0,1,0},
 {0,0,0,1,0,-1},{0,0,1,0,0,1},
 {1,0,0,0,-1,-1},{0,0,0,0,0,1}};
Lin coeff(I x,I v,I c,I vmax,I xmax,const Plan& P){
 I C[8]={v+c,v+c,v+c,Q-x,c,c,c,Q+v-x};
 I D[8]={x,x,Q-x,v+c,x,x,Q+v-x,c};
 I U[6]={};
 for(int j=0;j<8;j++){
   I k=P.k[j];if(!k)continue;
   test(j%4<2||k>=0,"positive tilt");
   I a=ln(Q*Q+k*D[j],Q*Q),b=ln(Q*Q-k*C[j],Q*Q);
   if(j>=4){a=dn(a*Q,Q+vmax);b=dn(b*Q,Q+vmax);}
   if(j%4==3)a=dn(a,2);
   for(int t=0;t<6;t++)U[t]+=a*forms[2*j][t]+b*forms[2*j+1][t];
 }
 auto [A,B,C0,D0,J,H]=U;
 const I L=P.h,V=P.t;
 test(L>=0 && V>=0 && L*(Q+vmax)<=204*Q*Q/100 && (3*L+V)*xmax<=528*Q*Q/100,"penalty");
 A-=L;C0-=L;H+=V-L;J+=3*L+V;D0-=V;
 if(H<0){
   // Only the upper bound 1-2x+t used. The upper c remains implicit.
   A+=H;B-=2*H;J+=H;
 }
 return {A,B,C0,D0,J};
}
// Trial selection. No floating-point value is an acceptance predicate.
Plan guess(Box b,I correction){
 auto mid=[](Iv u){return double(u.l+u.h)/(2*double(Q));};
 double v=mid(b.v),c=max(1.e-8,mid(b.c));
 double x=max(1.e-7,min(mid(b.x),.999999));
 double l=max(0.,2*x-1),u=x;
 const double Ncap=min(900.,5.28*double(Q)/double(b.x.h));
 const double L=min(2.04*double(Q)/double(Q+b.v.h),Ncap/3);
 double t=0.,a=0.,A=0.,B=0.;
 double K[8]={};
 auto derivatives=[&](){
   A=B=0.;
   for(int i=0;i<2;i++){
      double f=i?c:v+c,d=1+(i?v:0)-x,s=i?a:v+a,r=.5*(1-t-a);
      auto der=[&](int j,double g,double h,double p,double q){
        double F0=(p+q)/max(1.e-14,g+h);
        K[4*i+j]=(g*q-h*p)*F0/(p*q*(p+q));
        if(j>=2&&K[4*i+j]<=0){
           K[4*i+j]=0;
           return pair<double,double>(0.,0.);
        }
        return pair<double,double>(log(max(g*F0/p,1.e-15)),log(max(h*F0/q,1.e-15)));
      };
      auto s0=der(0,s,x-t,f,x),s1=der(1,3*f-s,2*x+t,f,x);
      auto s2=der(2,c-a,i?v+a:a,f,d),s3=der(3,r,s,d,f);
      double g=i?1/(1+v):1;
      A+=g*(s0.first-s1.first-s2.first+s2.second+s3.second-.5*s3.first);
      B+=g*(s1.second-s0.second-.5*s3.first);
   }
   B+=(2*log(max(1.e-14,t)/max(1.e-14,x-t))+log((1-x)*(1+v-x)/(x*x))-double(correction)/double(Q))/x;
 };
 for(int i=0;i<16;i++){
   t=.5*(l+u);
   const double lim=max(0.,min(c,1.-2*x+t));
   const double u1=3*t-1-v,u2=c-t,u3=c-(1+v)/4;
   double al=0.,ar=lim;
   auto g=[&](double y){
     a=y;derivatives();
     if(a>u2){A+=Ncap;if(a<u3)A-=4*L;}
     else if(a<u1)A-=L;
     return A;
   };
   double q=0.;
   if(g(ar)<=0)q=1.-2*x+t<c?1.:0.;
   else if(g(0.)<0){
       for(int j=0;j<14;j++){
         double h=(al+ar)*.5;
         if(g(h)<0)al=h;else ar=h;
       }
       if(al<=u1&&u1<=ar&&u1<=u2){a=u1;q=3.;}
       else if(al<=u2&&u2<=ar){a=u2;q=-1.;}
       else if(al<=u3&&u3<=ar&&u3>=u2){a=u3;q=0.;}
   }
   derivatives();
   double val=B+q*A;
   if(a>u2){val+=(1+q)*Ncap;if(a<u3)val-=q*4*L;}
   else if(a<u1)val+=(3.-q)*L;
   if(val<0)l=t;else u=t;
 }
 auto unit=[](double t){return I(llround(max(0.,min(1.,t))*double(Q)));};
 Plan P{max(I(1),min(Q-1,unit(t/x))),0,0,{}};
 I C[8]={b.v.h+b.c.h,b.v.h+b.c.h,b.v.h+b.c.h,Q-b.x.l,b.c.h,b.c.h,b.c.h,Q+b.v.h-b.x.l};
 I D[8]={b.x.h,b.x.h,Q-b.x.l,b.v.h+b.c.h,b.x.h,b.x.h,Q+b.v.h-b.x.l,b.c.h};
 for(int j=0;j<8;j++){
   I k=I(llround(min(1.e7,max(-1.e7,K[j]))*double(Q)));
   if(C[j])k=min(k,998*Q*Q/(1000*C[j]));
   if(D[j])k=max(k,-998*Q*Q/(1000*D[j]));
   if(j%4>=2)k=max(k,I(0));
   P.k[j]=k;
 }
 // For fixed divergence tilts the multiplier polytope has only
 // one extra cut H-L+V=0. Search the upper envelope along its edges.
 double r=double(P.d)/double(Q);
 double H0=0,J0=0;
 for(int j=0;j<8;j++){
   double C1[]={v+c,v+c,v+c,1-x,c,c,c,1+v-x};
   double D1[]={x,x,1-x,v+c,x,x,1+v-x,c};
   double h=double(P.k[j])/double(Q),mul=j<4?1.:double(Q)/double(Q+b.v.h);
   double f=log1p(h*D1[j])*mul/(j%4==3?2.:1.),g=log1p(-h*C1[j])*mul;
   H0+=f*forms[2*j][5]+g*forms[2*j+1][5];
   J0+=f*forms[2*j][4]+g*forms[2*j+1][4];
 }
 double t0=2*log(r/(1-r))+log((1-x)*(1+v-x)/(x*x))+x*J0-double(correction)/double(Q);
 double low=max(0.,2.-1./x);
 struct Tr{double p,q,A,B;};
 Tr tri[12];int nn=0;
 auto add=[&](double h,double k){
   if(h<-1.e-9||k<-1.e-9||h>L+1.e-9||3*h+k>Ncap+1.e-9)return;
   double w=min(0.,H0-h+k);
   tri[nn++]={h,k,w*(1-2*x)-h*(1+v)-k*c,t0+x*(3*h+k+w)};
 };
 for(double h:{0.,L}){add(h,0.);add(h,Ncap-3*h);add(h,h-H0);}
 add(H0,0.);
 add((Ncap+H0)/4,(Ncap-3*H0)/4);
 double best=-1.e99;
 auto tryplan=[&](int i,int j,double y){
    if(y<0.||y>1.)return;
    auto g=tri[i],h=tri[j];
    double w=g.A+y*(h.A-g.A),b0=g.B+y*(h.B-g.B);
    double z=max(low,min(1.,r-b0/8.));
    double score=w+b0*z+4*(z-r)*(z-r);
    if(score>best){
       best=score;I ub=528*Q*Q/(100*b.x.h);
       P.h=max(I(0),min({I(llround((g.p+y*(h.p-g.p))*1.e10)),204*Q*Q/(100*(Q+b.v.h)),ub/3}));
       P.t=max(I(0),min(I(llround((g.q+y*(h.q-g.q))*1.e10)),ub-3*P.h));
    }
 };
 for(int i=0;i<nn;i++){
    tryplan(i,i,0.);
    for(int j=0;j<i;j++){
      auto g=tri[i],h=tri[j];
      if(abs(h.B-g.B)>1.e-10)tryplan(i,j,(8*(r-(g.A-h.A)/(h.B-g.B))-g.B)/(h.B-g.B));
    }
 }
 return P;
}
I tangent(I x,I y){return -lu(y)+dn((y-x)*Q,y);}
Z skipped=0,early=0,covered=0,split=0;
I least=10000*Q;
const I margin=Q*12/10000; // .0001 per unit directed mass
void cover(Box b,int depth=0){
 auto [i,x]=b.x;auto [j,v]=b.v;auto [k,c]=b.c;
 if ((j+k+Q)*cut>Q*Q){skipped++;return;}
 I l=max(cut,Q*Q/(Q+v+c)),r=min(Q,up(Q*Q,Q+j+k));
 I a=max(cut,Q*(Q+j)/(Q+j+c)),d=min(Q,up(Q*(Q+v),Q+v+k));
 I y=i*Q/(Q+v),z=up(x*Q,Q+j);
 Bill b0=row(l,r,i,x),b1=row(a,d,y,z);
 I g=b0.base+b1.base-margin,pen=b0.u+b1.u;
 if(g+min(I(0),pen)+cost(r,x)+cost(d,z)>=0){early++;return;}
 Plan P=guess(b,pen);
 I t=P.d;test(t>0&&t<Q,"return proposal");
 I xm=(i+x)/2,vm=(j+v)/2;
 I low=0,high=Q;
 if(i){
    low=max(I(0),2*Q-up(Q*Q,i));
    high=Q;
 }
 if(low>high){skipped++;return;}
 test(0<=low&&low<=high&&high<=Q,"return interval");
 I best=10000*Q;
 Lin vals[8];
 for(int m=0;m<8;m++){
    I X=b.x[m&4],V=b.v[m&2],C=b.c[m&1];
    vals[m]=coeff(X,V,C,v,x,P);
    auto p=vals[m];
    I L1=2*ln(t)+2*tangent(X,xm)+ln(Q+V);
    I L0=2*ln(Q-t)+tangent(Q-X,Q-xm)+tangent(Q+V-X,Q+vm-xm)+ln(Q+V)+pen;
    I E=p.A+L0+dn(p.B*X+p.C*V+p.D*C,Q);
    I H=L1-L0+dn(p.J*X,Q);
    I u=max(8*low,min(8*high,8*t-H));
    E+=dn(2*H*u+(u-8*t)*(u-8*t),16*Q);
    E+=cost(r,X)+cost(d,up(X*Q,Q+V));
    best=min(best,E);
 }
 I loss=0; double top=-1.;int axis=-1;
 const double sc=1.+.5*double(v+j+k+c)/double(Q);
 double weights0[3]={1.6,.72/(1+.5*double(j+v)/double(Q))+.18/sc,.83/sc};
 for(int m=0;m<3;m++){
    int h=4>>m;I gap=0;
    for(int q=0;q<8;q++)if(!(q&h)){
       auto u=vals[q],w=vals[q+h];
       gap=max(gap,h==4?w.B-u.B+max(I(0),w.J-u.J):h==2?w.C-u.C:w.D-u.D);
    }
    Iv s=b.axis(m);
    I delta=up(gap*(s.h-s.l),4*Q);
    loss+=delta;
    double size=double(s.h-s.l)/double(Q)*weights0[m]+.14*sqrt(double(delta)/double(Q));
    if(size>top&&s.h-s.l>=2){top=size;axis=m;}
 }
 I w=g+best-loss;
 if(w>=0){least=min(least,w);covered++;return;}
 if(depth>97||axis<0){
    cerr<<"unresolved price "<<double(w)/double(Q)<<" m "<<double(l)/double(Q)<<" n "<<double(a)/double(Q)
        <<" x "<<double(x)/double(Q)<<" d "<<double(t)/double(Q)<<" depth "<<depth<<"\n";
    throw runtime_error("unresolved edge");
 }
 split++;
 Box q=b;auto &s=b.axis(axis);
 I mid=(s.l+s.h)/2;test(s.l<mid&&mid<s.h,"split");
 q.axis(axis).l=mid;s.h=mid;
 cover(b,depth+1);cover(q,depth+1);
}
int main(){
 try{
   prepare();I end=up(Q*Q,cut)-Q;
   cover({{0,Q},{0,end},{0,end}});
   test(covered+skipped+early==split+1,"partition count");
   cout<<"PASS  promoted paths .084, "<<skipped<<" excluded, "<<early
       <<" direct, "<<covered<<" dual, least additional slack / 1e10 "<<Z(least)<<"\n";
   return 0;
 }catch(const exception& e){
   cerr<<"STOP  "<<e.what()<<"  after "<<covered<<" dual leaves\n";return 1;
 }
}
