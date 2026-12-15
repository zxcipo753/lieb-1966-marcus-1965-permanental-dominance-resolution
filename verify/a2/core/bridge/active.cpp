#include "profiles.hpp"
#include "dual.hpp"
#include <chrono>
#include <cfenv>
namespace bridge {
double loss(double mu,double p){
 if(!(p>mu))return 0.;
 return (p*ln(Box(p)/mu)-p+mu).h;
}
double Aupper(double t,int k){
 // A_k(1/t) is increasing in t, with limit 1/k.
 double u=up(t*t);if(k==3)u=up(u*t);
 double v=up(up(1.+.5*u)/k);
 if(u<1.e-7)return v;
 return min(v,up(up(up(1.+u)*logup(up(1.+u)))/down(k*u)));
}
double meanA(double t,double d){
 double a=Aupper(t,2),b=Aupper(t,3);
 return up(up(d*a)+up(up(1.-d)*b));
}
double contactTau(double m,double p){
 return up(rootup(m)/down(2.*down(p*rootdn(down(1.-up(3.125*m))))));
}
inline bool trim(Box& w,Box q){w={max(w.l,q.l),min(w.h,q.h)};return w.l<=w.h;}
inline Box product(Box a,Box b){
 double l=positive(down(a.l*b.l)),h=a.h>=huge||b.h>=huge?huge:min(huge,up(a.h*b.h));
 return {l,h};
}
struct Params{
 double eta,p2;
 Box q,Q;
 bool orient(Box m,Box &x,Box allowed){
   Box t=rt(m);Q=x;
   q=product(Q,t);
   if(!trim(q,allowed))return false;
   if(!trim(Q,positive_ratio(q,t)))return false;
   x=Q;p2=max(.5,down(1.-up(q.h*q.h)));
   return true;
 }
};
struct Cell{
 Box m,M,q,p,x,j,v;
 Box* get(int i){return i==0?&m:i==1?&M:i==2?&q:i==3?&p:i==4?&x:i==5?&j:&v;}
};
struct Edge {
 const Profile &i,&j;
 double k[4],price,cap,base,mi,mj;
 Edge(const Profile& a,const Profile& b):i(a),j(b){
   // Rates in the dual are lower bounds.
   auto f=[](int x){return x==0?0.:fraction(x).l;};
   auto g=[&](int x,int y){return f(a.R[x])*f(b.R[y]);};
   k[0]=positive(down(down(g(0,2))+down(g(2,0))));
   k[1]=positive(down(g(0,1)));k[2]=positive(down(g(1,0)));
   k[3]=positive(down(down(g(3,4))+down(g(4,3))));
   cap=min(i.xi.l,j.xi.l);
   price=(-i.c-j.c+i.eta+j.eta).h;
   base=rt(i.z*j.z).l;
   mi=(i.A-fraction(540)-i.eta).l;mj=(j.A-fraction(540)-j.eta).l;
 }
 Cell initial()const{
   Box p=i.Q,q=j.Q;
   if(i.H==topQ)p.h=huge;
   if(j.H==topQ)q.h=huge;
   return {i.m,j.m,p,q,{0.,.71},{0.,1.},{0.,2.5}};
 }
 double demand(double f,double X,Box v)const{
   double R=up(f+up(v.h*X)),r=down(f+down(v.l*X));
   double t=up(v.h/down(f+down(v.h*X)));
   double d=min(1.,up(f/r));
   double b=positive(down(base*positive(down(v.l/up(f+up(v.l*X))))));
   double w=min(1.,b);
   if(w>min(mi,mj)){
      double a=0.,h=w;
      for(int u=0;u<12;u++){
         double t=(a+h)*.5;
         if(t*t*max(1.,t/mi)*max(1.,t/mj)<=b*b)a=t;else h=t;
      }
      w=a;
   }
   double fee=w<=0.?0.:w==b?b:(w*(1.+ln(Box(b)/w))).l;
   double N=up(up(up(2.*meanA(t,d)+price)+up(loss(mi,w)+loss(mj,w)))-down(2.*fee));
   if(N<=0.)return N;
   double n=N<=cap?N:up(cap*expup(up(up(N/cap)-1.)));
   return up(R*n);
 }
};
struct Calculation{
 Cell z;
 Duel D;
 double mass=0.,tested=0.,X=0.;
 Duel::Shot shot;
 bool exclude=false;
 bool normalize(){
   auto&m=z.m;auto&M=z.M;auto&v=z.v;auto&x=z.x;auto&j=z.j;
   for(int k=0;k<2;k++){
     m.h=min(m.h,M.h);M.l=max(M.l,m.l);
     if(m.h<m.l||M.h<M.l)return false;
     auto f0=down(down(1.-M.h)-up(up(1.-j.l)*m.h));
     j.l=max(j.l,down(down(x.l*x.l)*f0));
     if(j.l>j.h)return false;
     auto d=down(down(down(1.-m.h)-up(2.125*M.h))+down(down(2.125*j.l)*m.l));
     x.h=min({x.h,rootup(up(1./down(3.*d))),rootup(up(j.h/f0))});
     if(x.l>x.h||x.h<=0.)return false;
     if(!trim(M,sq(x*v)))return false;
     Box b=rt(M);
     if(!trim(x,positive_ratio(b,v)))return false;
     if(!trim(v,positive_ratio(b,x)))return false;
   }
   return true;
 }
 bool build(const Edge&e){
   if(!normalize())return false;
   auto&m=z.m;auto&M=z.M;auto&j=z.j;auto&v=z.v;auto&x=z.x;
   Params a,b;
   if(!a.orient(m,z.q,e.i.q)||!b.orient(M,z.p,e.j.q))return false;
   Box f=1.-M-(1.-j)*m;
   Box r=min2(1.,positive_ratio(m,M));
   Box sqx=sq(x);
   Box E=1.-m-2.125*M+2.125*j*m;
   Box dx=rt(M)*x;
   double h=positive(down(sqx.l*f.l));
   if(h>j.h)return false;
   double l=rootup(up(up(1.-j.l)*up(1.-down(j.l*r.l))));
   if(dx.l>0.)l=min(l,up(up(j.h-h)/(2*dx.l)));
   double w=positive((1.+Box(r.l)).l);
   X=min(l,up(up(1.-down(.5*w*h))/down(1.+down(w*dx.l))));
   mass=e.demand(f.h,X,v);
   if(mass<=0.){tested=positive(-mass);return false;}
   Box tm=rt(m),tM=rt(M);
   Box p=rt(Box(a.p2,min(1.,up(1.-down(a.q.l*a.q.l)))));
   Box q=rt(Box(b.p2,min(1.,up(1.-down(b.q.l*b.q.l)))));
   D.b[0]=positive_ratio(p*q,x*tm);
   D.b[1]=positive_ratio(product(p,b.Q),x*rt(r));
   if(!trim(D.b[1],positive_ratio(p*b.q,x*tm)))return false;
   D.b[2]=positive_ratio(product(q,a.Q),x);
   D.b[3]=product(product(a.Q,b.Q),v);
   if(!trim(D.b[3],positive_ratio(product(a.Q,b.q),x)))return false;
   if(!trim(D.b[3],positive_ratio(product(a.q,b.Q),x*rt(r))))return false;
   for(int k=0;k<4;k++)D.k[k]=e.k[k];
   D.ti=contactTau(m.h,a.p2);D.tj=contactTau(M.h,b.p2);
   D.fi=positive(down(e.i.eta.l/sqx.h));
   D.fj=positive(down(e.j.eta.l/up(sqx.h*r.h)));
   D.D=sqx.l>1.e-50?up(up(1./down(sqx.l*E.l))-1.):huge;
   ensure(D.ti<1.&&D.tj<1.&&D.D>=0.&&mass<1.e6,"edge setup");
   return true;
 }
 bool check(const Edge&e,int steps=6){
   if(!build(e)){exclude=true;return true;}
   shot=D.propose(mass,steps);
   if(shot.value>mass){
     double g=down(D.bound(shot.l,shot.n)-mass);
     if(g>0.){tested=g;return true;}
   }
   tested=shot.value-mass;
   return false;
 }
};
struct Count{
 long long pairs=0,nodes=0,leaves=0,excl=0,lp=0,tests=0,failed=0,cut[7]={};
 double slack=1.e8;
 int depth=0;
 void print(){
    printf("pairs %lld nodes %lld leaves %lld exclusions %lld priced %lld depth %d slack %.8g tests %lld failed %lld cuts",pairs,nodes,leaves,excl,lp,depth,slack,tests,failed);
    for(auto k:cut)printf(" %lld",k);puts("");fflush(stdout);
 }
} countAA;
struct Tree{
 Edge e;
 long long base;
 int a,b;
 Tree(const Profile&i,const Profile&j,int l,int r):e(i,j),base(countAA.nodes),a(l),b(r){}
 bool visit(Calculation y,int d=0,bool good=false){
   auto& C=countAA;
   C.nodes++;C.depth=max(C.depth,d);
   if(good||(C.tests++,y.check(e,d>=25?10:6))){
      C.leaves++;
      if(y.exclude)C.excl++;
      else {C.lp++;C.slack=min(C.slack,y.tested);}
      return true;
   }
   Cell c=y.z;
   if(d>=63||C.nodes-base>=150000){
      printf("unresolved %d %d at depth %d nodes %lld demand %.9g price %.9g dual %.9g %.9g X %.7g\n",a,b,d,C.nodes-base,y.mass,y.shot.value,y.shot.l,y.shot.n,y.X);
      for(int l=0;l<7;l++){auto v=*c.get(l);printf(" %.9g,%.9g",v.l,v.h);}puts("");
      for(int k=0;k<4;k++)printf(" [%.6g,%.6g]k%.6g",y.D.b[k].l,y.D.b[k].h,y.D.k[k]);
      printf(" D %.9g ti %.7g tj %.7g fi %.7g fj %.7g\n",y.D.D,y.D.ti,y.D.tj,y.D.fi,y.D.fj);
      fflush(stdout);C.failed++;return false;
   }
   auto rel=[](Box x,double s){return x.h>=huge?0.:x.gap()/max(s,x.h);};
   double w[]={rel(c.m,.001)*.7,rel(c.M,.001)*.87,rel(c.q,.32),rel(c.p,.32),rel(c.x,.12)*2.1,c.j.gap()*.39,c.v.gap()*1.1};
   // Try promising splits, using the two child objectives only for guidance.
   int which=-1;double opt=-1.e90;
   Calculation A{},B{};bool l=false,r=false;
   double wmax=*max_element(w,w+7);
   for(int k=0;k<7;k++){
      auto a0=*c.get(k);
      if(w[k]<.034*wmax||a0.gap()<=1.e-10||a0.h>=huge)continue;
      Calculation L{c},R{c};
      double split=a0.mid();
      if(k==5&&c.j.h>c.j.l+.12){
        double z=c.x.mid(),f=1.-c.M.mid()-.5*c.m.mid();
        split=max(a0.l+.2*a0.gap(),min(a0.h-.2*a0.gap(),z*z*f+1.2*z*sqrt(c.M.mid())));
      }
      L.z.get(k)->h=split;R.z.get(k)->l=split;
      C.tests+=2;
      bool u=L.check(e,4),v=R.check(e,4);
      double p=u?.01:L.tested/(1.+L.mass),q=v?.01:R.tested/(1.+R.mass);
      double score=min(p,q)+.45*max(p,q)+.004*w[k];
      if(u&&v||score>opt){opt=score;which=k;A=L;B=R;l=u;r=v;}
      if(u&&v)break;
   }
   ensure(which>=0,"split AA");
   C.cut[which]++;
   return visit(A,d+1,l)&&visit(B,d+1,r);
 }
 bool run(){
   countAA.pairs++;
   return visit(Calculation{e.initial()});
 }
};
}
int main(int argc,char**argv){
 using namespace bridge;
 ensure(fegetround()==FE_TONEAREST,"rounding mode");
 auto P=getprofiles();
 for(auto&p:P){
   double u=(p.A-fraction(540)-p.eta).l;
   ensure(p.Z>=1880&&p.C<=0&&p.X>=600&&u>fraction(490).h&&((p.A-p.eta-loss(u,1.)).l>fraction(816).h),"row limits");
 }
 ensure(up(meanA(.7143,.2858)+logup(1.40001))<fraction(810).l,"small contact");
 int n=P.size();
 for(int i=0;i<n;i++){
   if(argc>1&&i+1<atoi(argv[1]))continue;
   if(argc>2&&i+1>atoi(argv[2]))continue;
   long long start=countAA.nodes;
   for(int j=0;j<n;j++){
     if(P[i].ml>=P[j].mh)continue;
     if(argc>3&&j+1<atoi(argv[3]))continue;
     if(argc>4&&j+1>atoi(argv[4]))continue;
     Tree t(P[i],P[j],i+1,j+1);
     t.run();
     if(countAA.failed>=15)break;
   }
   if(i%10==0||argc>1){printf("id %d work %lld ",i+1,countAA.nodes-start);countAA.print();}
   if(countAA.failed>=15)break;
 }
 printf("%s active/active ",countAA.failed?"FAIL":"PASS");countAA.print();return countAA.failed!=0;
}
