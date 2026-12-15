#pragma once
#include "numeric.hpp"
#include <fstream>
#include <string>
#include <cfenv>
namespace bridge {
constexpr int topQ=1000000000;
struct Profile {
 int ml,mh,L,H,Z,E,X,C;
 int R[5];
 int trade,boost,lo,hi;
 Box m,Q,q,z,eta,xi,c,A;
 double rate[5];
 void init(){
   m={max(0.,fraction(ml,1000000).l),fraction(mh,1000000).h};
   Q={positive(fraction(L).l),fraction(H).h};
   q={positive(fraction(lo).l),min(fraction(hi).h,rootup(.5))};
   z=fraction(Z);eta=fraction(E);xi=fraction(X);c=fraction(C);
   A=c+1+ln(z);
   ensure(ml>=0 && mh>ml && mh<=80000 && 0<=L && L<H && H<=topQ && 0<=lo &&lo<hi&&hi<=708,"range");
   ensure(Z>=1880&&Z<=2400&&X>=600&&4*xi.h*m.h<1.-1.e-5&&E>=0&&C<=0&&(A-fraction(540)-eta).l>fraction(490).h,"site");
   ensure(ml==0 ? mh==1000 : ml>=1000&&(mh<=36000||ml>=36000),"movement partition");
   if(!ml)ensure(H<=5200||(L==5200&&H==topQ),"small partition");
   if(ml)ensure(lo==0&&hi==708,"independent q interval");
   ensure(q.l<=q.h,"empty q interval");
   for(int i=0;i<5;i++){
     ensure(R[i]>=0,"matching rate");
     rate[i]=R[i]?fraction(R[i]).h:0.;
   }
 }
};
inline vector<Profile> getprofiles(const char* path="core/bridge/profiles.dat"){
 ensure(std::fegetround()==FE_TONEAREST,"rounding mode");
 ifstream f(path);ensure(bool(f),"missing profiles");
 int m=0,M=0,Q=0,q=0,Q2=0;
 vector<Profile> V;Profile p;
 while(f>>p.ml){
   f>>p.mh>>p.L>>p.H>>p.Z>>p.E>>p.X>>p.C;
   for(int &w:p.R)f>>w;
   f>>p.trade>>p.boost>>p.lo>>p.hi;
   ensure(bool(f),"missing entry");p.init();
   if(!Q&&!q)M=p.mh;
   if(!q)Q2=p.H;
   ensure(m==p.ml&&M==p.mh&&Q==p.L&&Q2==p.H&&q==p.lo,"partition");
   q=p.hi;
   if(q==708){
      q=0;Q=Q2;
      if(Q==topQ){Q=0;m=M;}
   }
   V.push_back(p);
 }
 ensure(f.eof()&&m==80000&&Q==0&&q==0,"incomplete partition");
 return V;
}
}
