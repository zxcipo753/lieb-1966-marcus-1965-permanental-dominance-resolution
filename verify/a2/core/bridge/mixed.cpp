#include "../profile.hpp"
#include "profiles.hpp"
#include "dual.hpp"
#include <cfenv>
namespace bridge {
using hull::M;
using hull::I;
using hull::angle_price;
using hull::get_prof;
using hull::grid;
using hull::stop;
double loss0(double mu,double p){
 if(!(p>mu))return 0.;
 return (p*ln(Box(p)/mu)-p+mu).h;
}
double psi(double mu,double b,double G){
 if(b>=1.)return loss0(mu,1.);
 Box p=b,u=1.-p;
 return (u+2.*ln(p)+(G+u)*ln(1.+u/G)+loss0(mu,b)).h;
}
struct Parameters {
 const Profile& a;
 bool first;
 double i,m;
 Parameters(const Profile& A,bool f):a(A),first(f){
   i=a.A.l;m=(a.A-fraction(540)-a.eta).l;
   ensure(m>fraction(490).h&&a.Z>=1880,"mixed profile");
 }
};
long long fails=0;
}
#include "mixed_dual.hpp"
int main(int argc,char**argv){
 using namespace bridge;
 ensure(fegetround()==FE_TONEAREST,"rounding mode");
 auto A=getprofiles();
 hull::profile_start();
 int l=36*(grid/1000),r=80*(grid/1000);
 auto P=get_prof({l,stop});ensure(P.g>=up(1.47)&&P.upper<5.,"passive excess");
 M pass[]={{l,r},{r,stop}};
 int i=0;
 for(auto&p:A){
    i++;
    if(argc>1&&i<atoi(argv[1]))continue;
    if(argc>2&&i>atoi(argv[2]))continue;
    ensure(p.ml%20==0&&p.mh%20==0&&grid==50000,"movement intervals");
    M active{p.ml/20,p.mh/20};
    for(auto q:pass)for(bool first:{false,true}){
       Parameters prm(p,first);

       Box Q=p.Q;if(p.H==topQ)Q.h=huge;
       Mix y{first?active:q,first?q:active,{q.l==l?down(.4):0.,1.},{0.,1.},{0.,.87},{0.,rootup(.5)},Q};
       mstart=mnodes;
       if(!divide(prm,MixedTrial{y})){
          printf("failed %d passive %d order %d\n",i,q.l,int(first));fflush(stdout);
          if(++fails>=15)break;
       }
    }
    if(i%30==0){printf("id %d leaves %lld depth %d\n",i,mleaves,mdepth);fflush(stdout);}
    if(fails>=15)break;
 }
 printf("%s mixed %lld leaves %lld nodes depth %d slack %.9g failures %lld cuts",fails?"FAIL":"PASS",mleaves,mnodes,mdepth,mslack,fails);
 for(auto i:mcuts)printf(" %lld",i);puts("");return fails!=0;
}
