#include "../profile.hpp"
#include <cfenv>
using namespace hull;
using namespace std;
struct Box{M m,n;I a,b,j,o;};
double bound(Box x){
 M m=x.m,n=x.n;
 if(m.l>=n.h)return 20.;
 m.h=min(m.h,n.h);n.l=max(n.l,m.l);
 if(down(m.left()*x.a.l)>up(.1)||down(n.left()*x.b.l)>up(.1))return 20.;
 if(m.left()>.1)x.a.h=min(x.a.h,up(up(.1)/m.left()));
 if(n.left()>.1)x.b.h=min(x.b.h,up(up(.1)/n.left()));
 Profile i=get_prof(m),j=get_prof(n);
 double p=angle_price(i.d,m,x.a),q=angle_price(j.d,n,x.b);
 if(p<-999||q<-999)return -1.e6;
 Orient G=geometry(m,n,x.o,x.j);
 Upper u=endpoint(m,n,x.a,x.b,x.j,G.energy);
 double H=up(up(u.y*u.w)/u.f);
 double h=min(up(1-x.a.l),up(H*n.right())),k=min(up(1-x.b.l),up(H*m.right()));
 p=down(p+coeff(i,G.x,h,x.a));q=down(q+coeff(j,G.y,k,x.b));
 double gap=down(down(.5*down(p+q))-u.price);
 return gap>0?gap:down(gap+bonus(i,j,x.a,x.b,u.w));
}
long long leaves=0,cuts[6]={},nodes=0;
double worst=10;
int depth=0;
void tree(Box x,double v,int level=0){
 nodes++;
 if(v>0){worst=min(worst,v);leaves++;depth=max(depth,level);return;}
 if(level>96||nodes>40000000){
    auto [m,n,a,b,j,o]=x;
    fprintf(stderr,"unresolved %.10g [%d,%d] [%d,%d] a=[%.10g,%.10g] b=[%.10g,%.10g] j=[%.10g,%.10g] o=[%.10g,%.10g] nodes=%lld\n",v,m.l,m.h,n.l,n.h,a.l,a.h,b.l,b.h,j.l,j.h,o.l,o.h,nodes);
    throw runtime_error("box limit");
 }
 double best=-1.e20;
 int chosen=-1;
 Box f=x,g=x;
 double P=0,Q=0;
 for(int i=0;i<6;i++){
    Box a=x,b=x;
    double scale;
    if(i<2){
       M &l=i==0?a.m:a.n,&r=i==0?b.m:b.n;
       if(l.h-l.l<=1)continue;
       scale=(l.h-l.l)/double(stop);
       l.h=r.l=(l.l+l.h)/2;
    }else{
       I &l=i==2?a.a:i==3?a.b:i==4?a.j:a.o, &r=i==2?b.a:i==3?b.b:i==4?b.j:b.o;
       scale=l.h-l.l;
       if(scale<1.e-10)continue;
       l.h=r.l=(l.l+l.h)/2;
    }
    double p=bound(a),q=bound(b);
    // Prefer splits with a good worst child, keep progress if a box straddles a cap.
    double score=min(p,q)+.6*min(.001,max(p,q))+.003*scale;
    if(v< -999)score=(max(p,q)>-999?10.:0.)+scale*(i>=4?.0001:i<2?2:1);
    if(score>best){best=score;chosen=i;f=a;g=b;P=p;Q=q;}
 }
 need(chosen>=0,"no split");
 cuts[chosen]++;
 tree(f,P,level+1);tree(g,Q,level+1);
}
int main(){
 need(fegetround()==FE_TONEAREST,"rounding mode");
 profile_start();
 for(int i=start;i<grid/10;i++){
    M m{i,i+1};
    need(get_prof(m).d>Bmax(m,{1.,1.}),"r=0 price");
 }
 int l=36*(grid/1000),r=80*(grid/1000);
 M sets[2]={{l,r},{r,stop}};
 I elig[2]={{down(.4),1.},{0.,1.}};
 for(int i=0;i<=1;i++)for(int j=i;j<=1;j++){
    Box x{sets[i],sets[j],elig[i],elig[j],{},{}};
    tree(x,bound(x));
    printf("passive bins %d %d  %lld leaves cumulative  depth %d  lower slack %.7g\n",i,j,leaves,depth,worst);
    fflush(stdout);
 }
 printf("PASS passive/passive cuts");for(auto i:cuts)printf(" %lld",i);printf("\n");return 0;
}
