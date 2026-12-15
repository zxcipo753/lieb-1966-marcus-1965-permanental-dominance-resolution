// Rational check of the charge for a large fraction of path traffic.
#include <cstdio>
#include <cstdint>
#include <stdexcept>
#include <algorithm>
using namespace std;
using ll=long long;
using Int=__int128_t;
constexpr ll Q=1000000;
struct R {ll lo,hi;};
ll boxes=0,impossible=0;
void test(ll target,ll A,R M,R X,R D,R m,int level=0) {
 // Scale Q. The cut charge is .88+(beta(M)-.88)d-2(d-x)^2.
 ll beta=max(1326000LL,1420000LL-3*max(0LL,M.lo-220000)/2);
 ll gap=max({0LL,X.lo-D.hi,D.lo-X.hi});
 if((beta-880000)*D.hi-2*gap*gap<=(target-880000)*Q){++boxes;return;}
 // g=f/(1-m) >= 1 - M/(1-m) + m alpha x(2-d)/(1-m).
 // 3 alpha x d (17g-9)<=8g.  Use the lower g for this exclusion.
 // floor gQ by using (1-m_high) in the negative term, (1-m_low) in the positive.
 ll g=Q-1-M.hi*Q/(Q-m.hi)+Int(m.lo)*A*X.lo*(2*Q-D.hi)/(Int(Q-m.lo)*Q*Q);
 if(g>0&&3*Int(A)*X.lo*D.lo*(17*g-9*Q)>8*Int(g)*Q*Q*Q){
   ++boxes;++impossible;return;
 }
 R* best=&X;
 for(R* r:{&D,&M,&m})if(r->hi-r->lo>best->hi-best->lo)best=r;
 ll a=best->lo,b=best->hi,c=(a+b)/2;
 if(c<=a||level>90)throw runtime_error("unresolved path cell");
 best->hi=c;test(target,A,M,X,D,m,level+1);
 best->hi=b;best->lo=c;test(target,A,M,X,D,m,level+1);
}
int main(){
 for(auto p:{R{600000,1390000},R{650000,1365000},R{700000,1350000},R{770000,1330000}}){
   boxes=impossible=0;test(p.hi,p.lo,{100000,283000},{0,Q},{0,Q},{0,100000});
   printf("PASS path fraction >= %lld/%lld, price <= %lld/%lld, %lld cells (%lld excluded)\n",p.lo,Q,p.hi,Q,boxes,impossible);
 }
}
