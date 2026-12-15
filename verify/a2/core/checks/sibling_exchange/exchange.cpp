// Binary quotient test. All bounds are integer dyadics.
// Compile with -std=c++17 -O3 -fsanitize=signed-integer-overflow -fno-sanitize-recover=all
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <limits>
using namespace std;
using i64=int64_t;
using wide=__int128_t;
constexpr int N=40;
constexpr i64 S=i64(1)<<N;
constexpr i64 hi=numeric_limits<i64>::max();
constexpr i64 lo=-hi;
i64 small(wide a){ assert(lo<=a && a<=hi);return (i64)a;}
i64 down(wide a,i64 b){assert(b>0);return small(a/b-(a%b<0));}
i64 up(wide a,i64 b){return -down(-a,b);}
struct I {
 i64 l,h;
 I(int a=0):l(S*a),h(S*a){}
 I(i64 a,i64 b):l(a),h(b){assert(a<=b);}
 I operator-() const {return I(-h,-l);}
 double low()const{return double(l)/S;} double high()const{return double(h)/S;}
};
I pt(i64 a){return I(a,a);}
I operator+(I a,I b){return I(a.l+b.l,a.h+b.h);}
I operator-(I a,I b){return a+-b;}
I operator*(I a,I b){
 wide p=wide(a.l)*b.l,q=wide(a.h)*b.l,r=wide(a.l)*b.h,s=wide(a.h)*b.h;
 return I(down(min({p,q,r,s}),S),up(max({p,q,r,s}),S));
}
I operator/(I a,I b){
 assert(b.l>0);
 return I(down(wide(a.l)*S,a.l<0?b.l:b.h),up(wide(a.h)*S,a.h>0?b.l:b.h));
}
I sq(I a){I b=a*a;return I(max(i64(0),b.l),b.h);}
I pos(I a){return I(max(i64(0),a.l),max(i64(0),a.h));}
i64 root(i64 a){
 assert(a>=0);
 wide t=wide(a)*S;
 i64 x=(i64)sqrt((double)t);
 while(wide(x)*x>t)--x;
 while(wide(x+1)*(x+1)<=t)++x;
 assert(wide(x)*x<=t&&wide(x+1)*(x+1)>t);
 return x;
}
I sr(I a){return I(root(a.l),root(a.h)+1);}
// F(s) = atanh(sqrt(s))/sqrt(s), G(s)=(F(s)-1)/s, increasing.
// At s <= 1/4, remainder after 21 terms in G is bounded by one ulp.
I G(I s){
 assert(0<=s.l && s.h<=S);
 if(s.h>S/4){
    if(s.l!=s.h)return I(G(pt(s.l)).l,G(pt(s.h)).h);
    if(s.h==S)return I(G(pt(S-1)).l,20*S); // truncation, see text
    I d=1+sr(1-s);
    I w=s/sq(d);
    return (2*(1+w*G(w))/d-1)/s;
 }
 I a=I(0,1);
 // G=1/3+s/5+...+s^20/43+s^21*(1/45+s/47+...)
 // Last parenthesis lies in [0,1]. Avoid accumulating an unscaled tail.
 a=I(0,S);
 for(int j=20;j>=0;--j)a=s*a+I(1)/(2*j+3);
 return a;
}
long long cnt[50]={},reasons[20]={};
int mx=0;
int cubic(I p,I q,I a,I b) {
 // Lower polynomial p+q z+a z^2+b z^3 on the nonnegative axis.
 if(p.l<0||b.l<0)return 0;
 if(q.l>=0&&a.l>=0)return 1;
 if(!b.l)return 0;
 i64 den=max({abs(p.l),abs(q.l),abs(a.l),b.l});
 p=pt(p.l)/pt(den);q=pt(q.l)/pt(den);
 a=pt(a.l)/pt(den);b=pt(b.l)/pt(den);
 I disc=sq(a)-3*b*q;
 if(disc.h<=0)return 1;
 I R=27*sq(b)*p-9*a*b*q+2*sq(a)*a;
 return R.l>=0&&sq(R).l>= (4*sq(pos(disc))*pos(disc)).h;
}
int check(I v,I r,bool one){
 I c=I(9)/8;
 I R=sq(r),t2=sq(v)*R;
 if((t2*5).l>4*S || (!one && (2*v-1-t2).l>0))return 1;
 t2=I(t2.l,min(t2.h,(4*S+4)/5));
 I Z=1-t2,F=1+t2;
 I u=0,L=1;
 if(!one){
    I gt=G(t2);
    u=pos((G(R)-sq(v)*gt)/(1+t2*gt));
    L=1+R*u;
    if(L.l>=6*S||L.h<2*v.l)return 1;
    L=I(max(L.l,2*v.l),min(L.h,6*S));
    if(R.l>0)u=I(u.l,min(u.h,((L-1)/R).h));
 }
 I ll=2*v*L/F;
 I l=R*ll;
 if((c*l).l>=S)return 1;
 I a=u/(1+v), A=1+R*a,B=(L+v)/(1+v*R),C=R*B;
 I X=L*(1-v)/Z,x=R*X;
 I Y=(u*(1-v*R)-v+sq(v))/Z,y=1+R*Y;
 I lx=pos(X-a),ly=pos(B-X),gamma=1-C-A+2*y;
 I vx=pos((L-v)*(L-2*v*x)/Z+X*(1-x)),vy=pos((L-v)*(L-2*v*y)/Z-y*Y);
 I B2=l+4*Z/F,B1=l+2*Z/F;
 I K=4*c*Z/F,b=(1+B2)*c-1,bk=c*(l+1)-1;
 I T=L*(L-v)/2,H=K/(b+bk*R*T);
 I rho1=c*ll+bk*H*T;
 I rho=R*rho1-1;
 I half=I(1)/2, g=I(1)/4, j=1+g;
 I hx1=H*X-lx,hy1=-ly-H*X;
 I hx=half+R*hx1,hy=half+R*hy1;
 I d=lx+ly+2*(vx+H*R*sq(X))/b+4*v*R*vy/(((1+B1)*c-1)*F);
 I D=1+R*d;
 I w=B1*c-1;
 if(w.l<=0)return -1;
 I xx=a+rho1, yy=B+v*rho, xx1=C+w, yy1=A+v*w;
 I q0=xx*yy,q1=R*xx*yy1+xx1*yy-sq(A+r*B),q2=R*xx1*yy1;
 if(xx.l<0||yy.l<0||q2.l<0||(q1.l<0&&sq(q1).h>(4*q0*q2).l))return -7;
 I h=(a+rho1*j+(hx1+R*sq(hx1)-d*g)/D);
 I h1=C+w*j;
 I l0=B+v*(rho*j+sq(hy)/D);
 I l1=A+w*v*j;
 I b0=rho1*g+(half*(hx1+hy1)+R*hx1*hy1-d*g)/D,b1=w*g;
 I k0=a+v*B+rho1*F-sq(v);
 I k1=C+v*R*A+w*F+v*R*sq(gamma)/D;
 if(h.l<=0||l0.l<=0||k0.l<=0)return -2;
 I d0=h*l0-v*R*sq(b0);
 if(d0.l<=0)return -3;
 I d1=R*h*l1+h1*l0-2*v*R*b0*b1;
 I d2=h1*l1-v*sq(b1);
 if(d2.l<=0)return -4;
 for(int s:{-1,1}){
    I P=-A-s*r*B+hx*gamma/D,Q=s*A+r*B+v*r*hy*gamma/D;
    I e0=v*sq(P)*l0+sq(Q)*h-2*v*r*b0*P*Q;
    I e1=v*R*sq(P)*l1+sq(Q)*h1-2*v*r*b1*P*Q;
    I p=k0*d0,q=k0*d1+k1*d0-e0,m=R*k0*d2+k1*d1-e1,n=R*k1*d2;
    if(!cubic(p,q,m,n))return s==-1?-5:-6;
 }
 return 2;
}
void branch(I v,I r,bool one,int depth){
 assert(depth<49);++cnt[depth];mx=max(mx,depth);
 int res=check(v,r,one);
 if(res>0){++reasons[res+8];return;}
 ++reasons[-res];
 if(depth>36 || r.l==r.h){
    fprintf(stderr,"FAIL %d v=%.12g .. %.12g r=%.12g .. %.12g depth %d\n",res,v.low(),v.high(),r.low(),r.high(),depth);abort();
 }
 i64 mid=(r.l+r.h)/2;
 if(one){
    branch(v,I(r.l,mid),one,depth+1);branch(v,I(mid,r.h),one,depth+1);return;
 }
 // Bisect the wider axis in natural coordinates. Near r=1 the horizontal
 // scale is 1-r, so give r priority there.
 if((v.h-v.l)*(wide(S-r.l)) > wide(r.h-r.l)*S){
    mid=(v.l+v.h)/2;
    branch(I(v.l,mid),r,one,depth+1);branch(I(mid,v.h),r,one,depth+1);
 }else{
    branch(v,I(r.l,mid),one,depth+1);branch(v,I(mid,r.h),one,depth+1);
 }
}
int main(){
 static_assert(sizeof(wide)==16);
 static_assert(numeric_limits<i64>::digits==63);
 for(int i=0;i<16;++i){
  I r(S*i/16,S*(i+1)/16);
  branch(1,r,true,0);
  for(int j=0;j<16;++j)branch(I(S*j/16,S*(j+1)/16),r,false,0);
 }
 printf("PASS excluded %lld certified %lld maxdepth %d\n",reasons[9],reasons[10],mx);
 for(int i=1;i<=7;++i)printf("split %d %lld\n",i,reasons[i]);
}
