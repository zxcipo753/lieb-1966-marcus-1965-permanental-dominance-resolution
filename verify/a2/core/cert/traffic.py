"""Directed integer verification of the entropy bill for promoted paths."""
from runpy import run_path
from pathlib import Path
D=Path(__file__).resolve().parent
z=run_path(str(D/'path_rows.py'))
Q,check,prices,L,H,logi,kappa,P=map(z.get,['Q','check','prices','L','H','logi','kappa','P'])
add=run_path(str(D/'medium.py'))['WIDE']
t=[(b*10**12,c*10**9) for b,c in add]
m=t+[p for p in P if p[0]>=561*Q//1000];u=Q//10000
C=Q//10
def phi(x,r):
    return (r[1]-r[0])*Q+2*L(r[0])-L(r[0]-x)-L(x)
def value(x,r):return H(x)-phi(x,r)+kappa*x
def bill(x):return max(1326*Q//1000,142*Q//100-3*max(0,x-22*Q//100)//2)

def charges():
    # The slope .545 dominates all fourteen auxiliary prices from .20 onward.
    top=next(p for p in m if p[0]==545*Q//1000)
    check(phi(2*C,top)>=max(phi(2*C,p) for p in P if p[0]<top[0])+30*Q,'dominance')
    # p ranges from .10 to .20. For larger p use P8 directly.
    vals=[]
    for j in range(1001):
        p=C+j*u
        vals.append((p,H(p)-max(prices(p))[0]+kappa*p-15*Q))
    # T(p) >= T(r)-1.314(r-p) by P8. T(p)-a*p lower at cell left in this bound.
    least=10**35
    for j in range(2000):
        l=C+j*u;r=l+u
        a=bill(r)-34*Q//100
        check(a>=986*Q//1000,'slope')
        # On [l,r] majorize Tnew by one fixed slope <=1
        v=max((p for p in m if r<p[0]<Q),key=lambda p:phi(l,p))
        bound=max(value(x,v)-a*x for x in (l,r))+15*Q
        t=min(h-a*x-(1314*Q//1000-a)*u for x,h in vals[1:min(j+2,1001)])
        least=min(least,t-bound)
        check(t>=bound,('compressed',j,t-bound))
        if r>=22*Q//100:
            def test_small(x):
                y=H(x)//2-4*Q
                check(bound-34*Q//100*l<=y-275*Q//1000*x-bill(r)*x,('small',j,x))
            for x in (0,84*Q//1000):test_small(x)
            for x in (84*Q//1000,C):
                check(bound<=H(x)//2-4*Q+275*Q//1000*x-a*x,('middle',j,x))
    # Above .30 use the original supports with P8. For p>=.20 use T'<=.986
    r=3*C;a=bill(r)-34*Q//100
    upper=H(r)-max(prices(r))[0]+kappa*r+15*Q-a*r
    check(upper<=min(h-a*x-(1314*Q//1000-a)*u for x,h in vals[1:]),'tail')
    for x in (0,84*Q//1000):
        check(upper-34*Q//100*r<=H(x)//2-4*Q-275*Q//1000*x-bill(r)*x,'small tail')
    for x in (84*Q//1000,C):
        check(upper<=H(x)//2-4*Q+275*Q//1000*x-a*x,'middle tail')
    print('Path charges: 2000 intervals, least margin for compressed rows / Q',least//Q)
def cut():
    # at U=.10 with x,d in [0,1]. C <= .88 + (b(M)-.88)d-2(x-d)^2 <=1.363
    stack=[(0,Q,0,Q)];n=0
    while stack:
        x,X,d,F=stack.pop();v=(x*(Q+d)//Q)//5-C
        extra=2*max(x-F,d-X,0)**2
        if (bill(v)-88*Q//100)*F-extra<=(1363-880)*Q**2//1000:
            n+=1;continue
        l=(x+X)//2;r=(d+F)//2
        check(l>x and r>d,('cut',x,d))
        if X-x>F-d:stack.extend([(x,l,d,F),(l,X,d,F)])
        else:stack.extend([(x,X,d,r),(x,X,r,F)])
    print('Cut reduction:',n,'boxes')
if __name__=='__main__':charges();cut()
