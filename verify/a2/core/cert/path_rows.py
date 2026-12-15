"""Integer endpoint checks for promoted paths. Log intervals use verify_transport.py."""
from pathlib import Path
from runpy import run_path
import re
D=Path(__file__).resolve().parent
m=run_path(str(D.parent/'checks/new_a2/verify_transport.py'))
Q,logi=m['Q'],m['logi']
def check(test,msg):
    if not test:raise ArithmeticError(msg)
s=(D/'promote.inc').read_text()
plans=[tuple(map(int,r)) for r in re.findall(r'\{(\d+),(\d+)\}',s.split('plans[][2]={')[1])]
check(len(plans)==58 and plans[:44]==m['PLANS'] and all(345<=b<=540 for b,v in plans[44:]),'auxiliary prices')
for token,a,b in (('ell',-3000,94000),('ret',0,82000)):
    z=[int(i) for i in re.findall(r'-?\d+',s.split(token+'[NM][NX]={')[1].split('};')[0])]
    check(len(z)==294 and min(z)>=a and max(z)<=b,('knot limits',token,len(z)))
def L(u):return u*logi(u) if u else 0
def H(u):return -L(u)-L(Q-u)
# Price errors <= 10 Q units at Q^2 scale. Intervals, not guesses, compare the slopes.
P=sorted((b*(Q//1000),v*(Q//10**6)) for b,v in plans)
R=[(b,(v-b)*Q+2*L(b)) for b,v in P]
def prices(u):
    z=L(u)
    return [(r-L(b-u)-z,b) for b,r in R if b>u]
kappa=3*Q//100000
step=Q//5000
cap=22*Q//100
start=Q//10
gap=100*Q
least=100*Q;testct=0
for l in range(start,Q,step):
    r=l+step
    scores=prices(l)
    v,b=max(scores)
    # All smaller slopes must be beaten strictly, or satisfy the same test.
    b=min(w for t,w in scores if t>=v-25*Q)
    check(b>r,('expiry',l,b))
    s=logi(Q-l)+2-logi(b-r)+kappa
    target=1314*Q//1000-333*(r-start)//100 if r<=cap else 94*Q//100
    gap=min(gap,target-s)
    check(s<=target,('derivative',l,b,s,target))
    v=next(t for t,w in scores if w==b)
    dc=next(t for t,w in prices(r) if w==b)
    M=max(H(l),H(r))
    bound=min(v,dc)-12*Q+3*l*Q//10-M//2
    least=min(least,bound//Q)
    check(bound>=0,('A',l,b))
    testct+=1
tc=H(cap)-max(prices(cap))[0]+kappa*cap+12*Q
cut=84*Q//1000
for x in (0,cut):
    check(tc-1455*Q//1000*(cap-x)-H(x)//2+3*Q<=-275*Q//1000*x,('small',x))
for x in (cut,start):
    check(tc-1115*Q//1000*(cap-x)-H(x)//2+3*Q<=275*Q//1000*x,('middle',x))
for left,right,cap0 in ((50,55,377),(55,84,442)):
    for f0 in (left,right):
        z=f0*Q//100
        check(H(z)//3-2*Q>(Q-z)*cap0*Q//1000+z*5*Q//100,('small neighbour',f0,cap0))
check(347000+59*50000//100<=377000 and 347000+94000<=442000,'two l bounds')
check(logi(2*Q)//3-85*Q//1000>5*Q//100,'lower half')
check(2*(logi(2*Q))//3>442*Q//1000,'upper half')
check((logi(2*Q)+2)//2<347*Q//1000,'half')
print('Promoted paths:',testct,'row intervals, minimum derivative margin',gap,'/',Q)
