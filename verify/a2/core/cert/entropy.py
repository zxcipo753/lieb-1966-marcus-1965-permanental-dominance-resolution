from fractions import Fraction as Q
from itertools import permutations
from math import factorial as fact, comb
from functools import lru_cache
def require(ok, msg):
    if not ok: raise ArithmeticError(msg)
U=10**44
@lru_cache(None)
def local_log(x):
    require(1<=x<=2, 'log range reduction')
    t=Q(x-1,x+1)
    a,b=t.numerator,t.denominator
    partial=sum((2*U*a**j)//(j*b**j) for j in range(1,101,2))
    require(18*U < 8*101*3**101,'scaled tail below 1')
    return Q(partial,U),Q(partial+51,U)
@lru_cache(None)
def log(x):
    x=Q(x);require(x>0,'positive log argument')
    k=x.numerator.bit_length()-x.denominator.bit_length()
    y=x/Q(2)**k
    if y<1:y*=2;k-=1
    lo,hi=local_log(y);a,b=local_log(Q(2))
    return (lo+k*a,hi+k*b) if k>=0 else (lo+k*b,hi+k*a)
lo=Q(2,3)-Q(4,6)*(log(2)[1]-Q(1,2))+Q(4,24)*log(Q(4,3))[0]+Q(4,120)*log(Q(32,27))[0]
require(lo>Q('.5915'),'splitting constant')
print('PASS  splitting derivative exceeds .5915')
for x in (Q(0),Q(1,2)):
    d=Q('.46')
    def term(t):
        h=Q(1,10)+t*d
        return 1/h+(d-x)*t/h**2
    val=sum(term(Q(i+j+1,6)-Q(1,5)) for i in range(3) for j in range(3))/72
    require(val>Q('.61'),'merging constant')
print('PASS  merging coefficient exceeds .61')
