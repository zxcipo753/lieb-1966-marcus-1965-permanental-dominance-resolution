"""Rational cross-checks at binary64 exponents and reduction boundaries."""
from fractions import Fraction as F
from pathlib import Path
from subprocess import check_output
from functools import lru_cache
from math import factorial
import sys

# This small test is independent of the C++ series and its interval loops.
# The mesh below refers to the significand. Exponentiation of large
# arguments uses repeated squaring of positive enclosures.
@lru_cache(None)
def ln_small(x):
    if not 1<=x<=2: raise ArithmeticError(x)
    z=(x-1)/(x+1)
    n=71
    s=2*sum(z**j/j for j in range(1,n,2))
    return s,s+2*z**n/(n*(1-z*z))

def log(x):
    if x<=0:raise ArithmeticError(x)
    k=x.numerator.bit_length()-x.denominator.bit_length()
    t=x/F(2)**k
    if t<1:k-=1;t*=2
    a,b=ln_small(t)
    c,d=ln_small(F(2))
    return a+min(k*c,k*d),b+max(k*c,k*d)

def exp(x):
    if x<0:
        a,b=exp(-x)
        return 1/b,1/a
    k=0
    while x>F(1,2):
        x/=2;k+=1
    U=1<<160
    # The omitted tail is below twice its first term.
    a=sum(x**i/factorial(i) for i in range(33))
    b=a+2*x**33/factorial(33)
    l=a*U//1;h=-((-b*U)//1)
    for _ in range(k):
        l=l*l//U
        h=-((-h*h)//U)
    return F(l,U),F(h,U)

def audit(path):
    lines=check_output([str(Path(path).resolve())],text=True).splitlines()
    nl=ne=0
    for line in lines:
        kind,*args=line.split()
        x,l,h,*extra=map(lambda u:F(float.fromhex(u)),args)
        if kind=='L':
            nl+=1
            a,b=log(x)
            r,s=extra
            if not 0<=r<=s or not r*r<=x<=s*s:raise ArithmeticError(('sqrt',line))
        elif kind=='E':
            ne+=1
            a,b=exp(x)
        else:raise ArithmeticError(line)
        if not l<=a<=b<=h:raise ArithmeticError(('enclosure',line))
    if (nl,ne)!=(1801+3*129,1201+3*102+240):raise ArithmeticError(('test count',nl,ne))
    print('PASS binary64 boundary samples,',nl,'log and sqrt,',ne,'exp',flush=True)
if __name__=='__main__':audit(sys.argv[1])
