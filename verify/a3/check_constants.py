#!/usr/bin/env python3
"""Finite rational calculations for the split-cubic flow argument."""
from fractions import Fraction as F
from math import comb, factorial as fac, lcm

def check(ok, label):
    if not ok:
        raise ArithmeticError(label)

def logarithm(x):
    """Lower and upper bounds for ln(x) from the series for atanh."""
    x = F(x)
    if x<1:
        a,b = logarithm(1/x)
        return -b,-a
    z = (x-1)/(x+1)
    n = 36
    a = 2*sum(z**k/k for k in range(1,2*n,2))
    return a,a+2*z**(2*n+1)/((2*n+1)*(1-z*z))

def negative_exp(a):
    check(0<a<1,'exp argument')
    s = sum((-a)**j/fac(j) for j in range(14))
    return s,s+a**14/fac(14)

def radial():
    # c1=.6151 gives c >= .5588. Find the unique stationary point
    # by bracketing the derivative with log(v-1-log v) as variable.
    c1 = F(6151,10000)
    check(27*c1**3 > 36*F(5588,10000)**3,'radial normalization')
    a,b = F(399,100),F(4)
    def values(v):
        lower,upper = logarithm(v)
        y0,y1 = v-1-upper,v-1-lower
        el,eh = negative_exp(1/(3*v))
        lo = F(3,4)*(v-(v-1)*eh)*y0/(v-1)
        hi = F(3,4)*(v-(v-1)*el)*y1/(v-1)
        return y0,y1,lo,hi
    a0,a1,al,ah = values(a)
    b0,b1,bl,bh = values(b)
    check(F(499,1000)<al<ah<F(1,2)<bl<bh<F(501,1000),'stationary point')
    check((b1-a0)/a0<F(1,200),'log width')
    n = 1024
    gam = sum(F(1,j) for j in range(1,n+1))-10*logarithm(2)[0]-F(1,2*(n+1))
    check(gam<F(57722,100000),'Euler constant')
    t = 1/(3*b)
    # E1(t) = -gamma - log(t) + sum (-1)^(k+1) t^k/(k*k!).
    # log(12) is log 3 + log 4 to improve convergence.
    E = -gam+logarithm(3)[0]+logarithm(4)[0]
    E -= sum((-t)**j/(j*fac(j)) for j in range(1,9))
    J = -logarithm(4)[1]+F(3,4)*b*(1-negative_exp(t)[1])+E
    slack = J - (1+logarithm(2*c1*b1)[1])/2
    check(slack>F(3,100000),'radial slack at 4')
    print('Radial support at exponent 3/2 passed. Stationary point in (3.99,4).')

# Polynomials, integer coefficients in ascending order.
def add(a,b):
    c=[0]*max(len(a),len(b))
    for i,u in enumerate(a): c[i]+=u
    for i,u in enumerate(b): c[i]+=u
    return c

def scale(a,c):
    return [v*c for v in a]

def mul(a,b):
    out = [0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            out[i+j]+=u*v
    return out

def power(a,k):
    c=[1]
    for _ in range(k):
        c=mul(c,a)
    return c

def positive_on(a,l,r=None):
    # Substitute (l+r*s)/(1+s) and clear the denominator; on a
    # translated ray use l+s. Each coefficient must be nonnegative.
    n=len(a)-1
    den=lcm(l.denominator,r.denominator if r is not None else 1)
    N=[int(l*den),int(r*den) if r is not None else den]
    D=[den] if r is None else [den,den]
    out=[a[-1]]
    mult=[1]
    for k in range(n-1,-1,-1):
        mult=mul(mult,D)
        out=add(mul(out,N),scale(mult,a[k]))
    check(len(out)==n+1 and min(out)>=0,('polynomial',l,r))

def receiver():
    # Inner products under y^3 exp(-y)/6, with and without a factor y.
    size=12
    poly=[[(-1)**j*comb(i+3,i-j)*(fac(i)//fac(j)) for j in range(i+1)]
          for i in range(size)]
    norms=[fac(i)*fac(i+3)//6 for i in range(size)]
    for i in range(size):
        for j in range(size):
            a=mul(poly[i],poly[j])
            val=sum(w*fac(k+3)//6 for k,w in enumerate(a))
            mom=sum(w*fac(k+4)//6 for k,w in enumerate(a))
            check(val==(norms[i] if i==j else 0),'Gram')
            target=0
            if i==j: target=(2*i+4)*norms[i]
            if abs(i-j)==1: target=-norms[max(i,j)]
            check(mom==target,'multiplication')
    t,u=[1],[0]
    for i in reversed(range(size)):
        t,u=add(mul([2*i+4,3],t),scale(u,-(i+1)*(i+4))),t
    P=add(mul(power([1,1],6),power(scale(u,3000),5)),scale(power(scale(t,983),5),-1))
    for j in range(15):
        positive_on(P,F(j,50),F(j+1,50))
    positive_on(P,F(3,10))
    print('Receiver passed. Dimension',size,'degree',len(P)-1,'on 15 intervals and a ray.')

H=F(2357,10000)
C=F(11,200)
V0=F(18,25)

def low_ratio():
    stack=[(F(0),V0,F(1,3),F(3),0)]
    count=0
    while stack:
        a,b,c,d,level=stack.pop()
        xmax=min(F(1,3),H**2/(a*a*c)) if a else F(1,3)
        left=max(F(2,3),1-F(3,2)*xmax)*(1+1/(3*d))
        right=2*b-(F(3,4)+C*c)*b*b
        if left>=right:
            count+=1
            continue
        check(level<55,('small ratio',a,b,c,d))
        if level%2==0:
            m=(a+b)/2
            stack.extend([(a,m,c,d,level+1),(m,b,c,d,level+1)])
        else:
            m=(c+d)/2
            stack.extend([(a,b,c,m,level+1),(a,b,m,d,level+1)])
    return count

def bernstein(j,n,l,r,i):
    # i-th Bernstein coefficient of x^j on [l,r] in degree n.
    return sum(comb(j,k)*l**(j-k)*(r-l)**k*F(comb(i,k),comb(n,k))
               for k in range(min(i,j)+1))

def cut(coeff):
    # de Casteljau at the midpoint, applied one coordinate at a time.
    a,b=[],[]
    while coeff:
        a.append(coeff[0])
        b.append(coeff[-1])
        coeff=[(x+y)/2 for x,y in zip(coeff,coeff[1:])]
    return a,b[::-1]

def tensor(s):
    # s = h^2, polynomial in v and y after multiplying by 2 v^2 y^2.
    P={(2,2):2,(4,2):2*(F(3,4)+F(12,25)*s),(4,3):2*C,
       (3,2):-4,(2,1):2*(F(1,3)+C*s),(0,1):-3*s,(0,0):-s}
    initial=[[sum(w*bernstein(i,4,V0,F(3),a)*bernstein(j,3,F(1,3),F(3),b)
                  for (i,j),w in P.items()) for b in range(4)] for a in range(5)]
    count=0
    stack=[(initial,0)]
    while stack:
        A,level=stack.pop()
        if all(min(row)>=0 for row in A):
            count+=1
            continue
        check(level<52,'tensor subdivision')
        # Transpose on every iteration so subdivisions alternate.
        left,right=zip(*(cut(row) for row in zip(*A)))
        stack.append((left,level+1))
        stack.append((right,level+1))
    return count

def activity():
    # x,y >= 1/3.
    delta=4*(F(2,9)-F(4,9)*logarithm(F(3,2))[1]-F(1,27))
    check(delta>0,'positive delta')
    check(2-2*H*(F(1,4)+2*C)-F(16,25)*H**3>0,'large monotonicity')
    check(F(4,9)+delta/3>2*H-H**2*((F(3,4)+F(12,25)*H**2)/3+2*C),'large')
    check((F(3,4)+3*C)*V0<1,'small monotonicity')
    check(F(86,100)+F(12,25)*H**2<F(89,100),'activity join')
    check(F(89,100)-F(86,100)+F(89,100)>3*F(12,25)*H**2,'activity increasing')
    print('Matching weight passed. Certified rectangles',low_ratio(),tensor(F(0)),tensor(H**2))

def tails():
    # The code of check_edges.py checks the profile bounds at all knots.
    q=F(1,4096)
    g=F(1,64)/(1-2*q)
    v=g/F(89,100)
    rate=F(2949,2000)*(2/F(89,100)-(F(86,100)+F(12,25)*v*v)/F(89,100)**2)
    check(rate>F(17,10),'small t rate')
    check(F(4,5)*(1-12*q)>F(79,100),'small t matching')
    check(F(3,2)*F(145,1000)<F(22,100),'small t field')
    check((1+F(1,64)**2)/2<F(501,1000),'small t entropy')
    check(F(79,100)-F(22,100)-F(501,1000)-F(1501,64000)>F(1,100),'small t gap')
    # Large t. Both endpoints of the concave sigma expression.
    e=F(9,10)
    check(F(69,100)<logarithm(2)[0]<logarithm(2)[1]<F(7,10),'log 2 bounds')
    for s in (F(1,8), F(9,8)):
        lower=F(3,2)*(e*(1+logarithm(F(55,100)*s/e)[0])-s)-e*logarithm(2)[1]*F(5,11)
        check(lower>-F(27,10),'large t field')
    check(F(35,100)*16*F(69,100)-F(37,10)>F(1,10),'large t gap')
    print('Both tails passed. No bound on the number of packets or ambient dimension.')

if __name__=='__main__':
    radial()
    receiver()
    activity()
    tails()
