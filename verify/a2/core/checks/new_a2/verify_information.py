"""Standalone rational log and entropy tests for the predecessor estimate and row splitting."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import prod
from random import Random

def check(ok, details):
    if not ok:
        raise ArithmeticError(details)

SCALE=10**56
def rawlog(a,b):
    # For 1 <= a/b <= 2 use twice the atanh series at z in [0,1/3].
    check(b<=a<=2*b and b>0,('range',a,b))
    z=SCALE*(a-b)//(a+b)
    if a==b:return 0,0
    u=z
    low=0
    for k in range(1,149,2):
        low+=2*u//k
        u=u*z//SCALE
        u=u*z//SCALE
    # Error in each power is at most 3/SCALE by induction. Tail below 1/SCALE.
    check(18*SCALE<8*149*3**149,'series tail')
    return low,low+2000
L2,U2=rawlog(2,1)
@lru_cache(maxsize=50000)
def logpair(q):
    q=F(q)
    if q<1:
        l,u=logpair(1/q)
        return -u,-l
    a,b=q.numerator,q.denominator
    e=a.bit_length()-b.bit_length()
    if a < (b<<e): e-=1
    l,u=rawlog(a,b<<e)
    return l+e*L2,u+e*U2

class Charge:
    # Exact expressions of the form c + sum(q_r log r) with rational q_r.
    def __init__(self):
        self.c=F(0)
        self.d=Counter()
    def add(self,q,x):
        if q:
            check(x>0,'nonpositive logarithm')
            self.d[F(x)]+=q
    def plus(self,v,sign=1):
        self.c+=sign*v.c
        for r,q in v.d.items():
            self.d[r]+=sign*q
        return self
    def nonnegative(self,name):
        lo=self.c*SCALE
        for r,q in self.d.items():
            if q:
                l,u=logpair(r)
                lo+=q*(l if q>=0 else u)
        if lo<0:
            # Handle exact identities, e.g. zero entropy at a deterministic step.
            from math import gcd
            check(self.c==0,(name,'lower enclosure',lo))
            den=1
            for q in self.d.values():
                den=den*q.denominator//gcd(den,q.denominator)
            # Split common factors by gcd before comparing large powers.
            exps=Counter()
            for r,q in self.d.items():
                exps[r.numerator]+=int(q*den)
                exps[r.denominator]-=int(q*den)
            while True:
                keys=[k for k,q in exps.items() if q and k>1]
                pair=next(((a,b,gcd(a,b)) for a in keys for b in keys if a>b and gcd(a,b)>1),None)
                if pair is None: break
                a,b,g=pair
                A,B=exps.pop(a),exps.pop(b)
                exps[g]+=A+B
                exps[a//g]+=A
                exps[b//g]+=B
            check(not keys,(name,'failed exact identity',keys[:5]))

from math import factorial


def H(c, a, b, mult=1):
    if a:
        c.add(mult*a, F(a+b, a))
    if b:
        c.add(mult*b, F(a+b, b))


def div(c, a, b, x, y, mult=1, plus=False):
    if plus and a*y <= b*x:
        return
    if a:
        c.add(mult*a, F(a*(x+y), x*(a+b)))
    if b:
        c.add(mult*b, F(b*(x+y), y*(a+b)))


def ctwo(c, m, u, p, mul):
    # p times C_m(u/m) multiplied by m/p
    f, v = p-m, m-u
    H(c, u, v, mul/3)
    for a, sign in ((f,1), (p-u,-1), (p-v,-1)):
        if a:
            c.add(mul*sign*a/6, F(a,p))


def channel(rng, n, t):
    a = [rng.randrange(1,18) for _ in range(n)]
    b = [rng.randrange(1,18) for _ in range(n)]
    p = [F(v,sum(a)) for v in a]
    q = [F(v,sum(b)) for v in b]
    C = Charge()
    for x,y in zip(p,q):
        C.add(x*(1-t), x/y)
    for mask in range(1,1 << n):
        size = bin(mask).count('1')
        w = t**(size-1)*(1-t)**(n-size)
        x = sum(p[i] for i in range(n) if (mask >> i) & 1)
        y = sum(q[i] for i in range(n) if (mask >> i) & 1)
        C.add(-w*x,x/y)
    C.nonnegative(('channel',n,t))


def estimate(law, rng):
    n = len(next(iter(law)))
    p = sum(law.values())
    m = [0]*n
    h = [[0]*n for _ in range(n)]
    z = [[0]*n for _ in range(n)]
    dbl = [[0]*n for _ in range(n)]
    main = Charge()
    for pi,w in law.items():
        if not w:
            continue
        main.add(w,F(w,p))
        for i in range(n):
            j = pi[i]
            if j == i:
                for k in range(n):
                    if pi[k] == k:
                        dbl[i][k] += w
            else:
                m[i] += w
                h[i][j] += w
                if pi[j] == i:
                    z[i][j] += w
    for i in range(n):
        M, f = m[i], p-m[i]
        check(f > 0, 'identity present')
        if not M:
            continue
        H(main, M, f, F(1,2))
        # Independent comparison of (36) with the claimed split correction.
        split = Charge()
        H(split, M, f, F(-1,2))
        r = [x for x in h[i] if x]+[f]
        for S in range(1,1 << len(r)):
            k = bin(S).count('1')
            a = sum(x for j,x in enumerate(r) if (S >> j) & 1)
            c = F(factorial(k-1)*factorial(len(r)-k), factorial(len(r)))
            split.add(-c*a, F(a,p))
        # A randomly chosen valid profile with sharp slope segments.
        knot = F(rng.randrange(1,51),100)
        deduction = F(rng.randrange(0,8),100)
        def ell(x):
            return max(F(0),knot-x)/3-deduction
        for j,u in enumerate(h[i]):
            if not u:
                continue
            check(h[j][i] == u, 'reversibility')
            main.add(u, F(M,u))
            share = Charge()
            if 2*u <= M:
                ctwo(share, M, F(M,2), p, F(u,M))
                share.c += u*ell(F(u,M))
            else:
                ctwo(share, M, u, p, F(1))
                ctwo(share, M, F(M,2), p, -F(M-u,M))
                share.c -= (M-u)*ell(F(M-u,M))
            split.plus(share, -1)
            main.plus(share, -1)
            v, delta = z[i][j], dbl[i][j]
            X = u-v
            B, A = f-delta, p-m[j]-delta
            Y, d = M-u-X-A, M-u
            check(min(A,B,X,Y,v,delta)>=0, 'two-site table')
            mult = -F(u, 6*M)
            div(main, B,X, f,u,mult)
            div(main, 3*f-B,3*u-X,f,u,mult)
            div(main, delta,A,f,d,mult,True)
            div(main, X+F(Y,2),B,d,f,mult,True)
            div(main, v,X,u,d,-F(1,6))
        split.nonnegative(('split',m,h,i,knot,deduction))
    main.nonnegative(('information',n,m))
    return sum(sum(x) for x in z), sum(m)


def inv(x):
    v = [0]*len(x)
    for i,j in enumerate(x):
        v[j] = i
    return tuple(v)


def main():
    rng = Random(406151)
    channels = cases = rev = ret = live = 0
    for n in range(2,9):
        for _ in range(11):
            channel(rng,n,F(rng.randint(1,99),100))
            channels += 1
    for n in range(2,9):
        for t in range(24 if n <= 6 else 7):
            law = Counter()
            if t % 2:
                # Prescribe arbitrary reversible masses without a matrix.
                for _ in range(5*n):
                    a = tuple(rng.sample(range(n),n))
                    v = rng.randint(1,127)
                    law[a] += v
                    law[inv(a)] += v
                law[tuple(range(n))] += 10**(t % 10)
                rev += 1
            else:
                d = 1 if t == 0 else (10**6 if t % 8 == 2 else 20)
                W = [[d if i == j else 0 for j in range(n)] for i in range(n)]
                for i in range(n):
                    for j in range(i):
                        a = rng.randint(0,min(20,d))
                        W[i][j] = W[j][i] = a if t % 4 == 0 or a%2 else 0
                for a in permutations(range(n)):
                    v = prod(W[i][j] for i,j in enumerate(a))
                    if v:
                        law[a] = v
            z,m = estimate(law, rng)
            ret += int(z>0)
            live += int(m>z)
            cases += 1
    check(ret and live and rev, 'coverage')
    print('PASS',channels,'posterior channels,',cases,'laws, including',rev,
          'arbitrary inversion-invariant inputs,',ret,'with returns and',live,'with longer cycles')


if __name__ == '__main__':
    main()
