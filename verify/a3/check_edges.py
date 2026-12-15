#!/usr/bin/env python3
"""Exact integer enclosure of the three scalar edge comparisons.

Bounds are integers divided by S. Trial choices and subdivisions are
also deterministic integer calculations. The proof tests the admissibility
of each trial and the two inequalities on every retained box.
"""
from math import isqrt
from functools import lru_cache
from typing import NamedTuple

BITS = 52
S = 1 << BITS
TAU = 29*S//64
CREDIT = 19*S//64
MARGIN = S//1024
LOW, MIXED, HIGH = range(3)


def check(ok, item):
    if not ok:
        raise ArithmeticError(item)


def mul(a, b):
    return (a*b) // S


def mup(a, b):
    return -((-a*b) // S)


def div(a, b):
    if b <= 0:
        raise ArithmeticError("nonpositive lower divisor")
    return a*S // b


def dup(a, b):
    if b <= 0:
        raise ArithmeticError("nonpositive upper divisor")
    return -((-a*S) // b)


def rt(a):
    return isqrt(a*S)


def rup(a):
    return isqrt(a*S)+1


# log(x/y) with y <= x <= 2y. Even the upper endpoint is allowed here.
# z = (x-y)/(x+y). Evaluate 2*atanh(z) outwards by Horner's rule.
# The tail after degree 33 is positive and < 1/S.
ODDS = [(S//j, (S+j-1)//j) for j in range(33, 0, -2)]
check(2*9*S < 8*35*3**35, 'log series tail')


def reduced_log(x, y):
    a, b = div(x-y, x+y), dup(x-y, x+y)
    aa, bb = mul(a,a), mup(b,b)
    lo = hi = 0
    for u, v in ODDS:
        lo = u + (aa*lo)//S
        hi = v - (-bb*hi)//S
    return mul(2*a, lo), mup(2*b, hi)+1


LN2L, LN2U = reduced_log(2, 1)


@lru_cache(maxsize=32768)
def logs(x):
    if x <= 0:
        raise ArithmeticError("nonpositive log argument")
    n = x.bit_length()-1
    k = n-BITS
    a, b = reduced_log(x, 1 << n)
    if k < 0:
        return a+k*LN2U, b+k*LN2L
    return a+k*LN2L, b+k*LN2U


def ld(a):
    return logs(a)[0]


def lu(a):
    return logs(a)[1]


def xl(a):
    return mul(a, ld(a)) if a else 0


def xu(a):
    return mup(a, lu(a)) if a else 0


LNC = ld(div(5588,10000))

# Linear interpolation at the following knots. Entries here have denominator
# 4096, including the knots. The discount is min(.97,.56+1.2p).
GRID = (0,4,41,164,307,410,614,819,1024,1229,1434,1638,2048,2458,2867,3277,3686,4096)
SV = (532,778,1065,1597,2007,2212,2540,2949,3195,3359,3645,3973,4178,4137,4055,3809,3523,3441)
MV = (0,20,193,651,950,1085,1135,1147,1147,1102,999,877,655,451,279,139,74,6)
P = tuple(i*(S//4096) for i in GRID)
SIGMA = tuple(i*(S//4096) for i in SV)
MATCH = tuple(i*(S//4096) for i in MV)
check(len(P) == len(SIGMA) == len(MATCH) == 18, 'profile sizes')
check(P[0] == MATCH[0] == 0 and P[-1] == S, 'endpoints')
check(P[1]==4*S//4096 and MATCH[1]==5*P[1], 'small t matching profile')
check(max(4*SV[0],3*SV[0]+SV[1])*1000 < 4*4096*145, 'small t field profile')
for j in range(len(P)):
    check(S//8 <= SIGMA[j] <= 9*S//8, 'sigma')
    check(0 <= MATCH[j] < S//2 and 20*MATCH[j] <= 10*S-9*P[j], 'matching cap')
    if j:
        check(P[j-1] < P[j] and MATCH[j] > 0, 'positive')
        check(MATCH[j]*P[j-1] <= MATCH[j-1]*P[j], 'M(p)/p must decrease')


class Vertex(NamedTuple):
    a: int
    b: int
    sl: int
    sh: int
    ml: int
    mh: int
    dl: int
    dh: int
    k: int


def interpolate(x, v, i):
    # Returns floor on the selected linear segment.
    return v[i-1]+(v[i]-v[i-1])*(x-P[i-1])//(P[i]-P[i-1])


@lru_cache(maxsize=8192)
def vertex(a, b):
    check(0 <= a <= b <= S and b > 0, 'vertex')
    i = 1
    while P[i] < a:
        i += 1
    j = i
    while P[j] < b:
        j += 1
    sig = (interpolate(a, SIGMA, i), interpolate(b, SIGMA, j)) + SIGMA[i:j]
    mat = (interpolate(a, MATCH, i), interpolate(b, MATCH, j)) + MATCH[i:j]
    dl = min(97*S//100, (14*S+30*a)//25)
    dh = min((97*S+99)//100, (14*S+30*b+24)//25)
    return Vertex(a,b,min(sig),max(sig)+1,min(mat),max(mat)+1,dl,dh,div(mat[1], b))


def cost(v, alpha):
    # Maximize (I(p*alpha,M)/p - delta*M)_+. The ratio increases in p
    # and the expression is convex in M. All activation constraints are
    # checked at the upper endpoint, raised to at least 1/4096.
    p = max(v.b,S//4096)
    a = mup(p, alpha)
    check(0 <= a <= S-v.mh, 'activation constraint')
    t = xl(S-a)
    def endpoint(m):
        return dup(xu(S-a-m)-t-xl(S-m), p)-mul(v.dl, m)
    return max(0, endpoint(v.ml), endpoint(v.mh))


def field_end(v, alpha, eta):
    # (3/2)[alpha(log c+H(eta/alpha))+eta log sigma-sigma]
    # minus the positive-part charge divided by lambda.
    check(0 < eta <= alpha, 'flow constraint')
    a = mul(alpha,LNC)+xl(alpha)-xu(eta)-xu(alpha-eta)
    s = min(mul(eta,ld(v.sl))-v.sl,mul(eta,ld(v.sh))-v.sh)
    return 3*(a+s)//2 - (5*cost(v,alpha)+10)//11


def activity(g):
    # Lower bound on W(g)/g^2. The two endpoints of v/g enclose
    # min(1/.89,.2357/g). This expression is used for all g>0.
    a = min(div(100,89), div(2357*S,10000*g))
    b = min(dup(100,89), dup(2357*S,10000*g))
    v = mup(g,b)
    factor = (86*S+48*mup(v,v)+99)//100
    return 2949*(2*a-mup(factor,mup(b,b)))//2000


def conflict(c):
    # D_0(c) <= c on [0,1). Here c is an exact upper bound.
    check(0 <= c < S, 'conflict')
    return min(c, S+dup(xu(S-c),c)) if c else 0


def matching(L, R, w, h):
    if w <= 0:
        return 0
    cap = min(L.k,R.k)*5//11
    penalty = mup(L.b,L.dh)+mup(R.b,R.dh)
    total = L.mh+R.mh
    # Select xi. Only the inequality 0<=xi<=cap is used.
    r = penalty+conflict(total)
    E = S
    for j in range(8,0,-1):
        E = S+mul(E,r)//j
    xi = min(cap,div(w,E))
    check(0 <= xi <= cap, 'matching cap')
    if xi == 0:
        return 0
    c = total-11*mul(h,xi)//5
    gain = S+ld(w)-lu(xi)-penalty-conflict(c)
    return max(0,mul(xi,gain)//2)


# These integer-valued suggestions are independent of the proof bounds.
# Use a small table for r^(10/33), and Newton iteration for a cube root.
UNIT = 1 << 20
TABLE = 1 << 12


def make_table():
    values = []
    for k in range(TABLE+1):
        a,b = 0,UNIT+1
        target = k**10 * UNIT**33
        while a+1<b:
            x = (a+b)//2
            if x**33 * TABLE**10 <= target:
                a = x
            else:
                b = x
        values.append(a*5588//10000)
    return tuple(values)


SUGGEST = make_table()


def cube_root(x):
    a = 1 << ((x.bit_length()+2)//3)
    while a:
        b = (2*a + x//(a*a))//3
        if b >= a:
            return a
        a = b
    return 0


def trial(L,R,t0,t1,phi,n=6):
    unit = UNIT
    p = max(L.b,S//4096)
    q = max(R.b,S//4096)
    cap1,cap2 = (S-L.mh)*unit//p,(S-R.mh)*unit//q
    p,q = p*unit//S,q*unit//S
    m,o = L.mh*unit//S,R.mh*unit//S
    z = cube_root(phi*unit**3//S)
    val = (L.sl+L.sh)*(R.sl+R.sh)*t0*t1*z*z//(4*S**4)
    def alpha(e,p,m,cap):
        a,b = e,min(cap,e*10000//4412)
        for _ in range(n):
            x = (a+b)//2
            den = max(1,unit-p*x//unit)
            i = max(0,TABLE-(m*TABLE)//den)
            if SUGGEST[i]*x > unit*(x-e):
                a = x
            else:
                b = x
        return a
    a,b = 0,min(cap1,cap2,isqrt(val)*5588//4412)
    for _ in range(n):
        e = (a+b)//2
        if e**4 < (alpha(e,p,m,cap1)-e)*(alpha(e,q,o,cap2)-e)*val:
            a = e
        else:
            b = e
    e = (a+b)//2
    return e*(S//unit), alpha(e,p,m,cap1)*(S//unit), alpha(e,q,o,cap2)*(S//unit)


class Bounds(NamedTuple):
    p0:int
    p1:int
    q0:int
    q1:int
    t0:int
    t1:int
    d0:int
    d1:int
    ell:int
    phi:int
    w:int
    h:int
    x:int
    y:int
    cap:int


def geometry(box):
    """Enclose the edge data. None means the box is infeasible."""
    p0,p1,q0,q1,t0,t1,d0,d1 = box
    T = mup(t1,t1)
    q0 = max(q0,p0)
    p1 = min(p1,q1,mup(T,S-q0))
    q1 = min(q1,mup(T,S-p0))
    p1 = min(p1,q1)
    if p0>p1 or q0>q1 or p1<=0 or q1<=0 or p0>=S or q0>=S:
        return None
    t0 = max(t0, rt(div(q0,S-p0)),rt(div(p0,S-q0)))
    if t0 > t1:
        return None
    T0 = mul(t0,t0)
    # X=p*ell=q*j=pq/t^2; ell<=1-p, j<=1-q.
    l0,l1 = div(q0,T),min(S-p0,dup(q1,T0))
    j0,j1 = div(p0,T),min(S-q0,dup(p1,T0),l1)
    if l0>l1 or j0>j1:
        return None
    X0 = max(mul(p0,l0),mul(q0,j0))
    X1 = min(S//4,mup(p1,l1),mup(q1,j1))
    if X0 > X1:
        return None
    a,b = rt(X0),rup(X1)
    f0,f1 = mul(S-p1,S-q1),mup(S-p0,S-q0)

    # n = (z-(1-p)(1-q))/X; both lower bounds are valid at each
    # iteration. r is an upper bound for sqrt((p-m)(q-m)/X).
    n = S-2*mup(S-d0,S-d0)
    for k in range(5):
        A = min(S,S-q0-mul(n,l0 if n>=0 else l1))
        C = min(S,S-p0-mul(n,j0 if n>=0 else j1))
        if min(A,C)<0 or n>S:
            return None
        r = mup(t1,rup(mup(A,C)))
        new = S-2*mup(S-d0,r)
        if new<=n or k==4:
            break
        n = new

    # z(1-z)>=7d^2 X, z>=d sqrt(X), z*m >= (2-d)d X.
    disc = S-28*mul(mul(d0,d0),X0)
    if disc<0:
        return None
    rad = rup(disc)
    K = p1+q1-S
    J = mul(mul(d0,2*S-d0),X0)
    zl = max(0, f0+mul(n,X0 if n>=0 else X1),
             (S-rad)//2, mul(d0,a), (rt(mul(K,K)+4*J)-K)//2)
    zh = min(f1+X1,S-q0,(S+rad+1)//2)
    if zl>zh or zh<=0:
        return None
    x = min(S,dup(S,2*S-d1))
    m1 = min(p1,K+zh)
    if m1<0:
        return None
    g0,g1 = 0,S
    if l0>0:
        g1 = min(g1,mup(x,rup(dup(p1,l0))))
    if a>0:
        # (2-d)g^2 <= [(p+q-1)/sqrt(X)]g + d.
        k = dup(max(0,K),a)
        A = 2*S-d1
        g1 = min(g1,dup(m1,mul(a,A)),
                 dup(k+rup(mup(k,k)+4*mup(A,d1)),2*A))
    if X0>0:
        d1 = min(d1,rup(dup(S,28*X0)))
    # Intersect the identities z*g=d*sqrt(X), z*(1+7g^2)<=1.
    for _ in range(2):
        if zl>0:
            g1 = min(g1,dup(mup(d1,b),zl),rup(dup(S-zl,7*zl)))
        g0 = max(g0,div(mul(d0,a),zh))
        if g0>g1 or g1<=0:
            return None
        zl = max(zl,div(mul(d0,a),g1))
        zh = min(zh,dup(S,S+7*mul(g0,g0)))
        if g0>0:
            zh = min(zh,dup(mup(d1,b),g0))
        if zl>zh or zh<=0:
            return None
        d0 = max(d0,div(mul(g0,zl),b))
        if a>0:
            d1 = min(d1,dup(mup(g1,zh),a))
        if d0>d1 or d1<=0:
            return None

    h = mul(g0,a)
    y = x
    if zl>0:
        x = min(x,dup(mup(d1,l1),zl))
        y = min(y,dup(mup(d1,j1),zl))
    if p0>0:
        x = min(x,mup(g1,rup(dup(l1,p0))))
    if q0>0:
        y = min(y,mup(g1,rup(dup(j1,q0))))
    y = min(y,x)

    # phi <= max(1,(55-(1-z)/(zg^2))/36)/g.
    phi = div(S,g1)
    if zl>0 and mul(g1,g1)>0:
        E = dup(S-zl,zl)
        if E>0:
            end = div(55*S-dup(E,mul(g1,g1)),36*g1)
            phi = max(phi,min(rt(div(19*S,E)),end))

    # W(g)/g increases and W(g)/g^2 decreases. With dz<=d/z and
    # y=sqrt(X)<=b, W(g)/(gy)>=W(max(g0,dz*y))/(max(g0,dz*y)*y).
    # The latter is decreasing in y.
    dz = div(d0,zh)
    ga = max(g0,mul(dz,b))
    w = mul(activity(g1),dz)
    if ga>0:
        w = max(w,div(mul(activity(ga),ga),b))
    cap = S
    if zl>TAU:
        cap = min(S,mup(r,max(S,dup(zl,2*(zl-TAU)))))
    return Bounds(p0,p1,q0,q1,t0,t1,d0,d1,l0,phi,w,h,x,y,cap)


@lru_cache(maxsize=8192)
def high_entropy(p):
    return -ld(p)-div(xl(S-p),p)


def mixed_credit(G,e):
    # Use Pinsker together with (e/2) log((omega/g)/phi).
    # This also works when x0>1.
    x0 = div(rt(div(G.ell,G.p1)),G.phi)
    if x0<=G.d1:
        return 0
    a = x0-G.d1
    s = min(2*a,div(e,2*x0))
    return max(0,mul(s,a)-(mup(s,s)+3)//4)


def high_price(G):
    def row(p,x):
        k = (8*LN2L+p)//12
        return high_entropy(p)-2*mul(k,S-x)
    return (row(G.p0,G.x)+row(G.q0,G.y)+3)//4


def mixed_price(G):
    h = high_entropy(G.q0)
    k = (8*LN2U+G.q1+11)//12
    c = min(CREDIT,h//2-k)
    cost = mul(c,S-G.d1 if c>=0 else S-G.d0)
    return (h-cost+1)//2


@lru_cache(maxsize=8192)
def cycle(t,j):
    a,b = mul(t,t),mup(t,t)
    if j==3:
        a,b = mul(a,t),mup(b,t)
    return (mup(S+dup(S,a),lu(S+b))+j-1)//j


def low_price(G,t):
    a = cycle(t,2)
    D = lu(t)+CREDIT
    c = max(0,cycle(t,3)-D)
    def line(d):
        return D+mup(d,a-D)+mup(min(G.cap,S-d),c)
    # A concave piecewise-affine upper envelope in d.
    kink = max(G.d0,min(G.d1,S-G.cap))
    return max(line(G.d0),line(G.d1),line(kink))


def comparison(G,kind):
    L,R = vertex(G.p0,G.p1),vertex(G.q0,G.q1)
    eta,x,y = trial(L,R,G.t0,G.t1,G.phi)
    F = (field_end(L,x,eta)+field_end(R,y,eta))//2
    F += 3*mul(eta,S-lu(eta))//2 + mul(eta,ld(G.phi))//2
    F += matching(L,R,G.w,G.h)
    if kind==HIGH:
        F -= high_price(G)
    if kind==MIXED:
        F += mixed_credit(G,eta)-mixed_price(G)
    def gap(t):
        upper = low_price(G,t) if kind==LOW else lu(t)
        return F+3*mul(eta,ld(t))//2-upper
    return min(gap(G.t0),gap(G.t1))


def split(G):
    # Heuristic only, the children are two closed intervals with common cut.
    a,b,c,d,e,f,i,j = G[:8]
    scores = ((b-a)*4//5+(b-a)*25*S//(3*S+25*b),
              d-c+(d-c)*25*S//(3*S+25*d),
              (f-e)*2*S//(e+f), (j-i)*15*S//(3*S+10*j))
    k = 2*max(range(4),key=scores.__getitem__)
    box = G[:8]
    mid = (box[k]+box[k+1])//2
    check(box[k]<mid<box[k+1],('no split',G))
    return (box[:k+1]+(mid,)+box[k+2:],box[:k]+(mid,)+box[k+1:])


def verify(kind, j0=-6, j1=16, verbose=False):
    pq = ((0,TAU,0,TAU),(0,TAU,TAU,S),(TAU,S,TAU,S))[kind]
    nodes = leaves = empty = maxdepth = 0
    smallest = None
    for j in range(j0,j1):
        count = nodes
        t = 1 << (BITS+j)
        stack = [(pq+(t,2*t,0,S),0)]
        while stack:
            box,depth = stack.pop()
            nodes += 1
            maxdepth = max(maxdepth,depth)
            G = geometry(box)
            if G is None:
                empty += 1
                continue
            gap = comparison(G,kind)
            if gap >= MARGIN:
                leaves += 1
                smallest = gap if smallest is None else min(gap,smallest)
                continue
            check(depth<60,('uncertified',kind,box,G,gap))
            left,right = split(G)
            stack.append((right,depth+1))
            stack.append((left,depth+1))
        if verbose:
            print('interval',kind,j,nodes-count,flush=True)
    check(nodes==2*(leaves+empty)-(j1-j0),'tree counts')
    print(('LL','LH','HH')[kind], 'nodes',nodes,'empty',empty,'certified',leaves,
          'depth',maxdepth,'minimum certified gap',str(smallest)+'/'+str(S),flush=True)
    return nodes,empty,leaves


if __name__=='__main__':
    print('Fixed-point edge comparison. Scale',S,'required gap',str(MARGIN)+'/'+str(S))
    for kind in (LOW,MIXED,HIGH):
        verify(kind)
    print('All three edge comparisons passed for 1/64 <= t <= 65536.')
