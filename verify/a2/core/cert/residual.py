#!/usr/bin/env python3
"""Exact principal-minor and cycle audit of the averaged low cofactor bound."""
from random import Random
from fractions import Fraction as F
from itertools import permutations, combinations
from math import prod
from functools import lru_cache

def check(x,msg):
    if not x:raise ArithmeticError(msg)
def bits(mask):
    while mask:
        u=mask&-mask
        yield u.bit_length()-1
        mask^=u

def detsign(B):
    # All principal minors are tested. Symmetric elimination can stop at a zero pivot.
    G=[a[:] for a in B]
    c=1
    for k,row in enumerate(G):
        w=row[k]
        if w<0:return -1
        if w==0:
            if any(row[k+1:]):return -1
            return 0
        for a in G[k+1:]:
            for j in range(k+1,len(G)):a[j]=(a[j]*w-a[k]*row[j])//c
        c=w
    return 1
def test(P):
    n=len(P);mask=(1<<n)-1;D=P[0][0];R=list(range(n))
    @lru_cache(None)
    def Z(x,y):
        if not x:return 1
        i=next(bits(x))
        return sum(P[i][j]*Z(x^(1<<i),y^(1<<j)) for j in bits(y))
    def delp(t):
        S=mask^t
        return Z(S,S)*D**len(tuple(bits(t)))
    total=delp(0)
    mov=[total-delp(1<<i) for i in R]
    H=sum(1<<i for i in R if mov[i]*50>=11*total)
    L=mask^H
    @lru_cache(None)
    def cycle(C):
        i,*rest=list(bits(C))
        return sum(prod(P[a][b] for a,b in zip((i,)+q,q+(i,))) for q in permutations(rest))
    @lru_cache(None)
    def paths(T):
        if not T:return 1
        if not(T&H):return 0
        v=(T&H)&-(T&H)
        S=T^v
        y=S;a=0
        while True:
            a+=cycle(y|v)*paths(S^y)
            if not y:break
            y=(y-1)&S
        return a
    usable={L^s:paths(H|s) for s in range(L+1) if (s|L)==L and paths(H|s)}
    check(sum(a*Z(k,k) for k,a in usable.items())==total,'factorization')
    def moved(k,i):
        return Z(k,k)-D*Z(k^(1<<i),k^(1<<i)) if k&(1<<i) else 0
    rem=[sum(a*moved(k,i) for k,a in usable.items()) for i in R]
    pairs=0;minors=0
    for i,j in combinations(bits(L),2):
        I=1<<i;J=1<<j
        delta=delp(I|J);z=F(P[i][j]**2*delta,D*D)
        B={k:a for k,a in usable.items() if k&I and k&J}
        A=sum(a*moved(k^J,i)*D for k,a in B.items())
        C=sum(a*moved(k^I,j)*D for k,a in B.items())
        X=P[i][j]*sum(a*Z(k^I,k^J) for k,a in B.items())-z
        check(X>=0 and X**2*D**2<=P[i][j]**2*A*C,'residual estimate')
        check(A<=rem[i]-z-2*X and C<=rem[j]-z-2*X,'both moved')
        pairs+=1
        E=list(bits(L^I^J));K=[[0]*n for _ in R]
        for k,a in B.items():
            t=k^I^J
            for u in bits(t):
                for v in bits(t):
                    K[u][v]+=a*D**3*Z(t^(1<<u),t^(1<<v))
        for u,v,c in [(i,i,A),(j,j,C),(i,j,X)]:
            val=sum(K[l][r]*P[u][l]*P[v][r] for l in E for r in E)
            check(val*(P[i][j] if u!=v else D)==c*D**3,'deletion expansion')
        for k in E:
            K[k]=[2*v for v in K[k]]
            K[k][k]-=delta-mov[k]-rem[k]
            check(delta-mov[k]-rem[k]>0,'spectral floor')
        for r in range(1,len(E)+1):
            for z0 in combinations(E,r):
                check(detsign([[K[k][l] for l in z0] for k in z0])>=0,'cofactor minor')
                minors+=1
    return pairs,minors,int(bool(H and pairs))
def main():
    rng=Random(20261215)
    out=[]
    for n in range(2,9):
        for t in range(19):
            D=48
            P=[[D if i==j else 0 for i in range(n)] for j in range(n)]
            for i,j in combinations(range(n),2):
                P[i][j]=P[j][i]=rng.randrange(1+(30 if ((t%3==0 and i==0) or (i==0 and j==1 and t%3==1)) else rng.randrange(4,12)))
            out.append(test(P))
    print('Residual cofactor audit:',len(out),'arrays, %d low pairs, %d principal minors, %d mixed arrays'%tuple(map(sum,zip(*out))))
if __name__=='__main__':main()
