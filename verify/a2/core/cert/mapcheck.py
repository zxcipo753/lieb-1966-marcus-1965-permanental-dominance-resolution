#!/usr/bin/env python3
"""Integer diagnostic for the posterior formula and scalar entropy bound."""
from pathlib import Path
from itertools import permutations,product,combinations
from random import Random
from math import prod,isqrt
from collections import defaultdict
from functools import lru_cache
from runpy import run_path
from fractions import Fraction as Fr
p=run_path(str(Path(__file__).resolve().parent.parent/"checks/new_a2/verify_transport.py"))
check,Q,lr=p["check"],p["Q"],p["lratio"]
def rho(n,d):
    return isqrt(n*Q*Q//d)
def logratio(n,d):
    if n==d:return 0
    return lr(n,d)
def cycl(pop,map0):
    unused=set(pop); out=[]
    while unused:
        walk=[];k=next(iter(unused))
        while k in unused:
            walk.append(k)
            unused.remove(k)
            k=map0[k]
        if k in walk:
            c=walk[walk.index(k):]
            if len(c)>1:
                i=c.index(min(c))
                out.append(tuple(c[i:]+c[:i]))
    return tuple(sorted(out))
def edges(c):
    return zip(c,c[1:]+(c[0],))
def run(W,H,deep):
    n=len(W);V=tuple(range(n));L=tuple(i for i in V if i not in H);d=W[0][0]
    ys=0;dd=0;N=0
    arrows=[[0]*n for _ in V]
    disc=[[0]*n for _ in V]
    cycles=defaultdict(int);joint=defaultdict(int)
    for per in permutations(V):
        w=prod(W[i][per[i]] for i in V)
        if not w:continue
        N+=w
        low=cycl(L,per)
        D=tuple(v for v in L if all(v not in c or not H.intersection(c) for c in cycl(V,per)))
        check(all(set(c)<=set(D) for c in low),'cycle availability')
        joint[D,low]+=w
        for c in low:
            cycles[c]+=w
            for i,j in edges(c):
                arrows[i][j]+=w
                if len(c)==2:disc[i][j]+=w
    R=list(map(sum,arrows));positive=tuple(i for i in L if R[i])
    Z=defaultdict(int)
    for (D,_),m in joint.items():Z[D]+=m
    costhi=0
    for D,value in Z.items():
        G=sum(prod(W[i][j] for i,j in zip(D,a)) for a in permutations(D))
        check(G*joint[D,()]==value*d**len(D),'residual denominator')
        costhi+=value*(logratio(G,d**len(D))+2)
    # Verify every completed map at fixed D using unnormalized joint weights.
    def pairratio(c):
        return Fr(prod(arrows[i][j]*d for i,j in edges(c)),prod(R[i]*W[i][j] for i,j in edges(c)))
    ratios={c:pairratio(c) for c in cycles}
    if deep:
        free=tuple(i for i in positive)
        mass=defaultdict(Fr)
        for mp in product(*(tuple(j for j in L if arrows[i][j]) for i in free)):
            f=dict(zip(free,mp))
            q=Fr(prod(arrows[i][f[i]] for i in free),prod(R[i] for i in free))
            for D in Z:
                available=tuple(c for c in cycl(free,f) if set(c)<=set(D))
                weights={}
                for k in range(len(available)+1):
                    for sub in combinations(available,k):
                        busy=set().union(*sub)
                        v=Fr(prod(R[i] for i in busy),prod(arrows[i][f[i]] for i in busy))
                        weights[sub]=joint[D,sub]*q*v
                        check(weights[sub]*prod(ratios[c] for c in sub)==weights[()],'posterior inclusion odds')
                        dd+=1
                tot=sum(weights.values())
                check(tot==weights[()]*prod((1+1/ratios[c]) for c in available),'posterior factorization')
                for c in available:mass[c]+=tot
                ys+=1
        for c in cycles:
            check(mass[c]==cycles[c]*(1+ratios[c]),'cycle conditioning identity')
    # Interval evaluation via logs. A_k(g) decreases in g, increase g for a lower bound.
    # h and z each have the same integer denominator N. Terms below are scaled by Q*N.
    lo=0;hi=0;ma=0;crude=0;count=0
    for i,j in permutations(positive,2):
        h=arrows[i][j];z=disc[i][j]
        if h==0:continue
        count+=1
        den=W[i][j]*W[i][j]*R[i]*R[j]
        num=(d*h)**2
        floor=rho(num,den)
        check(floor>0 and floor*floor*den<=num*Q*Q<(floor+1)**2*den,'scaled root')
        for k,v in [(2,z),(3,h-z)]:
            if not v:continue
            for t in (floor,floor+1):
                A=t**k+Q**k
                logv=logratio(A,t**k)
                if t==floor+1:lo+=v*A*logv//(k*Q**k)
                else:hi+=v*A*(logv+2)//(k*Q**k)+1
        # R1, in integer units.
        if all(4*R[l]<=N for l in L) and not H:
            check(((h-z)*d)**2<=den,'nonreturn bound')
        if ((h-z)*d)**2>den:ma=1
        crude+=2*logratio(2,1)*rho(den,d*d)//(3*Q)+z*Q//2
    check(costhi<=lo+150*N,('M3',costhi-lo,N))
    if not ma:check(hi<=crude+180*N,('M4',hi-crude,N))
    return ys,dd,count,int(not ma),int(len(Z)>1)
def main():
    rng=Random(613252);answers=[]
    for n in range(2,8):
        for s in range(23):
            W=[[0 if i!=j else 73 for i in range(n)]for j in range(n)]
            for i,j in combinations(range(n),2):
                W[i][j]=W[j][i]=rng.randrange(1 if s%4 else 0,16 if s%5 else 62)
            H=set() if s%2==0 else {0} if n<=4 or s%3 else {0,1}
            if s%4==0 and n>2:W[0][2]=W[2][0]=0
            answers.append(run(W,H,n<5 or (n==5 and s<8) or (n==6 and len(H)==2)))
    print('Map entropy audit:',len(answers),'arrays, %d maps with available set, %d posterior weights, %d arrows, %d cofactor tests, %d mixed laws'%tuple(map(sum,zip(*answers))))
if __name__=='__main__':main()
