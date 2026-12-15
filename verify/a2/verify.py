#!/usr/bin/env python3
"""Local checks for the split quadratic comparison. No network or third-party modules."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial as fac
from runpy import run_path
from tempfile import TemporaryDirectory
import os, re, sys, subprocess

ROOT=Path(__file__).resolve().parent
CORE=ROOT/'core'

def need(b,what):
    if not b: raise ArithmeticError(what)

def fields(path,name):
    return run_path(str(path))[name]

def check_plans():
    a=fields(CORE/'checks/new_a2/verify_transport.py','PLANS')
    med=run_path(str(CORE/'cert/medium.py'))
    b,c=med['WIDE'],med['BRIDGE']
    plans=[tuple(map(int,r)) for r in re.findall(r'\{(\d+),(\d+)\}',(CORE/'cert/lower.inc').read_text().split('plans[][2]={')[1])]
    need(plans==list(a)+list(b)+list(c) and len(plans)==56,'lower hull')
    need((430,692800) in b and (340,638100) in b and (687,705153) in a,'continuations')
    need(c==[(200,487679)],'bridge support')
    print('PASS 56 log supports matched, including continuation slopes',flush=True)

def scalar():
    def add(*ps):
        return [sum(p[i] for p in ps if i<len(p)) for i in range(max(map(len,ps)))]
    def mul(p,*ps):
        for q in ps:
            z=[0]*(len(p)+len(q)-1)
            for i,a in enumerate(p):
                for j,b in enumerate(q):z[i+j]+=a*b
            p=z
        return p
    def der(p):return [i*a for i,a in enumerate(p) if i]
    d=[1,F(47,200)]
    n=add(mul([0,F(7071,5000),F(2,3)],d),[0,0,0,F(39,500)])
    need(min(add(mul([0,2],add(n,d),d,d),mul(n,n,der(d)),mul([-1],n,der(n),d)))>=0,'variance minorant')
    D=[1,36,450,2400,5400,4320,720]
    T=[1,34,384,1692,2556,720]
    N=add(D,mul([0,-1],T))
    for i in range(7):
        need(D[i]*fac(i)*fac(6-i)**2==fac(6)**2,'Laguerre denominator')
        need(N[i]==sum((-1)**j*fac(j)*D[i-j] for j in range(i+1)),'Laguerre numerator')
    need(min(add(mul(T,der(D)),mul([-1],D,der(T))))>=0,'decreasing remainder')
    print('PASS variance minorant and auxiliary Laguerre identities',flush=True)

def run(argv):
    subprocess.run(list(map(str,argv)),cwd=ROOT,check=True)

def main():
    need(sys.version_info>=(3,8),'Python 3.8 or later')
    options=['--numeric','--algebra','--quick','--bridge','--inputs','--rows','--pairs','--interval']
    need(not sys.argv[1:] or len(sys.argv)==2 and sys.argv[1] in options,
         'usage: ./verify.sh ['+'|'.join(options)+']')
    scalar()
    fields(CORE/"cert/algebra.py","main")()
    check_plans()
    mode=sys.argv[-1] if len(sys.argv)>1 else 'all'
    quick=(mode=='--quick')
    if quick: mode='all'
    with TemporaryDirectory() as td:
        def cpp(p):
            exe=Path(td)/Path(p).stem
            print('Checking',p,flush=True)
            audit=['-DQUICK'] if quick else []
            run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-UNDEBUG','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all','-ffp-contract=off','-fno-fast-math',*audit,CORE/p,'-o',exe])
            if p=='cert/numeric.cpp':
                fields(CORE/'cert/arithmetic.py','audit')(exe)
            else:
                run([exe])
        if mode!='--algebra':cpp('cert/numeric.cpp')
        if mode in ('all','--bridge','--rows'):
            cpp('path_price.cpp')
        if mode in ('all','--bridge','--pairs'):
            for p in ('passive','active','mixed'):
                cpp('bridge/'+p+'.cpp')
        if mode in ('all','--bridge','--rows'):
            cpp('bridge/small.cpp')
        if mode in ('all','--bridge','--rows','--interval'):
            cpp('bridge/site.cpp')
        if mode in ('all','--inputs'):
            for name in ['checks/sibling_exchange/exchange.cpp','cert/promote.cpp']:
                cpp(name)
            files=['cert/'+x for x in ['entropy','traffic','medium','mapcheck','residual']]
            files+=['checks/new_a2/verify_'+x for x in ['information','transport']]
            for p in files:
                print('Checking',p,flush=True)
                run([sys.executable,'-I','-B','-W','error',CORE/(p+'.py')])
    print('PASS', 'all local finite checks' if mode=='all' else mode+' subset only',
          '(analytic summation allowance)' if quick else '')
if __name__=='__main__':main()
