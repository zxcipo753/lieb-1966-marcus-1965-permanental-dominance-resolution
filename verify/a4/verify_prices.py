from fractions import Fraction as Rat
from functools import lru_cache
from math import isqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from verify_upper import UNIT, ceildiv, ln, require


BASE = 2**40
RADICAL = isqrt(2*UNIT**2//3)
STRENGTHS = [5,7,10,16,28,50,100]


def lower(value):
    return int(value*BASE//UNIT)


def upper(value):
    return -lower(-value)


def parameters():
    data = [list(map(int,line.split())) for line in (ROOT/'mixed_price.dat').read_text().splitlines()]
    require(len(data)==55 and all(len(row)==18 for row in data[:35]))
    nodes = []
    for index,row in enumerate(data[:35]):
        move,gate,*prices = [value*BASE//10**8 for value in row]
        if index==0:
            move,gate = Rat(5,2**23),Rat(1,2**24)
        elif index<=2:
            gate = row[0]*BASE//10**9
            move = 10*gate
        elif index==34:
            move = ceildiv(34*BASE,35)
        if index<=2:
            require(not any(prices[1:]) and 2999*BASE<=10**5*prices[0]<=3000*BASE)
        require(min(prices)>=0 and sum(prices)<=BASE and prices[0]*100>=BASE)
        require(0<=gate<=BASE and 5*gate<=9*move)
        require(not nodes or (nodes[-1][0]<move and nodes[-1][1]<=gate))
        nodes.append([move,gate,*prices])
    require(0<nodes[0][0]*2**60<=BASE and nodes[2][0]*10000<=BASE)
    require(9999*BASE<=nodes[2][0]*10**8)
    require(nodes[-1][0]*35>=34*BASE and nodes[-1][0]<BASE)
    scales = [scale*BASE//10**8 for scale, in data[35:]]
    return nodes,scales


@lru_cache(None)
def psi(argument):
    def derivative(point):
        total = UNIT**2+argument*point
        extra = argument*point*(point+UNIT)//total
        return extra-ln(total//UNIT)
    if derivative(UNIT)>=4:
        return 2*ln(UNIT+argument)
    left,right = UNIT,32*UNIT
    require(derivative(right)>=4)
    while right-left>20:
        middle = (left+right)//2
        val = derivative(middle)
        if val>=4:
            right = middle
        elif val<=-2:
            left = middle
        else:
            return (UNIT+middle)*ln(UNIT+argument*middle//UNIT)//middle-6
    return (UNIT+right)*ln(UNIT+argument*left//UNIT)//right


def costs(start,end,strength,cells):
    def standard(size):
        raw = strength*UNIT**2
        return 4*(ceildiv(raw,size)+546*UNIT//1000+ln(size)+2-psi(raw//size))
    basic = max(standard(start),standard(end))
    best,without = 0,0
    for left,right in cells:
        arg = strength*UNIT**2//right
        cap = min(4*UNIT,UNIT+ceildiv(27*(right**4-UNIT**4),31*UNIT**3))
        det = UNIT*ln(UNIT+cap*arg//UNIT)//cap
        lift = max(isqrt(left*UNIT),RADICAL*left//UNIT)
        price = ceildiv(strength*UNIT**2,left)-det
        best = max(best,4*(price+546*UNIT//1000+ln(right)+2-ln(UNIT+strength*lift)))
        without = max(without,4*(price+57*UNIT//1000))
    require(min(best,basic,without)>0)
    return [strength*BASE,upper(min(best,basic)),upper(without)]


def frame(end):
    excess = end**4-UNIT**4
    left,right = 0,3*BASE
    while right-left>1:
        mid = (left+right)//2
        if mid**2*(15*BASE**2+9*BASE*mid-mid**2)*UNIT**4>=27*BASE**4*excess:
            right = mid
        else:
            left = mid
    root = isqrt(excess*(3*UNIT**4+excess))+1
    alpha = max(0,BASE-ceildiv(root*BASE,end**4))
    smallest = max(0,BASE-1-isqrt(81*excess*BASE**2//(31*UNIT**4)))
    return [BASE+right,alpha,alpha*smallest//BASE]


def field(nodes,scale,cells):
    values = [100*UNIT]*len(nodes)
    for left,right in cells:
        offset = max(isqrt(left*UNIT),RADICAL*left//UNIT)
        cost = ln(right)+2+577216*UNIT//10**6
        weight = ceildiv(scale*UNIT**2,BASE*left)
        ratio = RADICAL*left//UNIT
        for idx,point in enumerate(nodes):
            arg = scale*(offset+ratio*point//BASE)//BASE
            require(arg*5>=4*UNIT)
            price = ln(UNIT+arg)
            correction = 207*UNIT**2//(1000*UNIT+855*arg)
            value = price+correction-cost+weight*(price-arg)//arg
            values[idx] = min(values[idx],4*value)
    require(-8*UNIT<=5*values[0]<=0 and values[-1]<100*UNIT)
    require(all(left<=right for left,right in zip(values,values[1:])))
    return [lower(value) for value in values]


def tables():
    require(Rat.from_float(0.8164965809277259)**2<Rat(2,3))
    require(Rat(9,4*33*3**33)<Rat(1,2**54))
    require(Rat(3,9*256**9)<Rat(1,2**73))
    require(2*Rat(35,100)**15<1307674368000*Rat(1,2**53))
    ratio = Rat(1,3)
    approximant = sum(2*ratio**degree/degree for degree in range(1,60,2))
    require(abs(approximant-Rat.from_float(float.fromhex('0x1.62e42fefa39efp-1')))+3*ratio**61<Rat(1,2**54))
    motions,scales = parameters()
    nodes = [idx*BASE//20 for idx in range(60)]+[3*BASE]
    while nodes[-1]<400*BASE:
        nodes.append(nodes[-1]*1019//1000)
    yield motions,nodes
    for index,scale in enumerate(scales):
        start = UNIT+index*607*(UNIT//10000)
        end = start+607*(UNIT//10000)
        require(4*end*BASE<=5*scale*UNIT and 4*scale*UNIT<=5*start*BASE)
        partition = [start+(end-start)*idx//256 for idx in range(257)]
        cells = list(zip(partition,partition[1:]))
        shape = [lower(start),upper(end),scale,*frame(end)]
        yield [shape,field(nodes,scale,cells),*[costs(start,end,strength,cells) for strength in STRENGTHS]]
    require(end**4>24*UNIT**4)


def emit(binary=False):
    data = tables()
    motions,nodes = next(data)
    print(len(motions),20,len(nodes))
    def output(row):
        if binary:
            require(all(-2**53<value<2**53 for value in row))
            print(*(int(value) for value in row))
        else:
            print(*(float(value/BASE) for value in row))
    for row in motions:
        output(row)
    output(nodes)
    for shape in data:
        for row in shape:
            output(row)
    print(0)


if __name__=='__main__':
    if sys.argv[1:]==['--screen']:
        emit()
    elif sys.argv[1:]==['--ticks']:
        emit(True)
    else:
        require(len(sys.argv)==1)
        rows = list(tables())
        print('PASS',len(rows[0][0]),'motion knots,',len(rows)-1,'shape bins,',len(rows[0][1]),'field nodes')
