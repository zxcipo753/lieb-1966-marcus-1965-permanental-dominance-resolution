from fractions import Fraction as Rat
from itertools import product
from math import comb


def require(condition):
    if not condition:
        raise ArithmeticError('polynomial certificate failed')


def inverse_degree_four():
    rows = []
    for pos in range(5):
        point = Rat(pos,4)
        row = [comb(4,index)*point**index*(1-point)**(4-index) for index in range(5)]
        rows.append(row+[Rat(index==pos) for index in range(5)])
    for idx,row in enumerate(rows):
        require(row[idx]!=0)
        row[:] = [entry/row[idx] for entry in row]
        for other in rows:
            if other is not row:
                other[:] = [value-other[idx]*entry for value,entry in zip(other,row)]
    return [row[5:] for row in rows]


INVERSE = inverse_degree_four()


def apply_axis(table,axis,operation):
    result = {}
    for index in table:
        if index[axis]!=0:
            continue
        addresses = [index[:axis]+(point,)+index[axis+1:] for point in range(5)]
        result.update(zip(addresses,operation([table[addr] for addr in addresses])))
    return result


def convert(function,dimension):
    def multiply(values):
        return [sum(weight*val for weight,val in zip(row,values)) for row in INVERSE]
    samples = {index:function(*(Rat(pos,4) for pos in index)) for index in product(range(5),repeat=dimension)}
    controls = []
    for component in range(len(next(iter(samples.values())))):
        table = {index:values[component] for index,values in samples.items()}
        for axis in range(dimension):
            table = apply_axis(table,axis,multiply)
        controls.append(table)
    return controls


def halve(values,side):
    result = []
    while values:
        result.append(values[-1 if side else 0])
        values = [(prev+curr)/2 for prev,curr in zip(values,values[1:])]
    return result[::-1] if side else result


def prove(controls,dimension,accept,depth=0):
    if accept([min(table.values())>=0 for table in controls]):
        return 1,depth
    require(depth<52)
    count = 0
    deepest = depth
    for side in (0,1):
        child = [apply_axis(table,depth%dimension,lambda values:halve(values,side)) for table in controls]
        leaves,level = prove(child,dimension,accept,depth+1)
        count += leaves
        deepest = max(deepest,level)
    return count,deepest


def spectrum(radius,blend,peak):
    equal = (1-peak)*(1-blend)/3
    pair = (1-peak)*blend
    first = equal+pair+3*peak
    second = equal+pair-peak
    third = equal-pair-peak
    deviations = [first,second,third,-1]
    weight = sum(val**2 for val in deviations)/2
    triangle = sum(val**3 for val in deviations)/3
    bound = weight+radius*triangle+radius**2*first*second*third/3
    return bound-Rat(31,54)*weight,bound-first**2*(Rat(5,9)+radius*first/3-radius**2*first**2/27)


CLIP = Rat(1,4)
ETA = Rat(198,1000)
GAIN = Rat(52125,100000)
SLOPE = Rat(25,1000)
LIMIT = Rat(186,1000)


def cross_spectrum(height,root):
    large = CLIP+(4-CLIP)*height
    scale = 1-ETA
    offset = 1-ETA*CLIP
    mix = CLIP*((1-CLIP)/2+(1+ETA)*CLIP/6)
    base = offset*large**2/2+mix*large-scale*root**2*(large/2-CLIP/6)
    debit = large*(GAIN-2*SLOPE+SLOPE*large)+SLOPE*root**2
    return (root**2-CLIP*large,base*debit-GAIN**2*large**3,
            GAIN*root*large-LIMIT*debit,
            root**2*base-2*GAIN*root*LIMIT*large**2+LIMIT**2*debit*large)


def spectral_charge():
    require(GAIN**2<=(1-2*CLIP/3)*(GAIN-2*SLOPE))
    for root in (CLIP,Rat(4)):
        constant = CLIP*(1-CLIP)*root+CLIP**3/3
        debit = GAIN+SLOPE*(2*root-2)
        trial = min(LIMIT,GAIN*root/debit)
        require(constant-2*GAIN*trial*root+debit*trial**2>=0)
    def accept(tests):
        return tests[0] or tests[1] or (tests[2] and tests[3])
    return prove(convert(cross_spectrum,2),2,accept)


def angular(first,second,third):
    cap = first/4
    level = cap*second
    rest = 1-third
    result = []
    for move in (0,level,cap):
        shift = 1+Rat(7,5)*rest
        loss = ETA*cap+(1-ETA)*level
        square = 3*cap**2+min(level,move)**2
        left = (third+rest*loss)*(1+2*rest*level-rest**2*square-third*rest*move)*shift
        right = ((third+rest*level)*shift+(level-move)*third*rest)*(1+rest*level)
        result.append(left-right)
    return result


if __name__=='__main__':
    print('PASS spectral matching charge, leaves and depth:',spectral_charge())
    print('PASS frame inequalities, leaves and depth:',prove(convert(spectrum,3),3,all))
    print('PASS quartic angular price, leaves and depth:',prove(convert(angular,3),3,all))
