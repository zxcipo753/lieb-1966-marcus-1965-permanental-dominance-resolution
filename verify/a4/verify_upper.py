from functools import lru_cache
from math import isqrt, sqrt


UNIT = 10**10
WORK = UNIT**2


def require(condition):
    if not condition:
        raise ArithmeticError('certificate failed')


def ceildiv(numerator, denominator):
    return -(-numerator//denominator)


def reduced_log(num, den):
    require(den <= num <= 2*den)
    ratio = WORK*(num-den)//(num+den)
    square = ratio*ratio//WORK
    power = ratio
    value = 0
    for degree in range(1, 48, 2):
        value += 2*(power//degree)
        power = power*square//WORK
    return value


LOG_TWO = reduced_log(2, 1)


@lru_cache(200000)
def ln(value):
    require(value > 0)
    shift = value.bit_length()-UNIT.bit_length()
    if (value << max(-shift, 0)) < (UNIT << max(shift, 0)):
        shift -= 1
    require(abs(shift) <= 60)
    core = reduced_log(value << max(-shift, 0), UNIT << max(shift, 0))
    return (core+shift*LOG_TWO-100000)//UNIT


@lru_cache(200000)
def binary(value):
    require(0 <= value <= UNIT)
    if value in (0, UNIT):
        return 0
    return (-value*(ln(value)+2)-(UNIT-value)*(ln(UNIT-value)+2))//UNIT


def constants():
    gamma = 577216*UNIT//10**6
    harmonic = sum(ceildiv(UNIT, num) for num in range(1, 2001))
    require(harmonic-ln(2000*UNIT)-UNIT//4002 < gamma)
    root = 3512*UNIT//1000
    require(2*ln(root) > root-UNIT)
    base = 4*ln(root)-2*(ln((root-UNIT)//2)+2)-ln(24*UNIT)-2-4*gamma
    require(base+2*ln(2*UNIT)-2*UNIT >= -1532*UNIT//1000)
    require(10000 < 7*32*48)
    require(binary(57*UNIT//100) > 66*UNIT//100)


def row(motion, rate, half_cost=766*UNIT//1000):
    left, right = motion
    degree = min(binary(left*rate//UNIT), binary(ceildiv(right*rate, UNIT)))
    entropy = binary(max(left, min(right, UNIT//2)))+4
    charge = degree-(entropy+3)//4-half_cost
    return charge*UNIT//(left if charge < 0 else right)


def trial(high, low, contact, limit):
    large = sum(high)/(2*UNIT)
    small = sum(low)/(2*UNIT)
    weight = sum(contact)/(2*UNIT)
    if weight == 0:
        return UNIT
    rate = 2/(large+small+sqrt((large-small)**2+4*(limit/UNIT)**2/weight))
    return max(UNIT//2, min(UNIT**2//high[1], round(rate*UNIT)))


def certified(high, low, contact, half_cost=766*UNIT//1000, margin=0):
    if high[1] < low[0]:
        return True
    low = (low[0],min(low[1],high[1]))
    high = (max(high[0],low[0]),high[1])
    minimum, maximum = contact
    fraction = ceildiv(UNIT*(UNIT**2+minimum**2), UNIT**2+15*minimum**2)
    half = max(high[0], min(high[1], UNIT//2))
    deviation = isqrt(half*(UNIT-half))+1
    limit = min((low[1]+UNIT//16+1)//2, (high[1]+low[1]-UNIT+fraction+1)//2,
                ceildiv(maximum*deviation, UNIT))
    if limit <= 0:
        return True
    rate = trial(high, low, contact, limit)
    if minimum == 0:
        rate = min(rate, UNIT)
    require(rate >= UNIT//2 and rate*high[1] <= UNIT**2)
    gap = row(high, rate, half_cost)+row(low, rate, half_cost)+22*UNIT//100-margin
    spread = ln(high[0])+ln(low[0])-2*(ln(limit)+2)
    gap += (2*rate-UNIT)*spread//(2*UNIT)
    gap += (rate-UNIT)*(ln(minimum) if rate > UNIT else ln(maximum)+2)//UNIT
    return gap >= 0


def cover(start, check):
    pending = [((start, start, (0, UNIT)), 0)]
    leaves = 0
    deepest = 0
    while pending:
        box, depth = pending.pop()
        if check(*box):
            leaves += 1
            deepest = max(deepest, depth)
            continue
        if depth >= 75:
            raise ArithmeticError(box)
        axis = max(range(3), key=lambda idx: box[idx][1]-box[idx][0])
        left, right = box[axis]
        mid = (left+right)//2
        require(left < mid < right)
        for interval in ((mid, right), (left, mid)):
            pending.append((box[:axis]+(interval,)+box[axis+1:], depth+1))
    return leaves,deepest


def replay():
    constants()
    leaves,deepest = cover((48*UNIT//100, UNIT),certified)
    print('PASS upper transport, threshold 12/25, leaves', leaves, 'depth', deepest)


if __name__ == '__main__':
    replay()
