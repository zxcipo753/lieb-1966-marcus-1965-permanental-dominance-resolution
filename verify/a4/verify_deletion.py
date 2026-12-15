from fractions import Fraction as Rat
from math import factorial


def check(condition):
    if not condition:
        raise ArithmeticError('deletion estimate failed')


def positive(value):
    check(value >= 1)
    ratio = (value-1)/(value+1)
    check(ratio <= Rat(1, 3))
    return sum(2*ratio**power/power for power in range(1, 80, 2))


def log_bounds(value):
    value = Rat(value)
    check(value > 0)
    if value < 1:
        low, high = log_bounds(1/value)
        return -high, -low
    scale = 0
    while value > 2:
        scale += 1
        value /= 2
    low = positive(value)+scale*positive(Rat(2))
    return low, low+(scale+1)*Rat(3, 3**81)


def lower(value):
    return log_bounds(value)[0]


def upper(value):
    return log_bounds(value)[1]


def charge():
    rate = Rat(19, 10)
    limit = 3/(4*rate)
    check(3**4 > 35 and 34-3*3 >= 25)
    check(rate/3 > Rat(1, 10))
    check(1/(12*rate) > limit**2/10)
    check(1/(8*rate) > Rat(1, 20))


def angular():
    amount = Rat(14, 5)
    gain = lower(1+amount/3)
    radius = Rat(61, 65)
    price = upper(Rat(65, 4))
    check(gain > max(3, amount*3/2)/13)
    check(12*gain-amount*(3*(price-radius)/2+Rat(1, 4)) > Rat(-3, 5))
    check(12*gain-3*price > Rat(-3, 5))
    extra = lower(Rat(factorial(59), 6*52**52))+52-Rat(22, 3)
    check(extra+56*lower(radius)-Rat(3, 5) > 14+upper(35))
    check(lower(Rat(4**8, 24**2))-Rat(34, 3) > upper(Rat(135, 100000)))


def summation():
    width = Rat(15, 38)
    check(35 < Rat(27, 10000)*(289*width)**2)
    check(13*upper(Rat(289, 169)) < 7)
    trial = Rat(16, 25)
    peak = Rat(539, 1000)
    tail = Rat(232, 1000)
    def price(value):
        return value-value**2/2
    def tangent(value, bound):
        return price(trial)+trial*(1-trial)*bound(value/trial)
    check(tangent(Rat(1, 2), lower) > price(Rat(1, 2)))
    check(tangent(tail, upper) < price(tail))
    check(tail*(1-tail) < trial*(1-trial))
    check(tangent(1, upper) < peak)
    check(upper(289/(169*tail)) < 2)
    allowance = Rat(98, 25)
    rate = Rat(19, 10)
    check(13*width*(peak+tail-tail**2/6) < allowance)
    check((rate+allowance)**2 < 34)
    check(400**7 < 35**7*4**13)
    check(4*allowance < 13*rate)


def heavy():
    base = Rat(9, 10)
    fixed = Rat(7, 100)
    slope = 46
    price = 1/fixed-1
    cost = ((35/fixed-1-price)/slope+Rat(slope*104, 445))/2
    check(32*base**2-1-price-cost > 0)


if __name__ == '__main__':
    charge()
    angular()
    summation()
    heavy()
    print('PASS hereditary cap < 35 and heavy-edge exclusion')
