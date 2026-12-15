from fractions import Fraction as Rat
from math import comb, exp, factorial, isqrt, log
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_upper import UNIT, binary, ceildiv, ln, require


def log_lower(value):
    return Rat(ln(int(UNIT*value)),UNIT)


def log_upper(value):
    arg = Rat(value)*UNIT
    return Rat(ln(ceildiv(arg.numerator,arg.denominator))+2,UNIT)


def root_upper(value):
    return Rat(isqrt(int(UNIT**2*value))+1,UNIT)


def exp_upper(value):
    require(0<=value<=4)
    return sum(value**idx/factorial(idx) for idx in range(24))+2*value**24/factorial(24)


def exp_lower(value):
    if value<0:
        return 1/exp_upper(-value)
    return sum(value**idx/factorial(idx) for idx in range(24))


def self_exposure():
    def test(low,high,start,end,depth=0):
        ratio = high*end
        tail = min(ratio/6,max(0,(ratio-Rat(8,81))/2))
        upper = 1+3*tail+2*root_upper(2*ratio-4*tail)/3
        debit = log_upper(1+low*upper)/low if low else upper
        point = high*(1-start)
        if 3*debit<=4*log_lower(1+point)/point:
            return 1,depth
        require(depth<42)
        middle = (low+high)/2
        split = (start+end)/2
        if depth%2:
            first,left = test(low,high,start,split,depth+1)
            second,right = test(low,high,split,end,depth+1)
        else:
            first,left = test(low,middle,start,end,depth+1)
            second,right = test(middle,high,start,end,depth+1)
        return first+second,max(left,right)
    return test(Rat(0),Rat(6),Rat(0),Rat(1,2))


def field_origin():
    def test(low,high,start,end,depth=0):
        argument = max(start*Rat(isqrt(int(low**3*UNIT**2)),UNIT),Rat(816,1000)*start*low**2)
        lower = log_lower(1+argument)
        value = lower-log_upper(high)-Rat(577216,10**6)+Rat(207,1000)/(1+Rat(855,1000)*argument)
        if 4*(value+end*(lower/argument-1))>=Rat(-8,5):
            return 1,depth
        require(depth<32)
        middle = (low+high)/2
        split = (start+end)/2
        if depth%2:
            first,left = test(low,high,start,split,depth+1)
            second,right = test(low,high,split,end,depth+1)
        else:
            first,left = test(low,middle,start,end,depth+1)
            second,right = test(middle,high,start,end,depth+1)
        return first+second,max(left,right)
    return test(Rat(1),Rat(2214,1000),Rat(4,5),Rat(5,4))


def length_cost(trial):
    return -log_lower(1-trial)-trial-trial**2/2


def tiny():
    require(Rat(2214,1000)**4>24)
    require(log_upper(Rat(2214,1000))+Rat(5,4)+Rat(577216,10**6)<Rat(27,10))
    require(log_lower(60)>Rat(408,100))
    require(Rat(816,1000)*Rat(4,5)*Rat(9998,10000)*100>60)
    require(Rat(85,10)**5/50<Rat(39,10)**5)
    require(Rat(162,100)**4/Rat(135,100000)<Rat(85,10)**4)
    require(exp_lower(Rat(7,5))>Rat(1,1)/Rat(248,1000))
    require(Rat(binary(UNIT//10000)+4,UNIT)+log_upper(34)/10000<Rat(2,1000))
    require(Rat(5998,100000)*Rat(98,100)/Rat(39,10)*Rat(9998,10000)*Rat(158,10)>Rat(23,100))
    require(Rat(158,10)**10<10**12)
    require(Rat(2085,1000)*Rat(999,1000)*Rat(999,1000)/2>Rat(104,100))
    require(log_lower(Rat(69,100))+Rat(1068,1000)>Rat(69,100))
    require(Rat(23,100)*exp_lower(Rat(455,1000))>Rat(1,3))
    require(log_upper(Rat(3500,1495))<Rat(86,100))
    require(Rat(35,65)*(1-Rat(86,100))+Rat(356,1000)-Rat(22,100)+log_lower(Rat(9,10))>0)
    require(Rat(1001,1000)*length_cost(Rat(9,10))/exp_lower(Rat(7,10))<Rat(539,1000))
    require(exp_lower(Rat(14,5))>16)
    require(-log_lower(4)-log_lower(Rat(33,100))<Rat(-22,100))
    require(Rat(1001,1000)*16*length_cost(Rat(33,100))-Rat(539,1000)<Rat(-22,100))
    def test(low,high,depth=0):
        shift = Rat(69,100)-Rat(11,10)*high
        lower = (1+shift if shift>=0 else exp_lower(shift))/3-Rat(22,100)
        center = float(low+high)/2
        left,right = .0001,.9999
        for step in range(30):
            guess = (left+right)/2
            if -center/2-log(guess)>-.539+1.001*exp(center)*(-log(1-guess)-guess-guess**2/2):
                left = guess
            else:
                right = guess
        trial = Rat(round(guess*10**7),10**7)
        first = -low/2-log_lower(trial)
        second = Rat(1001,1000)*length_cost(trial)
        second *= exp_upper(high) if high>=0 else 1/exp_lower(-high)
        if max(first,second-Rat(539,1000))<lower:
            return 1,depth
        require(depth<20)
        middle = (low+high)/2
        first,left = test(low,middle,depth+1)
        second,right = test(middle,high,depth+1)
        return first+second,max(left,right)
    return test(Rat(-7,10),Rat(14,5))


def extremes():
    require(log_upper(613)<Rat(13,2))
    require(1225*50<2**30)
    require(35**7<4**20 and 1225**3<9**10)
    require(Rat(9999,10**10)/4/4/9*2**36>80)


def compressed():
    harmonic = sum(Rat(1,index) for index in range(1,12))
    euler = sum(Rat(1,index) for index in range(1,2049))-log_upper(2048)-Rat(1,4096)
    cost = log_upper(3)+2*(harmonic-euler-1)-log_lower(factorial(11)//6)/4
    require(cost<Rat(57,1000))
    require(Rat(577216,10**6)-harmonic+Rat(11,6)+log_upper(3)+cost<Rat(546,1000))
    coefficients = [Rat(0)]*12
    for degree in range(10):
        for idx,weight in enumerate([1,2,Rat(13,15)]):
            coefficients[degree+idx] += Rat(comb(9,degree)*weight,3**degree)
    for idx in range(9):
        weight = Rat(comb(10-idx,2),comb(11,3))
        for degree in range(9-idx):
            for shift in range(4):
                coefficients[degree+shift] -= weight*Rat(comb(3,shift)*comb(8-idx,degree),3**degree)
    require(not any(coefficients[:3]) and min(coefficients[3:])>0)
    coefficients = [Rat(0)]*39
    def add(factor,degree,order):
        remain = 38-degree-order
        require(min(remain,order,degree)>=0)
        for offset in range(order+1):
            term = factor*Rat(comb(order,offset),4**offset)
            for shift in range(remain+1):
                coefficients[degree+offset+shift] += term*comb(remain,shift)
    ratio = Rat(3,4)
    for degree in range(2,25):
        add(-ratio**degree/degree,degree-2,16)
    add(-ratio**25/25,23,15)
    add(Rat(-13,40),0,16)
    for idx in range(16):
        term = Rat(9*(-1)**idx,11*factorial(idx))*ratio**(idx+1)
        add(term/(idx+1)**2,2*idx,15-idx)
        add(-term*ratio/((idx+1)*(idx+2)),2*idx+1,15-idx)
    require(min(coefficients)>0)


if __name__=='__main__':
    print('PASS self-exposure, leaves and depth:',self_exposure())
    print('PASS field origin, leaves and depth:',field_origin())
    print('PASS small movements, leaves and depth:',tiny())
    extremes()
    print('PASS extreme open-minor and transposition ratios')
    compressed()
    print('PASS compressed radial law and center costs')
