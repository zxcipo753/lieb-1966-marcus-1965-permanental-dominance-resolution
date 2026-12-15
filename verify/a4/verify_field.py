from fractions import Fraction as Rat
from math import comb, factorial


def require(condition):
    if not condition:
        raise ArithmeticError('field certificate failed')


def log_bounds(value):
    value = Rat(value)
    require(1 <= value <= 2)
    ratio = (value-1)/(value+1)
    lower = sum(2*ratio**degree/degree for degree in range(1,60,2))
    return lower,lower+Rat(3,3**61)


def hessian():
    def derivative(point):
        return -61+89*point-22*point**2
    left = Rat(317,100)
    right = Rat(318,100)
    require(derivative(0)<0<derivative(left) and derivative(right)<0)
    upper = sum(right**idx/factorial(idx) for idx in range(32))
    upper += 2*right**32/factorial(32)
    require(upper*(1-Rat(11,50)*left)<=1+2*left)


MINIMUM = Rat(4,5)
FACTOR = Rat(207,1000)
RATE = Rat(855,1000)


def retained():
    scale = 1+Rat(11,5)/MINIMUM
    first = second = weighted = 0
    for idx in range(20,200):
        time = Rat(idx,200)
        weight = sum(time*((1-time)**(2*order+1)-(1-time-Rat(1,200))**(2*order+1))/(order+1)
                     for order in range(1,32))
        trial = 10**7//(1+2*time*scale)
        first += weight*trial
        second += weight*trial**2
        weighted += time*weight*trial**2
    require(first**2>=FACTOR*second)
    require(Rat(22,100)*second<=weighted<=RATE*second/scale)
    require(RATE*(2+MINIMUM)>=1)
    def coeff(base,linear,degree):
        return comb(2,degree)*base**(2-degree)*linear**degree if 0<=degree<=2 else 0
    for degree in range(4):
        def debit(slope,order):
            return coeff(1+slope*MINIMUM,slope,order)
        left = MINIMUM*((1+MINIMUM)*debit(RATE,degree)+debit(RATE,degree-1))
        right = 3*FACTOR*((Rat(178,100)+RATE*MINIMUM)*debit(Rat(3,4),degree)+RATE*debit(Rat(3,4),degree-1))
        require(left>right)


def curvature():
    ratio = MINIMUM/(1+MINIMUM)
    first = 2*(1-ratio)*(log_bounds(1+MINIMUM)[1]-ratio-ratio**2/2)/ratio**3
    second = 2*FACTOR*RATE**2*(1+MINIMUM)**2/(1+RATE*MINIMUM)**3
    require(RATE>Rat(2,3))
    require(Rat(5,4)*first+second<Rat(92,100))


def euler():
    size = 2048
    lower = 11*log_bounds(2)[0]
    require(sum(Rat(1,idx) for idx in range(1,size+1))-lower-Rat(1,2*size+1)<Rat(577216,10**6))


if __name__=='__main__':
    hessian()
    retained()
    curvature()
    euler()
    print('PASS retained Gaussian field, 180 times, 31 orders, uniform curvature')
