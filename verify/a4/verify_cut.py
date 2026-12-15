from functools import partial
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_upper import UNIT, binary, ceildiv, certified, constants, cover, ln, require


def smoothed():
    left = 394897*UNIT//100000
    right = 394898*UNIT//100000
    def derivative(value,logarithm):
        return 2*(value**2-UNIT**2)*(value-UNIT-logarithm)-value**2*(value-UNIT)
    require(derivative(left,ln(left)) < 0)
    require(derivative(right,ln(right)+2) > 0)
    price = 4*ln(left)+2*UNIT**3//right**2-2*(ln(right-UNIT-ln(right))+2)
    price += 2*ln(2*UNIT)-2*UNIT-ln(24*UNIT)-2-4*577216*UNIT//10**6
    require(price >= -1388*UNIT//1000)
    require(1000 < 32*33)
    require(binary(60*UNIT//100)>66*UNIT//100)
    require(ln(2*UNIT)+2<694*UNIT//1000)


def contacts():
    require(8*ln(4*UNIT)-2*(ln(24*UNIT)+2)-ceildiv(34*UNIT,3)>ln(135*UNIT//100000)+2)
    require(ln(1354*UNIT//10000)>-2*UNIT)
    require((11354**4)*100000*1003 < 6**4*135*1000*10000**4)
    require(1+18*20+3*5<400)
    require(6**4*400<27**4)
    tiny = UNIT//10000
    require(binary(tiny)+4+ceildiv(tiny*(ln(399*UNIT)+2),UNIT) < ln(1003*UNIT//1000))


def cuts():
    for floor,margin,loss,cross,contacts in ((33,15,6,14,27),(40,150,5,220,27),
                                            (48,255,4,500,27),(48,255,4,600,6)):
        motion = floor*UNIT//100
        rate = margin*UNIT//1000
        weight = cross*UNIT//100000
        require((1388+347)*100+330*floor < loss*1000*floor)
        charge = loss*weight + 2*(binary(weight)+4)+ceildiv(2*weight*(ln(contacts*UNIT)+2),UNIT)
        require(charge*UNIT < rate*(motion-weight))
        if contacts==27:
            check = partial(certified,half_cost=694*UNIT//1000,margin=rate)
            leaves,depth = cover((motion,UNIT),check)
            print('PASS cut threshold',floor,'/100, slack',margin,'/1000, leaves',leaves,'depth',depth)


def replay():
    constants()
    smoothed()
    contacts()
    cuts()


if __name__=='__main__':
    replay()
