"""Exact arithmetic checks of specified reductions. No symbolic algebra package."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial, comb
from pathlib import Path

def require(ok,what):
    if not ok:
        raise ArithmeticError(what)

# A monomial is its sorted tuple of variable names, with repetitions.
class Poly:
    def __init__(self,x):
        if isinstance(x,str):
            self.c={(x,):F(1)}
        elif isinstance(x,dict):
            self.c={k:F(v) for k,v in x.items() if v}
        else:
            self.c={():F(x)} if x else {}
    def __add__(self,y):
        c=self.c.copy()
        for k,v in poly(y).c.items():c[k]=c.get(k,0)+v
        return Poly(c)
    __radd__=__add__
    def __neg__(self):return Poly({k:-v for k,v in self.c.items()})
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return y+(-self)
    def __mul__(self,y):
        c={}
        for i,a in self.c.items():
            for j,b in poly(y).c.items():
                k=tuple(sorted(i+j))
                c[k]=c.get(k,0)+a*b
        return Poly(c)
    __rmul__=__mul__
    def __pow__(self,n):
        p=Poly(1)
        for _ in range(n): p=p*self
        return p
    def __truediv__(self,b):return self*F(1,b)

def poly(y):return y if isinstance(y,Poly) else Poly(y)
def syms(names):return tuple(map(Poly,names.split()))
def same(label,l,r):
    diff=poly(l)-r
    if diff.c:raise ArithmeticError((label,diff.c))

def roots():
    # Use an arbitrary formal four by four matrix, even before Hermitian symmetry.
    M=[[Poly(str(i)+str(j)) for j in range(4)] for i in range(4)]
    def cross(i,j):return M[i][j]*M[i+1][j+1]+M[i][j+1]*M[i+1][j]
    Z=sum(M[0][a]*M[1][b]*M[2][c]*M[3][d] for a,b,c,d in permutations(range(4)))
    # trace(J M11^t J M12 J M22^t J M21), J interchanges the two roots.
    L=sum(M[1-j][1-i]*M[j][k]*M[5-l][5-k]*M[l][i]
          for i in range(2) for j in range(2) for k in (2,3) for l in (2,3))
    same("four-root exchange",Z,cross(0,0)*cross(2,2)+cross(0,2)*cross(2,0)+L)
    require(len(Z.c)==24 and len(L.c)==16,'permutation counts')
    u,v=syms("u v")
    same("strong frame",v*(8-8*u-17*v)**2-u*(8-25*u)*(8-25*v),
         (v-u)*(561*u*v-200*u+289*v**2-272*v+64))
    a=F(".22")
    require(561*a<200 and 1700*a<472 and 850*a*a-472*a+64>0 and
            a<1-25*a/8,"frame signs")
    D,c,h,j=syms("D c h j")
    same("derivative transfer",D**2*h**2+4*c*D*h+4*c**2-8*c*D*h*j+16*c**2*j*(j-1),
         (4*c*j-h*D-2*c)**2)
    print("PASS four-root identity, strong-axis frame and derivative transfer")

def exchange():
    # z=r^2 y. h,k,b are the constant h0,k0,b0 after division by r^2.
    r,v,h,H,l,L,b,B,k,K,y,P,Q=syms("r v h H l L b B k K y P Q")
    R=r**2
    z=R*y
    hz,lz,bz,kz=R*h+H*z,l+L*z,R*b+B*z,R*k+K*z
    det=kz*(hz*lz-v*bz**2)-z*(v*R*P**2*lz+Q**2*hz-2*v*r*bz*P*Q)
    d0=h*l-v*R*b**2
    d1=R*h*L+H*l-2*v*R*b*B
    d2=H*L-v*B**2
    e0=v*P**2*l+Q**2*h-2*v*r*b*P*Q
    e1=v*R*P**2*L+Q**2*H-2*v*r*B*P*Q
    cubic=k*d0+(k*d1+K*d0-e0)*y+(R*k*d2+K*d1-e1)*y**2+R*K*d2*y**3
    same("exchange cubic",det,R**2*cubic)
    a,d,x,y,T=syms("a d x y T")
    A=1+R*a
    rho=R*T-1
    hx=F(1,2)+R*x
    hy=F(1,2)+R*y
    denom=1+R*d
    same("scaled first diagonal",(A+F(5,4)*rho)*denom+hx**2,
         R*((a+F(5,4)*T)*denom+x+R*x**2-d/4))
    same("scaled cross",rho*denom/4+hx*hy,
         R*(T*denom/4+(x+y)/2+R*x*y-d/4))
    same("scaled third diagonal",A+v*R*B+rho*(1+R*v**2),
         R*(a+v*B+T*(1+R*v**2)-v**2))
    t=Poly("t")
    same("large degree",F(81,32)*(1-t)**2-(1+t)*(1-F(5,4)*t),(11*t-7)**2/32)
    require(F(600,121)>F(3,2)*F(81,32),"large degree factor")
    print("PASS normalized split-divisor cubic, scaled entries and large-degree square")

def axes():
    t,r=syms("t r")   # r = exp(-t), F = j^2
    f=1-(1+t)*r
    p=t*r
    q=(1-t)*r
    s=(t-2)*r
    same("secant third derivative",(4*s-p)*f**2-6*p*q*f+3*p**3,
         (3*t-8)*r+(4*t+16)*r**2-(2*t**2+7*t+8)*r**3)
    coeff=[(3*n-16)*F(2)**(n-1)+4*n+16 for n in range(7)]
    require(coeff[:3]==[8,7,4] and coeff[3:5]==[0,0] and coeff[5]>0 and
            3*6>16,"series signs")
    a,b,w,c,K=syms("a b w c K")
    same("weighted secant",(a*(w+K*c)+b)**2-a**2*((w+K*c)**2-w**2),
         (a*w+b)**2+2*a*b*K*c)
    C=Poly("C")
    same("secant product",a**2+2*C*a*b+b**2-(a-b)**2,2*(C+1)*a*b)
    # (80) with J_l+J_h = 1/(lh), b^2 = A^2 lh - 1 - log l + l j0.
    u,v,d,H=syms("u v d H") # u=A^2, v=lh, d=log l-l j0, H=J_l J_h
    same("endpoint derivative product",v*(u**2+H)-u-u*(u*v-1-d),u*d+v*H)
    print("PASS independent-axes secant identities and series signs")

def quadrature():
    # Exact Legendre weights and squared nodes in Q(sqrt(70)).
    def times(x,y):return (x[0]*y[0]+70*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
    x2=(F(5,9),F(2,63))
    term=(F(322,1800),F(-13,1800))
    for k in range(6):
        # Contributions of the conjugate squared node and of both signs.
        error=F(1,2*k+1)-4*term[0]-(F(64,225) if not k else 0)
        require(error==(0 if k<5 else F(2**10,11*252**2)),("degree",2*k))
        term=times(term,x2)
    # Centered unit exponential and the cross-terms in the small-m certificate.
    moments=[sum(comb(n,j)*(-1)**(n-j)*factorial(j)
                 for j in range(n+1)) for n in range(7)]
    require(moments==[1,0,1,2,9,44,265],"centered exponential")
    R,S=syms("R S")
    cross=[0,0,0,0,6*R**2*S**2,20*(R**3*S**2+R**2*S**3),
           135*(R**4*S**2+R**2*S**4)+80*R**3*S**3]
    for n in range(2,7):
        same("mixed moments",sum(comb(n,i)*moments[i]*moments[n-i]*R**i*S**(n-i)
                                 for i in range(1,n)),cross[n])
    # Expectation of the polynomial lower estimate used to transfer the weak power.
    x=Poly("x")
    p=(40-11*x+x**2)/86
    bound=4*p-2*(2+x)*p**2
    val=sum(factorial(len(m))*a for m,a in bound.c.items())
    require(val==F(31,43)>F(".72"),"weak-power transfer")
    print("PASS five-node rule, squared monic remainder, moments and radial transfer")

def log_bounds(x):
    # Positive rational logs via atanh. Only short, bounded ratios are needed here.
    x=F(x)
    if x<1:
        a,b=log_bounds(1/x)
        return -b,-a
    z=(x-1)/(x+1)
    require(0<=z<=F(1,2),"log argument")
    l=2*sum(z**i/i for i in range(1,64,2))
    return l,l+2*z**65/(65*(1-z*z))

def constants():
    def atanlo(n):
        return sum((-1)**j*F(1,n)**(2*j+1)/(2*j+1) for j in range(6))
    require(atanlo(2)+atanlo(3)>F(".785"),"pi/4 by arctan addition")
    require(F(".54")-log_bounds(".455")[0]<F("1.33"),"high path")
    require(F(".54")-log_bounds(".4")[1]>F("1.42"),"low path")
    require(log_bounds(".45")[0]>-F(".823") and log_bounds(".414")[1]<-F(".88"),
            "passive reserve")
    require(F("1.88")*F("1.47")*F(".55")>F("1.22")**2,"mixed base")
    require(F("2.4")/F(".545")<F("2.1")**2 and
            all(x*(3-x)>1 for x in (F(".5"),F("2.1"))),"field interpolation")
    l2=log_bounds(2)[0]
    a=F(".92")
    require(a**3*l2-F(".82")+F(1,3)>F(".05") and
            F(1,2)+1/(4*a*a)<F(".82"),"active derivative")
    require(F("1.88")*F(".49")>a>F(".95")**2,"active pressure")
    require(F(1,3)+3/(2*F("1.88")**2+1)<2*F(".49"),"active large pressure")
    require(log_bounds(".49")[0]>-F(".72") and
            F("1.54")+log_bounds(".49")[0]>F(".816"),"profile endpoint")
    require(3*F(".71")**2*F(".75")>1 and 3*F(".87")**2*F(".4525")>1,
            "contact cuts")
    require(all(x*(F(".92")-F("2.125")*x)>F(".03") for x in (F(".036"),F(".22")))
            and 1+F(10,3)<F("4.339"),"mixed upper contact")
    a,b,c,d=map(F,("1.22","1.6","2.5","4.34"))
    require(3*a/(2*a*a+1)<F(".93") and b/3+F(".93")<a*F("1.28")
            and a/c<F(".49"),"mixed pressure")
    for x in b,c,d:
        require(x/3+F(3,2)/x<(a*F("1.28") if x<=c else F("1.8")),
                "mixed pressure endpoints")
    table=Path(__file__).resolve().parents[1]/"bridge/profiles.dat"
    rows=table.read_text().splitlines()
    for line in rows:
        t=list(map(int,line.split()))
        mu=F(".46")+F(t[7]-t[5],1000)+log_bounds(F(t[4],1000))[0]
        require(mu>F(".49") and t[4]>=1880 and t[6]>=600 and t[7]<=0 and
                4*t[6]*t[1]<10**9,"profile side conditions")
    print("PASS path, angular and pressure constants and",len(rows),"profile side conditions")

def main():
    for f in (roots,exchange,axes,quadrature,constants): f()

if __name__=="__main__":main()
