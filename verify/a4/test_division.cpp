#include "outward.hpp"
#include <cfenv>
#include <iostream>

using outward::Bound;

static void require(bool condition) {
    if (!condition) throw std::runtime_error("division regression");
}

static void must_reject(Bound numerator,Bound denominator) {
    try {
        (void)(numerator/denominator);
    } catch (const std::runtime_error &) {
        return;
    }
    throw std::runtime_error("invalid division accepted");
}

int main() {
    require(std::fegetround()==FE_TONEAREST);
    volatile double a=0x1p-1040;
    constexpr double b=0x1p-498,s=0x1p-538,q=0x1p-542,t=0x1p-40;
    require(a/b==q && (a/b)*s==0);
    // Exact endpoints are q/(1+t) and q/(1-t).  The dyadic outer
    // brackets below use 1/(1-t) < 1+t+2*t^2, with no rounded division.
    const double lo=q*(1-t);
    const double hi=std::nextafter(q*(1+t),2*q); // adds q*2^-52 > 2*q*t^2
    for (double sign:{1.,-1.}) {
        const Bound result=Bound(a,0)/Bound(sign*b,s);
        require(result.value==sign*q && std::isfinite(result.error));
        require(result.error>=0x1p-582*(1+2*t));
        require(result.lower()<=(sign>0 ? lo : -hi));
        require(result.upper()>=(sign>0 ? hi : -lo));
    }
    // A gap just above the guard can round down to the guard itself.
    constexpr double limit=0x1p-500;
    const double near=std::nextafter(limit,1.);
    require((1./Bound(near,0x1p-553)).lower()>0);
    must_reject(1.,Bound(near,near-limit));
    must_reject(1.,Bound(1.,1.));
    const double largest=std::numeric_limits<double>::max();
    must_reject(largest,.5);           // midpoint overflow
    must_reject(Bound(0,largest),.5);  // radius overflow
    std::cout<<"PASS binary64 division: subnormal numerator, gap and overflow guards"<<std::endl;
}
