#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>

#ifdef __FAST_MATH__
#error fast math invalidates the enclosures
#endif

namespace outward {
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);
constexpr double tiny=0x1p-900;
constexpr double room=0x1p-50;
constexpr double twolog=0x1.62e42fefa39efp-1;

inline double up(double value) { return value+(std::abs(value)*room+tiny); }
inline double down(double value) { return value-(std::abs(value)*room+tiny); }
inline double square(double value) { return value*value; }
inline double positive(double value) { return std::max(0.,value); }

inline double series(double value) {
    double arg=(value-1)/(value+1),power=square(arg),sum=1./31;
    for (int degree=29;degree>=1;degree-=2) sum=1./degree+power*sum;
    return 2*arg*sum;
}

inline const auto log_table=[] {
    std::array<double,128> result{};
    for (int idx=0;idx<128;idx++) result[idx]=series(1+idx/128.);
    return result;
}();

inline double logarithm(double value) {
    if (!(value>=0x1p-900 && value<=0x1p900)) throw std::runtime_error("log range");
    uint64_t bits;
    std::memcpy(&bits,&value,8);
    int power=int(bits>>52)-1023;
    int idx=int(bits>>45)&127;
    bits=(bits&((uint64_t(1)<<52)-1))|(uint64_t(1023)<<52);
    double mantissa;
    std::memcpy(&mantissa,&bits,8);
    double offset=1+idx/128.;
    double arg=(mantissa-offset)/(mantissa+offset),part=square(arg);
    return power*twolog+(log_table[idx]+(2*arg)*(1+part*(1./3+part*(1./5+part/7))));
}

inline double logup(double value) {
    double result=logarithm(value);
    return result+0x1p-44*(1+std::abs(result));
}

inline double logdn(double value) {
    double result=logarithm(value);
    return result-0x1p-44*(1+std::abs(result));
}

inline double exponential(double value) {
    if (!(value>=-600 && value<=600)) throw std::runtime_error("exp range");
    int power=int(std::nearbyint(value/twolog));
    double arg=value-power*twolog;
    if (!(std::abs(arg)<=.35)) throw std::runtime_error("exp reduction");
    double total=1;
    for (int degree=14;degree>0;degree--) total=1+total*(arg/degree);
    uint64_t bits=uint64_t(power+1023)<<52;
    double scale;
    std::memcpy(&scale,&bits,8);
    return scale*total;
}

inline double expup(double value) { return exponential(value)*(1+0x1p-40); }
inline double expdn(double value) { return exponential(value)*(1-0x1p-40); }
inline double rootdn(double value) { return std::max(0.,down(std::sqrt(value))); }
inline double rootup(double value) { return up(std::sqrt(value)); }

struct Bound {
    double value,error;
    Bound(double center=0.,double radius=0.):value(center),error(radius) {}
    double lower() const { return down(value-error); }
    double upper() const { return up(value+error); }
};

inline Bound rounded(double value,double width,double allowance=tiny) {
    return {value,width+0x1p-47*(std::abs(value)+width)+allowance};
}

inline Bound operator-(Bound arg) { return {-arg.value,arg.error}; }
inline Bound operator+(Bound left,Bound right) { return rounded(left.value+right.value,left.error+right.error); }
inline Bound operator-(Bound left,Bound right) { return left+(-right); }
inline Bound operator*(Bound left,Bound right) {
    return rounded(left.value*right.value,(std::abs(left.value)+left.error)*right.error+std::abs(right.value)*left.error);
}
inline Bound operator/(Bound left,Bound right) {
    constexpr double limit=0x1p-500;
    const double magnitude=std::abs(right.value);
    const double denom=magnitude-right.error;
    // If the exact gap just exceeds the limit it can round to the limit.
    // In that case magnitude-limit is exact (Sterbenz's lemma).
    if (!(left.error>=0 && right.error>=0 && std::isfinite(magnitude) &&
          (denom>limit || (denom==limit && magnitude<=2*limit &&
                           magnitude-limit>right.error))))
        throw std::runtime_error("division range");
    const double ratio=left.value/right.value;
    const double width=(left.error+std::abs(ratio)*right.error)/denom;
    // A lost numerator ulp of 2^-1074 can grow to 2^-574 on division.
    const Bound result=rounded(ratio,width,0x1p-550);
    if (!std::isfinite(result.value) || !std::isfinite(result.error))
        throw std::runtime_error("nonfinite quotient ball");
    return result;
}
inline Bound operator*(Bound left,double right) { return left*Bound(right); }
inline Bound operator*(double left,Bound right) { return Bound(left)*right; }
inline Bound operator/(Bound left,double right) { return left/Bound(right); }
inline Bound operator/(double left,Bound right) { return Bound(left)/right; }
inline Bound natural(Bound arg) {
    if (!(arg.value>arg.error)) throw std::runtime_error("logarithm domain");
    double value=logarithm(arg.value);
    return rounded(value,0x1p-44*(1+std::abs(value))+arg.error/(arg.value-arg.error));
}
inline Bound expb(Bound arg) {
    if (!(arg.error<.25)) throw std::runtime_error("broad exponent");
    double value=exponential(arg.value);
    return rounded(value,value*(0x1p-40+2*arg.error));
}
inline Bound sqrtb(Bound arg) {
    if (!(arg.value>0 && arg.error<arg.value)) throw std::runtime_error("root domain");
    double value=std::sqrt(arg.value);
    return rounded(value,arg.error/value);
}
inline Bound powerb(Bound arg,Bound exponent) { return expb(natural(arg)*exponent); }
inline Bound entropyb(double prob) {
    if (prob==0 || prob==1) return 0;
    Bound other=Bound(1)-prob;
    return -prob*natural(prob)-other*natural(other);
}
}
