#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cfloat>
#include <cfenv>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>

#ifdef __FAST_MATH__
#error fast math invalidates the enclosures
#endif

namespace outward {
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);
static_assert(FLT_EVAL_METHOD==0 && std::numeric_limits<double>::radix==2 &&
              std::numeric_limits<double>::digits==53 && std::numeric_limits<double>::max_exponent==1024);
constexpr double tiny=0x1p-900;
constexpr double room=0x1p-50;
constexpr double twolog=0x1.62e42fefa39efp-1;

inline double up(double value) { return value+(std::abs(value)*room+tiny); }
inline double down(double value) { return value-(std::abs(value)*room+tiny); }
inline double square(double value) { return value*value; }
inline double positive(double value) { return std::max(0.,value); }

// Fast log for choosing proposals and numerical tangent centers.
// Each accepted tangent is re-evaluated with interval arithmetic by default.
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

// From here on use explicit two-sided enclosures, including for elementary functions.
template<bool upper> inline double direct(double x) {
    if constexpr (upper) return up(x);
    return down(x);
}
struct Bound {
    double l,h;
    Bound(double x=0.):l(x),h(x){}
    Bound(double a,double b):l(a),h(b){}
    double lower() const { return l; }
    double upper() const { return h; }
};
// A >= B, 1 <= B <= A <= 2, hence A-B is exact. The positive atanh
// series uses t=(A-B)/(A+B). After the term 1/d, the tail inside
// that Horner bracket is <= t^2 / ((d+2)(1-t^2)) <= t^2/4.
template<bool upper,int degree> inline double logpart(double A,double B) {
    static_assert(degree>=7 && degree%2==1);
    if (A==B) return 0.;
    double t=direct<upper>((A-B)/direct<!upper>(A+B));
    double x=direct<upper>(t*t);
    if (!(t>0. && x>=0. && x<=.125)) throw std::runtime_error("log reduction");
    double s=direct<upper>(1./degree);
    if constexpr (upper) s=up(s+.25*x);
    for (int j=degree-2;j>=1;j-=2)
        s=direct<upper>(direct<upper>(1./j)+direct<upper>(x*s));
    return direct<upper>((2*t)*s);
}
inline const auto certified_log_table=[] {
    if (std::fegetround()!=FE_TONEAREST) throw std::runtime_error("rounding mode");
    std::array<Bound,129> result{};
    for (int i=0;i<=128;i++) {
        double x=1+i/128.;
        result[i]={logpart<false,31>(x,1.),logpart<true,31>(x,1.)};
    }
    return result;
}();
template<bool upper> inline double directedlog(double value) {
    if (!(value>=0x1p-900 && value<=0x1p900)) throw std::runtime_error("log domain");
    uint64_t bits;
    std::memcpy(&bits,&value,8);
    int power=int(bits>>52)-1023,idx=int(bits>>45)&127;
    bits=(bits&((uint64_t(1)<<52)-1))|(uint64_t(1023)<<52);
    double mantissa;
    std::memcpy(&mantissa,&bits,8);
    const auto& c=certified_log_table[idx];
    const auto& d=certified_log_table[128];
    double add=logpart<upper,7>(mantissa,1+idx/128.);
    double base=direct<upper>(power*((upper==(power>=0))?d.h:d.l));
    return direct<upper>(base+direct<upper>((upper?c.h:c.l)+add));
}
inline double logup(double x){return directedlog<true>(x);}
inline double logdn(double x){return directedlog<false>(x);}

// For 0 <= x <= 3/8, factor out x^16/16! at the last retained term.
// Its multiplier lies in [1, 1/(1-x/17)] inside [1, 17/16].
template<bool upper> inline double pos_exp(double x) {
    if (!(x>=0. && x<=.375)) throw std::runtime_error("exp reduction");
    if (x==0.)return 1.;
    double y=upper?1.0625:1.;
    for(int d=16;d>0;d--)
        y=direct<upper>(1.+direct<upper>(y*direct<upper>(x/d)));
    return y;
}
template<bool upper> inline double directedexp(double x) {
    if (!(x>=-600 && x<=600)) throw std::runtime_error("exp domain");
    int k=int(std::nearbyint(x/twolog)); // only a choice of integer
    const auto& d=certified_log_table[128];
    double offset=direct<!upper>(k*((upper==(k>=0))?d.l:d.h));
    double y=direct<upper>(x-offset);
    double r=y>=0.?pos_exp<upper>(y):direct<upper>(1./pos_exp<!upper>(-y));
    if (!(k>=-900 && k<=900)) throw std::runtime_error("exp power");
    return std::ldexp(r,k); // exact, always normal
}
inline double expup(double x){return directedexp<true>(x);}
inline double expdn(double x){return directedexp<false>(x);}
inline double rootdn(double x){return std::max(0.,down(std::sqrt(x)));}
inline double rootup(double x){return up(std::sqrt(x));}

inline Bound operator-(Bound x){return {-x.h,-x.l};}
inline Bound operator+(Bound x,Bound y){return {down(x.l+y.l),up(x.h+y.h)};}
inline Bound operator-(Bound x,Bound y){return x+(-y);}
inline Bound operator*(Bound x,Bound y){
    double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
    return {down(std::min({a,b,c,d})),up(std::max({a,b,c,d}))};
}
inline Bound operator/(Bound x,Bound y){
    if (!(y.l>0.)) throw std::runtime_error("positive denominator");
    return x*Bound(down(1./y.h),up(1./y.l));
}
inline Bound natural(Bound x){return {logdn(x.l),logup(x.h)};}
}
