#pragma once
#include "outward.hpp"
#include <atomic>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <thread>
#include <vector>

using namespace std;
using namespace outward;

constexpr int nshape=20,nprice=16,nmotion=35;
constexpr double huge=1.e150;
constexpr array<int,9> powers={5,7,10,16,28,28,50,50,100};
constexpr array<double,3> anchors={1.6,2.5,3.6};
using Prices=array<double,nprice>;

void check(bool test) {
    if (!test) throw runtime_error("invalid certificate data");
}

inline Bound decimal(double number) { return {number,room*abs(number)}; }
inline Bound sqb(Bound arg) { return arg*arg; }
inline double up2(double value) { return up(square(value)); }
inline double down2(double value) { return max(0.,down(square(value))); }

struct Segment {
    double lo,hi;
    double mid() const { return .5*(lo+hi); }
    double width() const { return hi-lo; }
    bool less(double top) { hi=min(hi,top);return lo<=hi; }
    bool more(double bottom) { lo=max(lo,bottom);return lo<=hi; }
};

using Edge=array<Segment,7>;
struct Profile { Segment joint,first,second,arrow,contact; };

struct Node {
    double motion,gate;
    Prices price;
};

struct Shape {
    double lower,upper,scale,norm,alpha,smallest;
    vector<double> field;
    array<double,9> cost;
};

struct Data {
    array<Node,nmotion> knots;
    array<Shape,nshape> shapes;
    array<array<double,2>,25> tangents;
    vector<double> nodes;
    void load(const char *file) {
        ifstream input(file);
        int motions,labels,count;
        check(bool(input>>motions>>labels>>count) && motions==nmotion && labels==nshape && count>2 && count<=1000);
        auto next=[&]() {
            long long val;
            check(bool(input>>val) && val>-(1LL<<53) && val<(1LL<<53));
            return double(val)*0x1p-40;
        };
        for (auto &term:knots) {
            term.motion=next();
            term.gate=next();
            for (auto &amount:term.price) amount=next();
        }
        knots[0].motion=5*0x1p-63;
        knots[0].gate=0x1p-64;
        nodes.resize(count);
        for (auto &value:nodes) value=next();
        check(nodes[0]==0 && is_sorted(nodes.begin(),nodes.end()));
        for (auto &label:shapes) {
            label.lower=next();label.upper=next();label.scale=next();
            label.norm=next();label.alpha=next();label.smallest=next();
            label.field.resize(count);
            for (auto &value:label.field) value=next();
            check(is_sorted(label.field.begin(),label.field.end()));
            for (int idx=0;idx<9;idx++) {
                double strength=next();
                check(strength==powers[idx]);
                label.cost[idx]=next();
                double free=next();
                if (idx==4 || idx==6) label.cost[++idx]=free;
            }
        }
        check(next()==0);
        tangents[0]={1.,1.};
        for (int idx=1;idx<25;idx++) {
            double arg=.002*pow(3000.,(idx-1)/23.);
            Bound unit=Bound(1)+2*arg;
            Bound slope=natural(unit)/(2*arg);
            Bound debit=(slope-1/unit)/arg;
            tangents[idx]={(slope+arg*debit).lower(),debit.upper()};
        }
    }
    double curve(int label,double arg) const {
        const auto &values=shapes[label].field;
        if (arg>=nodes.back()) return values.back();
        int idx=int(upper_bound(nodes.begin(),nodes.end(),max(0.,arg))-nodes.begin())-1;
        double delta=down(values[idx+1]-values[idx]);
        double ratio=down(down(arg-nodes[idx])/up(nodes[idx+1]-nodes[idx]));
        return down(values[idx]+down(positive(delta)*positive(ratio)));
    }
};

Data data_set;

inline bool contract(Edge &box,Profile &out) {
    auto &[high,low,size,rate,bias,excess,pressure]=box;
    auto &[joint,first,second,arrow,contact]=out;
    if (!low.less(high.hi) || !high.more(low.lo)) return false;
    for (int pass=0;pass<3;pass++) {
        double coefficient=down(1-2*up2(up(1-rate.lo)));
        if (!bias.less(min(1.,size.hi)) || !bias.more(down(coefficient*(coefficient>0?size.lo:size.hi)))) return false;
        double denomlo=down(1-up(bias.hi*(bias.hi>0?low.hi:low.lo)));
        double denomhi=up(1-down(bias.lo*(bias.lo>0?low.lo:low.hi)));
        double fmin=down(1-high.hi),fmax=up(1-high.lo);
        double vmin=down(1-low.hi),vmax=up(1-low.lo);
        first={down(vmin/up(1-down(bias.lo*low.hi))),min(1.,up(vmax/down(1-up(bias.hi*low.lo))))};
        second={down(fmin/denomhi),min(1.,up(fmax/denomlo))};
        if (!first.more(down(1./35)) || !second.more(down(1./35))) return false;
        joint={max(down(fmin*first.lo),down(vmin*second.lo)),min(1.,min(up(fmax*first.hi),up(vmax*second.hi)))};
        if (joint.lo>joint.hi) return false;
        double bottom=bias.hi>0?low.lo:low.hi;
        double maximum=min(1.,(Bound(high.hi)+bias.hi*(Bound(1)-high.hi)*(Bound(1)-bottom)/(Bound(1)-Bound(bias.hi)*bottom)).upper());
        if (maximum<=0) return false;
        double cap=clamp(.5,high.lo,high.hi);
        double sqrate=down2(rate.lo);
        double scaled=down(low.lo*sqrate),leftover=up(1-joint.lo);
        double floor=down(rate.lo*down(2-rate.lo));
        if (!size.less(min({up(1/second.lo),up(maximum/floor),up(up(cap*up(1-cap))/down(low.lo*joint.lo)),
                  up(leftover/down(excess.lo*scaled)),up(joint.hi/scaled)}))) return false;
        if (!size.more(down(0x1p-60/up(low.hi*joint.hi)))) return false;
        double target=min(1.,up(maximum/size.lo));
        double mass=down(size.lo*low.lo);
        if (!rate.less(min({up(1/size.lo),rootup(up(leftover/down(excess.lo*mass))),rootup(up(joint.hi/mass)),
                    up(target/down(1+rootdn(positive(down(1-target)))))}))) return false;
        double difference=down(down(floor*size.lo)-high.hi);
        if (!bias.more(down(difference/(difference>0?joint.hi:joint.lo)))) return false;
        double base=up(up(up(1-bias.lo)*up(up(high.hi+denomhi)-1))/down(size.lo*denomlo));
        if (base<0 || !rate.more(down(1-up(17.5*rootup(base))))) return false;
        contact={down(rate.lo*rootdn(down(mass/joint.hi))),min(1.,up(rate.hi*rootup(up(up(size.hi*low.hi)/joint.lo))))};
        arrow={down(rate.lo*mass),min(low.hi,up(up(rate.hi*size.hi)*low.hi))};
        if (contact.lo>contact.hi || arrow.lo>arrow.hi) return false;
        if (!excess.less(up(leftover/down(mass*sqrate)))) return false;
        if (!pressure.more(max(4*down2(contact.lo),4*down(down(32/up(excess.hi-7))-3)))) return false;
        if (!excess.more(down(7+down(32/up(3+pressure.hi/4))))) return false;
        double height=up(up(fmax+vmax)*.5+up(up(up(6.55)*up(1-contact.lo))*joint.hi));
        if (rootdn(down(mass*joint.lo))>height) return false;
        double lower=positive(down(down(1-rate.hi)-rootup(positive(up(up(maximum/size.lo)-floor)))));
        double odd=up(1-rate.lo),upper=min(odd,rootup(base));
        if (lower>upper) return false;
        auto possible=[&](double frac,double amount) {
            double room=max(0x1p-60,up(1-frac));
            double trial=clamp(odd*room,lower,upper);
            double slope=2*down(down(trial/room)-odd);
            double debit=down(1-up(up2(trial)/room));
            return down(amount*down(debit+down(slope*(slope>=0?lower:upper))))<=1;
        };
        if (!possible(first.lo,down(mass/high.hi)) || !possible(second.lo,size.lo)) return false;
    }
    return true;
}

inline double penalty(double trial) {
    if (trial<.03) {
        return (sqb(trial)*trial*(Bound(1)/3+trial*(.25+trial*(decimal(.2)+trial/(6*(Bound(1)-trial)))))).upper();
    }
    return (-natural(Bound(1)-trial)-trial-.5*sqb(trial)).upper();
}

double trial_for(double level) {
    double logit=max(level/3,level);
    for (int iter=0;iter<4;iter++) logit-=(3*logit-2*log1p(exp(logit))-level)/(3-2/(1+exp(-logit)));
    return clamp(1/(1+exp(-logit)),1.e-24,1-1.e-12);
}

double needed(const Edge &box,const Profile &out) {
    const auto &[high,low,size,rate,bias,excess,pressure]=box;
    double joint=out.joint.lo;
    double theta=((sqb(Bound(1)-joint)+sqb(positive(down(down(1-joint)-2*out.arrow.hi))))/(12*sqb(Bound(1)+joint))).lower();
    double scale=((Bound(1)+joint)/(2*joint)*expup(-theta)).upper();
    double length=max(1.e-16,up(up(up(high.hi-out.arrow.lo)*positive(up(1-down(size.lo*rate.lo))))/down(size.lo*joint)));
    double unit=up(1+logup(scale))*.5;
    double chosen=trial_for(log(max(1.e-55,length*(1-rate.mid())/(scale*rate.mid()))));
    double best=huge;
    for (double value:{chosen,trial_for(log(max(1.e-55,length*(1-rate.hi)/(scale*rate.hi))))}) {
        double plain=up(.5*logup(length)-logdn(value));
        double pair=up(unit+up(up(scale*penalty(value))/length));
        double end=pair>plain?rate.hi:rate.lo;
        best=min(best,((Bound(1)-end)*plain+Bound(end)*pair).upper());
    }
    return best;
}

double matching(const Edge &box,const Profile &out) {
    const auto &[high,low,size,rate,bias,excess,pressure]=box;
    Bound cost=decimal(.47125)*(Bound(3)+Bound(pressure.hi)/4)+decimal(.025)*(Bound(pressure.hi)+4);
    double upper=rootup(up(up(size.hi*low.hi)/out.joint.hi));
    double aim=min(2.085/cost.value,down(down(.186)/up(rate.lo*upper)));
    double limit=min(down(2.35),positive(((decimal(4.17)-cost*aim)*aim*rate.lo/out.joint.hi).lower()));
    auto terms=[](Segment range) {
        double point=clamp(4./7,range.lo,range.hi);
        auto power=[](double arg) {
            Bound part=1+3.5*Bound(arg);
            return part*sqrtb(part);
        };
        return array<Bound,3>{.25*point/power(point)+0x1p-50,range.hi*.5,.25*range.hi*power(range.hi)};
    };
    auto left=terms(high),right=terms(low);
    double constant=(left[0]+right[0]).upper(),linear=(left[1]+right[1]-out.arrow.lo).upper(),quadratic=(left[2]+right[2]).upper();
    double price=0;
    for (auto [base,slope]:data_set.tangents) {
        double debit=up(constant+up(slope*up(linear+up(slope*quadratic))));
        double weight=min(limit,base/(2*debit));
        price=max(price,.5*down(weight*down(base-up(weight*debit))));
    }
    double whole=.5*logdn(down(1+down(excess.lo*down2(out.contact.lo))));
    double share=min(down(1/high.hi),down(down(.5/up(high.hi+out.arrow.hi))+down(.5/up(low.hi+out.arrow.hi))));
    Bound first=.25*natural(1+decimal(4.7)*high.hi),second=.25*natural(1+decimal(4.7)*low.hi);
    Bound lift=Bound(out.arrow.lo)*positive(min(price,(second/low.hi).lower()));
    double both=(positive(min(price,(first/high.hi).lower()))+Bound(share)*positive((whole+lift-first-second).lower())).lower();
    double one=down(share*positive((whole+lift-second).lower()));
    double neither=down(share*positive(whole));
    auto adjustment=[](Segment input,Bound margin) {
        Bound gain=(Bound(margin.lower()<0?input.hi:input.lo)-decimal(.21))/decimal(.16);
        double scale=clamp(margin.lower()<0?gain.upper():gain.lower(),0.,1.);
        return margin*scale*decimal(.97);
    };
    return positive((both+adjustment(high,Bound(one)-both)+adjustment(low,Bound(neither)-one)).lower());
}

double reward(double price,double fixed) {
    if (price<=0) return 0;
    Bound loss=entropyb(fixed);
    double best=positive((price-loss-(Bound(1)-fixed)*natural(34)).lower());
    if (fixed<up(1./35)) best=positive(down(price-logup(35.)));
    if (price>-logdn(fixed) && price>1.e-9) {
        double sub=logup(up(1-expdn(-price)));
        best=max(best,(Bound(fixed)*price-loss-(Bound(1)-fixed)*sub).lower());
    }
    return best;
}

inline double center_reward(int strength,double gain,double height) {
    double arg=down(down(down(0.8164965809277259*strength)*height)*gain);
    Bound value=Bound(1)+arg;
    return 4*(natural(value)-decimal(.577216)+(decimal(.325)+sqb(arg)/15)/sqb(value)-natural(height)).lower();
}

double charge_limit(double motion) {
    return motion>=down(34./35)?logup(35):(entropyb(motion)+motion*natural(34)).upper();
}

struct Row {
    Segment motion,ratio;
    int index;
    Bound start,end;
    double mass,power,charge,frac,upper,remaining;
    array<double,2> rest;
    array<bool,9> active;
    array<array<double,9>,nshape> rewards;
    array<bool,nshape> cached{};
    array<array<double,2>,nshape> rate;
    const Node &first() const { return data_set.knots[index]; }
    const Node &last() const { return data_set.knots[index+1]; }
    Bound interpolate(double initial,double final,Bound percent) const { return initial+percent*(Bound(final)-initial); }
    Row(const Edge &box,const Profile &out,int slot,bool large):motion(box[large?0:1]),index(slot) {
        const auto &[high,low,size,travel,bias,excess,pressure]=box;
        Segment other=box[large?1:0];
        const Node &left=first(),&right=last();
        Bound width=Bound(right.motion)-left.motion;
        ratio={max(0.,((Bound(motion.lo)-left.motion)/width).lower()),min(1.,((Bound(motion.hi)-left.motion)/width).upper())};
        start=interpolate(left.gate,right.gate,(Bound(motion.lo)-left.motion)/width);
        end=interpolate(left.gate,right.gate,(Bound(motion.hi)-left.motion)/width);
        auto label=large?out.first:out.second;
        frac=label.lo;upper=label.hi;
        double minratio=large?max(1.,down(high.lo/low.hi)):1.;
        mass=down(minratio/up(size.hi*travel.hi));
        charge=charge_limit(other.hi);
        Bound limit=powerb(decimal(.02),decimal(.7));
        Bound absolute=-decimal(.65)*natural(size.hi)-decimal(.3)*natural(travel.hi)-decimal(.35)*(natural(out.joint.hi)+charge);
        absolute=absolute+(large?natural(high.lo)-decimal(.65)*natural(low.hi):decimal(.35)*natural(low.lo));
        power=(min((mass*limit).lower(),expdn(absolute.lower()))/(8.5*powerb(decimal(.02),decimal(.2)))).lower();
        remaining=-logdn(down(1-motion.hi));
        Prices amount{};
        for (int idx=0;idx<9;idx++) active[idx]=max(left.price[idx+1],right.price[idx+1])>0;
        double odd=positive(down(1-travel.hi));
        double cut=max(0x1p-90,min(odd,up(up(travel.hi*up(1-frac))/frac)));
        double additional=odd>0?(sqb(Bound(odd)+cut)/cut).lower():0;
        Bound fee=2-Bound(1)/frac;
        amount[10]=(size.lo*(large?Bound(low.lo)/high.hi:Bound(1))*(1+Bound(travel.lo)*additional)-2+fee*(fee.lower()<0?travel.hi:travel.lo)).lower();
        amount[11]=-1;
        if (frac>.5+1.e-12 && max(left.price[11],right.price[11])>0) {
            double odds=down(motion.lo/up(1-motion.lo)),top=up(motion.hi/down(1-motion.hi));
            double lower=min(1.,rootdn(down(odds/15))),higher=min(1.,rootup(up(top/15)));
            double left_bound=down(excess.lo*down2(out.contact.lo));
            double lift=min(left_bound,down(15*min((2*lower*Bound(out.contact.lo)-sqb(lower)).lower(),(2*higher*Bound(out.contact.lo)-sqb(higher)).lower())));
            Bound portion=2*Bound(frac)-1;
            double minimum=down(down(1.3)*min(3.,odds));
            double maximum=up(up(1.3)*min(3.,top));
            Bound addition=(Bound(1)-frac)/(decimal(.8)*min(1.,odds)*portion);
            Bound base=1/((Bound(1)-motion.hi)*portion)-1;
            auto test=[&](double price) {
                double debit=(.5*((base-price)/minimum+Bound(maximum)*104/445)+decimal(.2)*min(top,1.)).upper();
                double num=down(down(lift)-debit);
                if (num<=0 || price<lift) return 0.;
                return down(num/(price+addition-debit).upper());
            };
            double loss=min(test(left_bound),test(min(up(up(1/out.joint.lo)-1),up(excess.hi*up2(out.contact.hi)))));
            amount[11]=down(down(mass*min(1.,loss))-1);
        }
        for (int idx=0;idx<3;idx++) {
            Bound anchor=anchors[idx];
            amount[12+idx]=-1;
            if (other.hi>down(.46) || max(left.price[12+idx],right.price[12+idx])==0) continue;
            Bound theta=other.hi/(Bound(1)-2*other.hi);
            double cross=min(up(up(1/out.joint.lo)-1),up(up(excess.hi-11)*up2(out.contact.hi)));
            Bound level=Bound(pressure.lo)-.25*cross;
            amount[12+idx]=(mass*((2*anchor*level-sqb(anchor))/3-2*theta)/(16-2*theta)-1).lower();
            amount[12+idx]=max(-1.,amount[12+idx]);
        }
        Bound debit=1-Bound(.5)/upper;
        Bound cost=1-debit*(debit.upper()>=0?travel.hi:travel.lo);
        Bound worst=1-Bound(.5)/frac;
        amount[15]=(out.arrow.lo/(Bound(1)-motion.lo)*sqb(cost)/(Bound(1.5)-frac)-1+worst*(worst.lower()<0?travel.hi:travel.lo)).lower();
        for (int lane=0;lane<2;lane++) {
            auto &prices=lane?right.price:left.price;
            Bound result=0;
            for (int idx=0;idx<nprice;idx++) result=result+prices[idx]*Bound(idx<10?-1.:amount[idx]);
            rest[lane]=result.lower();
        }
        for (int label_id=0;label_id<nshape;label_id++) {
            double part=down(power*data_set.shapes[label_id].lower);
            for (int lane=0;lane<2;lane++) rate[label_id][lane]=down(rest[lane]+down(part*(lane?right:left).price[0]));
        }
    }
    double fraction(double origin) const {
        return min((start*origin/motion.lo).lower(),(end*origin/motion.hi).lower());
    }
    double bill(int src,int dst,double gain,double other) {
        const auto &source=data_set.shapes[src];
        if (!cached[dst]) {
            cached[dst]=true;
            for (int idx=0;idx<9;idx++) {
                if (!active[idx]) continue;
                double price=center_reward(powers[idx],gain,data_set.shapes[dst].upper);
                double fixed=(idx==5 || idx==7)?down(1-other):frac;
                rewards[dst][idx]=down(mass*reward(price,fixed));
            }
        }
        double left=rate[src][0],right=rate[src][1];
        for (int idx=0;idx<9;idx++) {
            if (!active[idx] || rewards[dst][idx]<=0) continue;
            double denom=(idx==5 || idx==7)?source.cost[idx]:up(source.cost[idx]+remaining);
            double term=down(rewards[dst][idx]/denom);
            left=down(left+down(first().price[idx+1]*term));
            right=down(right+down(last().price[idx+1]*term));
        }
        return interpolate(left,right,left<right?ratio.lo:ratio.hi).lower();
    }
};

struct Panel {
    const Edge &box;
    const Profile &out;
    Row first,second;
    double gain,cross,paid,need,one,two;
    Panel(const Edge &edge,const Profile &profile,int top,int bottom):box(edge),out(profile),first(edge,profile,top,true),second(edge,profile,bottom,false) {
        const auto &[high,low,size,rate,bias,excess,pressure]=box;
        double boost=rootdn(rootdn(max({1.,down(down(87-excess.hi)/32),down(down(111-excess.hi)/48)})));
        gain=down(boost*rootdn(out.contact.lo));
        cross=min(up(up(1/out.joint.lo)-1),up(up(excess.hi-11)*up2(out.contact.hi)));
        paid=down(down(1-first.end.upper())*matching(box,out));
        need=needed(box,out);
        auto quarter=[](double value) { return rootdn(rootdn(value)); };
        auto three=[](double value) { return rootup(up(value*rootup(value))); };
        double units=down(boost/up(up(rootup(rate.hi)*rootup(rootup(out.joint.hi)))*three(size.hi)));
        one=down(units*max(down(high.lo/three(low.hi)),quarter(high.lo)));
        two=down(units*quarter(low.lo));
    }
    bool impossible(int src,int dst) const {
        auto &left=data_set.shapes[src],&right=data_set.shapes[dst];
        double joint=down(down(down(0.8164965809277259*left.lower)*right.lower)*gain);
        auto reject=[&](const Shape &label,double height) {
            if (joint>label.norm || cross<down(label.smallest*box[6].lo)) return true;
            if (label.alpha==0) return false;
            double scale=down(height/up(2.214)),cost=up(cross/down(4*label.alpha*label.norm));
            double mass=down(joint/label.norm);
            if (cost>=1 || mass<=scale*cost) return false;
            double trial=clamp(log(mass/(scale*cost))/(1-cost),0.,500.);
            return down(down(scale*expdn(-up(cost*trial)))+down(mass*down(1-expup(-trial))))>1;
        };
        return reject(left,right.lower) || reject(right,left.lower);
    }
    double naive(int src,int dst) {
        auto &left=data_set.shapes[src],&right=data_set.shapes[dst];
        double origin=left.field.front();
        double large=data_set.curve(src,down(down(one*right.scale)/left.scale));
        double small=data_set.curve(dst,down(down(two*left.scale)/right.scale));
        Bound stay=first.fraction(origin)+Bound(second.fraction(small))+second.start*positive(down(large-origin))/box[0].hi;
        return (paid+.5*stay+first.bill(src,dst,gain,box[1].hi)+second.bill(dst,src,gain,box[0].hi)-need).lower();
    }
};
