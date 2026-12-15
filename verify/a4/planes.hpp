#pragma once
#include "compact.hpp"

struct Plane {
    double base,error;
    array<double,7> slope;
    Plane()=default;
    Plane(double val):base(val),error(0),slope{} {}
    Plane(Bound value):base(value.value),error(value.error),slope{} {}
    Plane(Segment range,int axis):base(range.mid()),error(0x1p-46*(abs(range.lo)+abs(range.hi))+tiny),slope{} {
        slope[axis]=.5*range.width();
    }
    double norm() const {
        double result=0;
        for (auto item:slope) result+=abs(item);
        return result;
    }
    double radius() const { return (error+norm())*(1+0x1p-47)+tiny; }
    double low() const { return down(base-radius()); }
    double high() const { return up(base+radius()); }
    double magnitude() const { return up(abs(base)+radius()); }
    Plane &operator+=(const Plane &other) {
        base+=other.base;
        for (int col=0;col<7;col++) slope[col]+=other.slope[col];
        error+=other.error;
        error+=0x1p-45*(abs(base)+error+norm())+tiny;
        return *this;
    }
    Plane &operator-=(const Plane &other) {
        base-=other.base;
        for (int col=0;col<7;col++) slope[col]-=other.slope[col];
        error+=other.error;
        error+=0x1p-45*(abs(base)+error+norm())+tiny;
        return *this;
    }
    Plane &operator*=(double gain) {
        base*=gain;
        for (auto &value:slope) value*=gain;
        error*=abs(gain);
        error+=0x1p-45*(abs(base)+error+norm())+tiny;
        return *this;
    }
    Plane negated() const {
        Plane result=*this;
        result.base=-base;
        for (auto &term:result.slope) term=-term;
        return result;
    }
    void improve(const Plane &extra,bool bonus=false) {
        if (bonus && extra.low()>=0) { *this+=extra;return; }
        if (bonus?extra.high()<=0:extra.low()>=0) return;
        double best=low(),gain=0;
        for (int col=0;col<7+int(bonus);col++) {
            double trial=1;
            if (col<7) {
                if (extra.slope[col]==0 || slope[col]==0) continue;
                trial=-slope[col]/extra.slope[col];
                if (bonus?!(trial>0 && trial<1):!(trial<0 && trial>-1.e6)) continue;
            }
            double score=base+trial*extra.base;
            for (int idx=0;idx<7;idx++) score-=abs(slope[idx]+trial*extra.slope[idx]);
            if (score>best) best=score,gain=trial;
        }
        if (gain!=0) {
            Plane change=extra;
            change*=gain;
            *this+=change;
        }
    }
};

Plane operator+(Plane left,const Plane &right) { return left+=right; }
Plane operator-(Plane left,const Plane &right) { return left-=right; }
Plane operator-(const Plane &input) { return input.negated(); }
Plane operator*(Plane left,double gain) { return left*=gain; }
Plane operator*(double gain,Plane right) { return right*=gain; }
Plane operator*(Plane left,Bound gain) {
    double cost=up(left.magnitude()*gain.error);
    left*=gain.value;
    left.error=up(left.error+cost);
    return left;
}
Plane operator*(Bound gain,Plane right) { return right*gain; }
Plane operator/(Plane input,double amount) { return input*(Bound(1)/amount); }
Plane operator/(Plane input,Bound amount) { return input*(1/amount); }

Plane product(const Plane &left,const Plane &right) {
    double cost=up(left.radius()*right.radius());
    return left*right.base+right*left.base-Plane(up(up(left.base*right.base)+cost));
}
Plane major(const Plane &left,const Plane &right) { return -product(-left,right); }

Plane hinge(Plane input) {
    double width=input.radius();
    if (input.base>=width) return input;
    if (input.base<=-width) return 0.;
    return input*clamp(.5+.5*input.base/width,0.,1.);
}

Plane chord_pos(Plane input) {
    double lower=input.low(),upper=input.high();
    if (lower>=0) return input;
    if (upper<=0) return 0.;
    return (input-lower)*up(upper/down(upper-lower));
}
Plane lesser(const Plane &left,const Plane &right) { return left-chord_pos(left-right); }

Plane minor_exp(Plane input) {
    double width=input.radius();
    double trial=width<.95?input.base:down(input.low()+1);
    return (input-Plane(trial)+1)*expdn(trial);
}
Plane upper_exp(const Plane &input) {
    double width=max(1.e-6,input.radius());
    double left=expup(down(input.base-width)),right=expup(up(input.base+width));
    double start=down(input.base-width),finish=up(input.base+width);
    return left+(input-start)*up(positive(up(right-left))/down(finish-start));
}
Plane upper_log(const Plane &input) {
    double trial=max(1.e-70,input.base);
    return input/trial+up(logup(trial)-1);
}
Plane lower_log(const Plane &input) {
    double width=max(1.e-6*input.base,input.radius());
    double start=down(input.base-width),finish=up(input.base+width);
    if (start<0x1p-300) throw runtime_error("log plane domain");
    double left=logdn(start),right=logdn(finish);
    return left+(input-start)*positive(down(down(right-left)/up(finish-start)));
}
Plane softplus(const Plane &input) {
    Bound point=expb(input.base);
    return Plane(natural(1+point))+(input-input.base)*(point/(1+point));
}
struct Range {
    Plane lo,hi;
    Range()=default;
    Range(Plane point):lo(point),hi(point) {}
    Range(Plane left,Plane right):lo(left),hi(right) {}
    Range logged() const { return {lower_log(lo),upper_log(hi)}; }
};
Range operator+(const Range &left,const Range &right) { return {left.lo+right.lo,left.hi+right.hi}; }
Range operator-(const Range &left,const Range &right) { return {left.lo-right.hi,left.hi-right.lo}; }

Plane signed_product(const Range &left,const Plane &right) {
    if (right.low()>=0) return product(left.lo,right);
    if (right.high()<=0) return product(left.hi,right);
    return product(.5*(left.lo+left.hi),right)-.5*up(positive((left.hi-left.lo).high())*right.magnitude());
}

struct Motion {
    const Row &row;
    Plane value,gate;
    Range logged,fixed,ratio;
    array<Plane,nprice> price;
    Motion(const Row &input,int axis):row(input),value(input.motion,axis) {
        logged=Range(value).logged();
        fixed=Range(1-value).logged();
        const auto &first=row.first(),&last=row.last();
        Bound width=Bound(last.motion)-first.motion;
        Plane offset=(value-first.motion)/width;
        auto interpolate=[&](double left,double right) {
            if (left==right) return Plane(left);
            return left+offset*(Bound(right)-left);
        };
        gate=interpolate(first.gate,last.gate);
        for (int idx=0;idx<nprice;idx++) price[idx]=interpolate(first.price[idx],last.price[idx]);
        Bound gain=(Bound(last.gate)-first.gate)/width;
        Bound bias=first.gate-first.motion*gain;
        Plane lower=minor_exp(-logged.hi),upper=upper_exp(-logged.lo);
        if (bias.lower()>=0) ratio={Plane(gain)+bias*lower,Plane(gain)+bias*upper};
        else if (bias.upper()<=0) ratio={Plane(gain)+bias*upper,Plane(gain)+bias*lower};
        else ratio={Plane(row.fraction(1)),Plane(-row.fraction(-1))};
    }
};

Plane log_axis(Segment range,int axis) { return Plane({logdn(range.lo),logup(range.hi)},axis); }

Plane linear_field(int label,Plane target) {
    const auto &nodes=data_set.nodes;
    const auto &curve=data_set.shapes[label].field;
    double center=exp(target.base),lo=expdn(target.low()),hi=expup(target.high());
    auto iter=lower_bound(nodes.begin()+1,nodes.end(),center);
    if (iter==nodes.end()) return data_set.curve(label,lo);
    int idx=iter-nodes.begin();
    double slope=center*(curve[idx]-curve[idx-1])/(nodes[idx]-nodes[idx-1]);
    if (slope<=0 || hi>lo*20) return data_set.curve(label,lo);
    double price=huge;
    idx=lower_bound(nodes.begin()+1,nodes.end(),lo)-nodes.begin();
    for (;idx<int(nodes.size()) && nodes[idx-1]<hi;idx++) {
        double left=nodes[idx-1],right=nodes[idx];
        double rate=positive(down(down(curve[idx]-curve[idx-1])/up(right-left)));
        double trial=rate>0?clamp(slope/rate,left,right):right;
        if (!(trial>0)) return data_set.curve(label,lo);
        Bound value=curve[idx-1]+rate*(Bound(trial)-left)-slope*natural(trial);
        Bound debit=rate-Bound(slope)/trial;
        double loss=min((debit*(Bound(left)-trial)).lower(),(debit*(Bound(right)-trial)).lower());
        price=min(price,down(value.lower()+loss));
    }
    if (hi>=nodes.back()) price=min(price,down(curve.back()-up(slope*target.high())));
    if (price==huge) return data_set.curve(label,lo);
    return price+slope*target;
}

Plane exposure(const Plane &excess) {
    Plane best=0;
    for (auto [zero,cost]:array<array<double,2>,2>{{{87,32},{111,48}}}) {
        double left=excess.low(),right=min(logdn(zero-cost),excess.high());
        if (left>=right) continue;
        if (right-left<1.e-8) {
            if (right==excess.high()) {
                double floor=.25*logdn(down(down(zero-expup(right))/cost));
                if (floor>best.base) best=floor;
            }
            continue;
        }
        double start=.25*logdn(down(down(zero-expup(left))/cost));
        double finish=.25*logdn(down(down(zero-expup(right))/cost));
        if (right<excess.high()) finish=0;
        if (start<=finish) continue;
        Plane trial=start+(excess-left)*down(down(finish-start)/down(right-left));
        if (trial.base>best.base) best=trial;
    }
    return best;
}

struct Bonuses {
    array<Plane,26> terms;
    int used=0;
    void add(Plane &total,const Plane &value) {
        if (value.low()>=0) total+=value;
        else if (value.high()>0) {
            check(used<int(terms.size()));
            terms[used++]=value;
        }
    }
    void apply(Plane &total) {
        for (int idx=0;idx<used;idx++) total.improve(terms[idx],true);
    }
};

Plane optional_gain(const Plane &price,const Plane &fixed) {
    double middle=clamp(fixed.base,.029,1-1.e-10);
    Bound part=Bound(1)-middle;
    Bound coeff=natural(Bound(34)*middle/part);
    Plane basic=price-Plane(entropyb(middle)+part*natural(34))+(fixed-middle)*coeff;
    if (price.base<=-log(middle) || price.base>60) return basic;
    double weight=positive((middle*exp(price.base)-1)/(1-middle));
    double left=price.low(),right=max(price.high(),left+1.e-6);
    if (left< -300 || right>300) return basic;
    double start=logup(up(1+up(weight*expup(-left))));
    double finish=logup(up(1+up(weight*expup(-right))));
    Plane result=fixed*natural(Bound(1)+weight)-start-(price-left)*((Bound(finish)-start)/(Bound(right)-left));
    return result.base>basic.base?result:basic;
}

struct Hull {
    const Panel &panel;
    const Edge &box;
    const Profile &out;
    Motion high,low;
    Plane size,rate,bias,excess,pressure;
    Range joint,arrow,contact,first,second;
    Plane gain,units,base,first_field,last_field,share;
    Bonuses additions;
    struct Account {
        Plane power,mass,fixed;
        array<array<Plane,9>,nshape> reward;
        array<bool,nshape> cached{};
        array<array<Plane,9>,nshape> weights;
        array<bool,nshape> calculated{};
    };
    Account primary,secondary;

    Hull(const Panel &input):panel(input),box(input.box),out(input.out),high(input.first,0),low(input.second,1),
        size(log_axis(box[2],2)),rate(log_axis(box[3],3)),bias(box[4],4),excess(log_axis(box[5],5)),pressure(box[6],6) {
        Range denom=Range(1-major(bias,low.value),1-product(bias,low.value)).logged();
        first=low.fixed-denom;
        second=high.fixed-denom;
        joint=high.fixed+first;
        arrow=low.logged+Range(size+rate);
        Range piece=low.logged+Range(size)-joint;
        contact={rate+.5*piece.lo,rate+.5*piece.hi};
        Plane boost=exposure(excess);
        gain=.5*contact.lo+boost;
        units=boost-.5*rate-.25*joint.hi-.75*size;
        first_field=units+high.logged.lo-.75*low.logged.hi;
        last_field=units+.25*low.logged.lo;
        share=product(low.gate,minor_exp(-high.logged.hi));
        if (share.low()<0) share=positive(down(panel.second.start.lower()/box[0].hi));
        base=product(1-high.gate,paid())-need();
        account(primary,high,low,first,true);
        account(secondary,low,high,second,false);
    }

    Plane need() const {
        auto residue=[](const Plane &point) {
            double trial=clamp(exp(point.base),1.e-50,.95);
            Bound part=Bound(1)-trial;
            return Plane(natural(part))-(point-Plane(natural(trial)))*(trial/part);
        };
        Plane length=high.logged.hi-size-joint.lo+residue(arrow.lo-high.logged.hi)+residue(size+rate);
        double point=out.joint.lo,cap=out.joint.hi;
        double adjust=((sqb(Bound(1)-cap)+sqb(positive(down(down(1-cap)-2*out.arrow.hi))))/(12*sqb(Bound(1)+cap))).lower();
        Plane scale=upper_log(1+upper_exp(joint.hi))-joint.lo-logdn(2.)-adjust;
        double constant=up(logup(up(up(1+point)/(2*point)))-adjust);
        if (scale.base>constant) scale=constant;
        double target=max(1.e-48,exp(length.base-scale.base)*(exp(-rate.base)-1));
        double trial=trial_for(log(target));
        Plane plain=.5*length-logdn(trial);
        Plane difference=.5*(1+scale)-plain;
        Range factor(minor_exp(rate),upper_exp(rate));
        return plain-signed_product(factor,-difference)+penalty(trial)*upper_exp(rate+scale-length);
    }

    Plane paid() const {
        Plane factor=(decimal(.47125)*(3+pressure/4)+decimal(.025)*(pressure+4))/decimal(2.085);
        double aim=min(1/factor.base,.186/exp(contact.hi.base));
        auto scaled=[&](double trial) {
            return decimal(2.085)*product(minor_exp(rate-joint.hi),2*trial-sqb(trial)*factor);
        };
        Plane cap;
        if (up(aim*expup(contact.hi.high()))<=down(.186)) cap=scaled(aim);
        else {
            double chosen=min(down(.186),aim*exp(contact.hi.base));
            Plane left=2*chosen*minor_exp(-.5*(low.logged.hi+size+joint.hi));
            Plane right=sqb(chosen)*major(factor,upper_exp(-arrow.lo));
            cap=decimal(2.085)*(left-right);
            double trial=min(1/factor.base,down(down(.186)/expup(contact.hi.high())));
            Plane alt=scaled(trial);
            if (alt.low()>cap.low()) cap=alt;
        }
        double best=0,intercept=1,slope=1,limit=0;
        auto mean=[](const Motion &source) {
            double value=source.value.base,scale=pow(1+3.5*value,-1.5);
            return array<double,3>{.25*value*scale,.5*value,.25*value/scale};
        };
        auto left=mean(high),right=mean(low);
        double constant=left[0]+right[0],linear=left[1]+right[1]-exp(arrow.lo.base),quadratic=left[2]+right[2];
        for (auto [begin,step]:data_set.tangents) {
            double debit=constant+step*(linear+step*quadratic);
            double ratio=begin/(2*debit);
            double weight=max(0.,min({down(2.35),ratio,cap.base}));
            double trial=.5*weight*(begin-weight*debit);
            if (trial>best) best=trial,intercept=begin,slope=step,limit=min(down(2.35),ratio);
        }
        auto price=[&](const Motion &source) {
            Plane motion=source.value;
            double center=motion.base;
            Bound scale=1+3.5*Bound(center),root=sqrtb(scale);
            Bound deriv=(1-1.75*Bound(center))/(sqb(scale)*root);
            Plane first=Plane(center/(scale*root))+deriv*(motion-center);
            double start=source.row.motion.lo,end=source.row.motion.hi;
            auto charge=[](double arg) {
                Bound level=1+3.5*Bound(arg);
                return arg*level*sqrtb(level);
            };
            Plane last(charge(start));
            if (end!=start) last+=(motion-start)*((charge(end)-charge(start))/(Bound(end)-start));
            return .25*(first+slope*(2*motion+slope*last));
        };
        Plane debit=price(high)+price(low)-slope*minor_exp(arrow.lo);
        Plane weight=lesser(cap,limit);
        Plane value=0;
        if (weight.low()>=0) value=hinge(.5*(intercept*weight-major(major(weight,weight),debit)));
        Plane whole=.5*softplus(excess+2*contact.lo);
        Plane ratio=lesser(minor_exp(-high.logged.hi),.5*(minor_exp(-upper_log(high.value+upper_exp(arrow.hi)))+
                            minor_exp(-upper_log(low.value+upper_exp(arrow.hi)))));
        if (ratio.low()<=0) ratio=0;
        Plane first=.25*upper_log(1+decimal(4.7)*high.value),second=.25*upper_log(1+decimal(4.7)*low.value);
        auto beta=[](const Plane &motion) {
            if (motion.base<1.e-5) return Plane(decimal(1.175))*down(1-up(up(2.35)*motion.high()));
            Bound scale=decimal(4.7)*motion.base;
            Bound level=natural(1+scale)/scale;
            return decimal(1.175)*(Plane(level)+(1/(1+scale)-level)*(motion-motion.base)/motion.base);
        };
        Plane lift=product(minor_exp(arrow.lo),lesser(value,beta(low.value)));
        Plane both=lesser(value,beta(high.value))+hinge(product(ratio,whole+lift-first-second));
        Plane one=hinge(product(ratio,whole+lift-second));
        Plane neither=product(ratio,whole);
        auto mix=[](const Plane &motion) {
            Plane scale=(motion-Plane(decimal(.21)))/decimal(.16);
            return Range(decimal(.97)*lesser(hinge(scale),1),decimal(.97)*(1-hinge(1-chord_pos(scale))));
        };
        return both+signed_product(mix(high.value),one-both)+signed_product(mix(low.value),neither-one);
    }

    void account(Account &parts,const Motion &source,const Motion &dest,const Range &label,bool large) {
        const auto &row=source.row;
        double frac=row.frac;
        parts.fixed=minor_exp(label.lo);
        if (parts.fixed.low()<frac-.04) parts.fixed=frac;
        parts.mass=large?high.logged.lo-low.logged.hi-size-rate:-size-rate;
        Plane mass=parts.mass;
        Plane power=mass+decimal(.7)*lesser(contact.lo-.5*row.charge,logdn(down(.02)));
        parts.power=product(source.price[0],minor_exp(power))/(8.5*powerb(decimal(.02),decimal(.2)));
        for (const auto &term:source.price) base-=term;
        if (row.first().price[10]>0 || row.last().price[10]>0) {
            Plane quantity=large?low.logged.lo-high.logged.hi+size:size;
            Plane odd=1-upper_exp(rate),cut=upper_exp(-label.lo)-1;
            double trial=clamp(1+odd.base/max(1.e-16,exp(rate.base)*cut.base),2.,1.e5);
            Plane extra=2*trial*odd-(sqb(trial)-2*trial)*major(upper_exp(rate),cut);
            Plane piece=minor_exp(quantity)-1+hinge(product(minor_exp(quantity+rate),extra))+2*minor_exp(rate)-upper_exp(rate-label.lo);
            base+=product(source.price[10],piece);
        }
        auto coeff=[&](int idx) {
            Plane amount=product(source.price[idx],minor_exp(mass));
            if (amount.low()<0) amount=source.price[idx]*expdn(mass.low());
            return amount;
        };
        if ((row.first().price[11]>0 || row.last().price[11]>0) && frac>.5+1.e-10) {
            double odds=down(row.motion.lo/up(1-row.motion.lo)),top=up(row.motion.hi/down(1-row.motion.hi));
            double lower=min(1.,rootdn(down(odds/15))),upper=min(1.,rootup(up(top/15)));
            Plane projected=minor_exp(contact.lo);
            Plane lift=15*lesser(2*lower*projected-up2(lower),2*upper*projected-up2(upper));
            Bound width=(Bound(1)-row.motion.hi)*(2*Bound(frac)-1);
            double minimum=down(down(1.3)*min(3.,odds)),maximum=up(up(1.3)*min(3.,top));
            Bound addition=(Bound(1)-frac)/(decimal(.8)*min(1.,odds)*(2*Bound(frac)-1));
            Plane debit=.5*((Plane(1/width-1)-minor_exp(excess+2*contact.lo))/minimum+(Bound(maximum)*104/445).upper())+up(up(.2)*min(top,1.));
            double bound=min(up(up(1/out.joint.lo)-1),expup((excess+2*contact.hi).high()));
            double denom=(bound+addition-debit.low()).upper();
            if (denom>0 && denom<1000) additions.add(base,product(coeff(11),lift-debit)/denom);
        }
        for (int node=0;node<3;node++) {
            int idx=12+node;
            double cap=dest.row.motion.hi;
            if (cap>down(.46) || (row.first().price[idx]==0 && row.last().price[idx]==0)) continue;
            double anchor=anchors[node];
            Bound theta=cap/(Bound(1)-2*cap);
            Plane level=pressure-.25*panel.cross;
            Plane price=((2*anchor*level-up2(anchor))/3-Plane(2*theta))/(16-2*theta);
            if (price.high()<=0) continue;
            Plane flat=price*positive(down(positive(source.price[idx].low())*expdn(mass.low())));
            if (price.low()>0) {
                Plane term=product(coeff(idx),price);
                base+=term.low()>=flat.low()?term:flat;
            } else additions.add(base,flat);
        }
        if (row.first().price[15]>0 || row.last().price[15]>0) {
            Plane amount=minor_exp(arrow.lo-source.fixed.hi)/(Bound(1.5)-frac);
            Plane cost=1-upper_exp(rate)+.5*minor_exp(rate-label.hi);
            Plane squared=2*positive(cost.base)*cost-up2(positive(cost.base));
            Plane limit=minor_exp(rate)-.5*upper_exp(rate-label.lo);
            base+=product(source.price[15],product(amount,squared)+limit);
        }
    }

    void charges(Plane &total,Account &parts,const Motion &source,const Motion &dest,int src,int dst) {
        const Shape &origin=data_set.shapes[src],&other=data_set.shapes[dst];
        total+=parts.power*origin.lower;
        bool need=!parts.cached[dst],compute=!parts.calculated[src];
        for (int idx=0;idx<9;idx++) {
            if (!source.row.active[idx]) continue;
            bool free=(idx==5 || idx==7);
            auto &price=parts.reward[dst][idx];
            if (need) {
                Bound point=sqrtb(Bound(2)/3)*powers[idx]*other.upper*expb(gain.base);
                Bound denom=1+point;
                Bound floor=4*(natural(denom)-decimal(.577216)+(decimal(.325)+sqb(point)/15)/sqb(denom)-natural(other.upper));
                Bound slope=4*point*(1/denom+2*(point/15-decimal(.325))/(sqb(denom)*denom));
                Plane benefit=Plane(floor)+(gain-gain.base)*slope;
                price=optional_gain(benefit,free?1-dest.value:parts.fixed);
            }
            auto &weight=parts.weights[src][idx];
            if (compute) {
                Plane budget=free?parts.mass:parts.mass-upper_log(origin.cost[idx]-source.fixed.lo);
                weight=product(source.price[idx+1],minor_exp(budget));
                if (weight.low()<0) weight=source.price[idx+1]*expdn(budget.low());
                if (free) weight=weight/origin.cost[idx];
            }
            if (price.high()>0) additions.add(total,product(weight,price));
        }
        parts.cached[dst]=true;
        parts.calculated[src]=true;
    }

    double test(int src,int dst) {
        const auto &left=data_set.shapes[src],&right=data_set.shapes[dst];
        Plane offset(natural(Bound(right.scale)/left.scale));
        double origin=left.field.front();
        Plane one=linear_field(src,first_field+offset),two=linear_field(dst,last_field-offset);
        Plane total=base+.5*(high.ratio.hi*origin+product(share,one-origin)+signed_product(low.ratio,two));
        int save=additions.used;
        charges(total,primary,high,low,src,dst);
        charges(total,secondary,low,high,dst,src);
        additions.apply(total);
        additions.used=save;
        if (total.low()<0) {
            total.improve(high.value-low.value);
            total.improve(1-minor_exp(joint.lo)-minor_exp(excess+2*rate+size+low.logged.lo));
            total.improve(upper_exp(size)-bias);
            total.improve(bias-minor_exp(size)+2*major(upper_exp(size),major(1-minor_exp(rate),1-minor_exp(rate))));
            total.improve(pressure-4*minor_exp(2*contact.lo));
            total.improve(major(upper_exp(excess)-7,3+pressure/4)-32);
        }
        if (!isfinite(total.base) || !(total.radius()<1.e6)) return -huge;
        return total.low();
    }
};
