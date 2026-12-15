#include "planes.hpp"
#include <cfenv>
#include <optional>
#include <random>

using Group=array<int,nshape*nshape>;

struct Trial {
    int top,bottom;
    long long limit;
    long long count=0,leaves=0,hidden=0,passed=0,linear=0,attempt=0,duplicated=0;
    int deepest=0;
    bool stopped=false;
    array<long long,7> split{};
    Edge domain() const {
        auto interval=[](int idx) { return Segment{data_set.knots[idx].motion,data_set.knots[idx+1].motion}; };
        return Edge{{interval(top),interval(bottom),{0x1p-60,35},{0x1p-120,1},{-35,1},{15,0x1p320},{0,4}}};
    }
    double midpoint(Segment span,int idx) const {
        if (idx==5 && span.lo<63 && span.hi>=75) return 63;
        if (span.lo>0 && span.hi>4*span.lo && idx!=6) return sqrt(span.lo*span.hi);
        return span.mid();
    }
    int choose(const Edge &box,const Profile &out) const {
        auto &[high,low,size,rate,bias,excess,pressure]=box;
        double upper=out.contact.hi;
        double weight=square(upper)*excess.hi;
        double load=excess.lo<63?.3:min(.18,weight/(high.lo+low.lo)*.2);
        if (excess.lo>=63 && high.hi<=.21 && weight<2*low.lo) load=.005;
        double use=max(.002,.024*min(rate.hi,.186/upper));
        array<double,7> costs={high.width()/min(high.mid(),1-high.mid()),low.width()/min(low.mid(),1-low.mid()),
             size.width()/size.mid(),rate.width()/rate.mid(),bias.width()*(.01+low.hi)/(1-bias.hi*low.hi),
             min(1.,excess.width()/excess.mid())*load,pressure.width()*use};
        return int(max_element(costs.begin(),costs.end())-costs.begin());
    }
    void walk(Edge box,const int *inputs,int count_in,int depth=0) {
        if (stopped || count>=limit) { stopped=true;return; }
        count++;
        deepest=max(deepest,depth);
        Profile out;
        if (!contract(box,out)) { leaves++;hidden+=count_in;return; }
        Group next;
        int remaining=0;
        double worst=huge;
        {
            Panel panel(box,out,top,bottom);
            bool broad=box[2].hi>50*box[2].lo || box[3].hi>50*box[3].lo || box[1].hi>50*box[1].lo;
            auto &holder=storage();
            bool started=false;
            for (int idx=0;idx<count_in;idx++) {
                int label=inputs[idx],src=label/nshape,dst=label%nshape;
                if (panel.impossible(src,dst)) { hidden++;continue; }
                double gap=panel.naive(src,dst);
                if (isfinite(gap) && gap>=0) { passed++;continue; }
                if (!broad) {
                    if (!started) {
                        started=true;
                        try { holder.emplace(panel); }
                        catch (const runtime_error &) { broad=true; }
                    }
                    if (holder && !broad) {
                        attempt++;
                        try {
                            double test=holder->test(src,dst);
                            if (isfinite(test) && test>=0) { linear++;continue; }
                            gap=max(gap,test);
                        } catch (const runtime_error &) { broad=true; }
                    }
                }
                worst=min(worst,gap);
                next[remaining++]=label;
            }
            if (started) holder.reset();
        }
        if (remaining==0) { leaves++;return; }
        int idx=choose(box,out);
        double middle=midpoint(box[idx],idx);
        if (depth>=145 || !(middle>box[idx].lo && middle<box[idx].hi)) {
            static mutex lock;
            lock_guard<mutex> writing(lock);
            cerr<<setprecision(15)<<"unresolved "<<top<<' '<<bottom<<' '<<next[0]/nshape<<' '<<next[0]%nshape<<' '<<worst<<' '<<depth<<'\n';
            for (auto part:box) cerr<<part.lo<<' '<<part.hi<<'\n';
            stopped=true;
            return;
        }
        split[idx]++;
        duplicated+=remaining;
        Edge right=box;
        box[idx].hi=middle;
        right[idx].lo=middle;
        walk(box,next.data(),remaining,depth+1);
        walk(right,next.data(),remaining,depth+1);
    }
    static optional<Hull> &storage() {
        static thread_local optional<Hull> holder;
        return holder;
    }
    void run(int label=-1) {
        Group initial;
        iota(initial.begin(),initial.end(),0);
        walk(domain(),initial.data()+max(0,label),label<0?int(initial.size()):1);
        if (!stopped) {
            check(count==2*leaves-1);
            check(hidden+passed+linear==(label<0?nshape*nshape:1)+duplicated);
        }
    }
    void report(ostream &log) const {
        log<<top<<' '<<bottom<<' '<<count<<' '<<deepest<<' '<<stopped<<' '<<leaves<<' '<<hidden<<' '<<passed<<' '<<attempt<<' '<<linear<<' '<<duplicated;
        for (auto value:split) log<<' '<<value;
        log<<endl;
    }
};

int batch(int threads,int sample,long long limit,unsigned seed) {
    vector<pair<int,int>> jobs;
    for (int top=2;top<nmotion-1;top++) for (int bottom=0;bottom<=top;bottom++) jobs.emplace_back(top,bottom);
    check(jobs.size()==592 && threads>=1 && threads<=32);
    mt19937 engine(seed);
    shuffle(jobs.begin(),jobs.end(),engine);
    if (!sample) stable_sort(jobs.begin(),jobs.end(),[](auto left,auto right) {
        auto heavy=[](auto item) {
            return (item.first>=14 && item.first<=19 && item.second>=5 && item.second<=9) ||
                   (item.first==33 && item.second==5);
        };
        return heavy(left)>heavy(right);
    });
    if (sample>0 && sample<int(jobs.size())) jobs.resize(sample);
    atomic<size_t> index{0};
    vector<thread> crew;
    mutex output;
    unsigned missed=0;
    long long total=0,leaves=0;
    int deepest=0;
    auto start=chrono::steady_clock::now();
    auto worker=[&]() {
        while (true) {
            size_t place=index++;
            if (place>=jobs.size()) return;
            auto [top,bottom]=jobs[place];
            Trial trial{top,bottom,limit};
            trial.run();
            lock_guard<mutex> writing(output);
            total+=trial.count;
            leaves+=trial.leaves;
            deepest=max(deepest,trial.deepest);
            missed+=trial.stopped;
            trial.report(cout);
        }
    };
    for (int idx=0;idx<threads;idx++) crew.emplace_back(worker);
    for (auto &item:crew) item.join();
    double seconds=chrono::duration<double>(chrono::steady_clock::now()-start).count();
    cerr<<total<<" nodes "<<leaves<<" leaves, depth "<<deepest<<", "<<missed<<" incomplete of "<<jobs.size()<<" pairs in "<<seconds<<" seconds\n";
    if (missed || jobs.size()!=592) return 2;
    check(2*leaves==total+592);
    return 0;
}

int probe(const char *file,int seconds=0) {
    ifstream input(file);
    int rows,labels,count;
    check(bool(input>>rows>>labels>>count));
    double unused;
    for (int idx=0;idx<rows*18+count+labels*(6+count+7*3);idx++) input>>unused;
    int examples;
    check(bool(input>>examples));
    auto index_of=[](double movement) {
        int idx=0;
        while (idx<nmotion-2 && movement>data_set.knots[idx+1].motion) idx++;
        return idx;
    };
    auto start=chrono::steady_clock::now();
    auto offset=input.tellg();
    long long checked=0,accepted=0;
    mt19937 generator(99561);
    uniform_real_distribution<double> draw;
    double largest=-huge,smallest=huge;
    do {
    input.seekg(offset);
    for (int idx=0;idx<examples;idx++) {
        Edge box;
        for (auto &item:box) {
            input>>item.lo;
            item.hi=item.lo;
        }
        int src,dst;
        check(bool(input>>src>>dst));
        int top=index_of(box[0].lo),bottom=index_of(box[1].lo);
        Edge domain=Trial{top,bottom,1}.domain();
        for (int axis=0;axis<7;axis++) {
            double point=clamp(box[axis].lo,domain[axis].lo,domain[axis].hi);
            box[axis]={point,point};
        }
        Profile out;
        if (!contract(box,out)) { if (!seconds) cout<<idx<<" infeasible\n";continue; }
        if (seconds && draw(generator)<.55) src=generator()%nshape,dst=generator()%nshape;
        Panel panel(box,out,top,bottom);
        if (panel.impossible(src,dst)) { if (!seconds) cout<<idx<<" rejected\n";continue; }
        if (seconds) {
            double exact=panel.naive(src,dst);
            smallest=min(smallest,exact);
            for (int test=0;test<6;test++) {
                double weight=exp(-16*draw(generator));
                Edge outer=domain;
                for (int axis=0;axis<7;axis++) {
                    auto &span=outer[axis];
                    double point=box[axis].lo;
                    double width=weight*max(.001,abs(point))*(draw(generator)<.3?0.:1.);
                    span.lo=max(span.lo,point-width*draw(generator));
                    span.hi=min(span.hi,point+width*draw(generator));
                }
                Profile sample;
                bool fit=contract(outer,sample);
                for (int axis=0;axis<7;axis++) fit&=outer[axis].lo<=box[axis].lo && outer[axis].hi>=box[axis].hi;
                if (!fit) {
                    cerr<<"probe excluded "<<idx<<' '<<src<<' '<<dst<<' '<<top<<' '<<bottom<<'\n'<<setprecision(17);
                    for (int axis=0;axis<7;axis++) cerr<<outer[axis].lo<<' '<<box[axis].lo<<' '<<outer[axis].hi<<'\n';
                    return 1;
                }
                Panel area(outer,sample,top,bottom);
                if (area.impossible(src,dst)) { cerr<<"shape exclusion "<<idx<<' '<<src<<' '<<dst<<'\n';return 1; }
                double simple=area.naive(src,dst),linear=-huge;
                try { Hull hull(area);linear=hull.test(src,dst); } catch (const runtime_error &) {}
                double result=max(simple,linear);
                largest=max(largest,result-exact);
                if (result>exact+1.e-7*max(1.,abs(exact))) {
                    cerr<<"probe discrepancy "<<idx<<' '<<src<<' '<<dst<<' '<<exact<<' '<<simple<<' '<<linear<<'\n';
                    for (int axis=0;axis<7;axis++) cerr<<outer[axis].lo<<' '<<box[axis].lo<<' '<<outer[axis].hi<<'\n';
                    return 1;
                }
                checked++;
                accepted+=result>=0;
            }
            continue;
        }
        cout<<idx<<' '<<src<<' '<<dst<<' '<<panel.naive(src,dst)<<' '<<panel.need<<' '<<panel.paid<<' '<<panel.first.bill(src,dst,panel.gain,box[1].hi)<<' '<<panel.second.bill(dst,src,panel.gain,box[0].hi);
        try {
            Hull hull(panel);
            cout<<' '<<hull.test(src,dst)<<' '<<hull.need().base<<' '<<hull.paid().base<<' '<<hull.base.base<<' '<<hull.base.error<<' '<<hull.base.low();
        } catch (const runtime_error &exc) { cout<<' '<<exc.what(); }
        cout<<'\n';
    }
    } while (chrono::duration<double>(chrono::steady_clock::now()-start).count()<seconds);
    if (seconds) cout<<"checked "<<checked<<" accepted "<<accepted<<" largest excess "<<largest<<" minimum sampled "<<smallest<<'\n';
    return 0;
}

int main(int argc,char **args) {
    if (argc<3) return 1;
    check(fegetround()==FE_TONEAREST && logarithm(1)==0 && abs(logarithm(2)-twolog)<0x1p-50);
    data_set.load(args[1]);
    if (argc==4 && string(args[2])=="probe") return probe(args[3]);
    if (argc==5 && string(args[2])=="fuzz") return probe(args[3],atoi(args[4]));
    if (argc==7 && string(args[2])=="batch") return batch(atoi(args[3]),atoi(args[4]),atoll(args[5]),atoi(args[6]));
    if (argc!=5 && argc!=7) return 1;
    Trial trial{atoi(args[2]),atoi(args[3]),atoll(args[4])};
    int label=argc==7?atoi(args[5])*nshape+atoi(args[6]):-1;
    check(trial.top>=2 && trial.top<nmotion-1 && trial.bottom>=0 && trial.bottom<=trial.top && label>=-1 && label<nshape*nshape);
    auto start=chrono::steady_clock::now();
    trial.run(label);
    trial.report(cout);
    double elapsed=chrono::duration<double>(chrono::steady_clock::now()-start).count();
    cerr<<"elapsed "<<elapsed<<" seconds\n";
    return trial.stopped?2:0;
}
