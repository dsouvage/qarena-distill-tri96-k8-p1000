#include "slices.hpp"
struct Split{
    const Pairings& family;
    vector<W> face[128];
    vector<unsigned> signatures[128];
    Bin all;
    unsigned project(int w,W b)const{
        unsigned pattern=0;
        for(int j=0;j<int(face[w].size());j++)pattern|=unsigned(par(face[w][j]&b))<<j;
        return pattern;
    }
    explicit Split(const Pairings& ctx):family(ctx),all(span(ctx.Q)){
        const Support& Y=ctx.p;
        for(int i=0;i<Y.n;i++)for(int j=0;j<i;j++)
            face[Y.y[i]^Y.y[j]].push_back(one(i)|one(j));
        for(int w=1;w<128;w++){
            assert(int(face[w].size())==Y.pairs[w]);
            auto& raw=signatures[w];
            raw.resize(one(ctx.d));
            for(int i=0;i<ctx.d;i++){
                unsigned delta=project(w,ctx.Q[i]);
                for(int j=0;j<(1<<i);j++)raw[j+(1<<i)]=raw[j]^delta;
            }
        }
    }
    template<class F>void visit(const Lift& stage,const vector<int>& D,F callback)const{
        struct Trial{
            int score,count,bound;
            unsigned base;
            const unsigned* line;
        };
        array<Trial,127> tests;
        int k=0;
        for(int w=1;w<128;w++){
            int g=int(face[w].size()),full=g;
            for(int i=0;i<int(D.size());i++){
                full+=2*family.p.in[w^D[i]];
                for(int j=0;j<i;j++)full+=4*int((D[i]^D[j])==w);
            }
            int lower=2*int(D.size());
            if(full<lower)return;
            if(full-lower>=g)continue;
            int merit=10*(full-lower)-g;
            tests[k++]={merit,g,full-lower,project(w,stage.base),signatures[w].data()};
        }
        sort(tests.begin(),tests.begin()+k,[](const Trial& a,const Trial& b){return a.score<b.score;});
        for(int i=0;i<int(all.size());i++){
            bool possible=true;
            for(int j=0;j<k;j++){
                const auto& t=tests[j];
                int gap=t.count-2*popcount(t.line[i]^t.base);
                if(abs(gap)>t.bound){possible=false;break;}
            }
            if(possible)callback(stage.base^all[i]);
        }
    }
};
struct Tester{
    Support& p;
    Pairings ctx;
    Split split;
    W prepared=0,trials=0,balanced=0,physical=0,sufficient=0,accepted=0;
    explicit Tester(Support& y):p(y),ctx(y),split(ctx){}
    void group(const vector<int>& D,W allowed){
        Lift w(p,D);
        assert(w.prepare(8));
        assert(ctx.Q==w.Q);
        ++prepared;
        trials+=one(ctx.d);
        split.visit(w,D,[&](W b){
            ++balanced;
            W mask=physical_low(ctx,b,D,allowed);
            if(!mask)return;
            ++physical;
            Support X;
            w.support(X,b);
            X.prepare(false);
            Bin Q=X.quotient();
            if(X.rank_b(Q,ones(X.n))<8)return;
            ++sufficient;
            W good=mask&X.eligible(Q,8);
            if(!good)return;
            good=nondegenerate(X,Q,good);
            if(!good)return;
            if(D.size()==2){
                X.prepare();
                for(W t=good;t;t&=t-1){
                    int i=low(t);
                    for(int j=0;j<X.n;j++)if(j!=i && X.pairs[X.y[i]^X.y[j]]<4){
                        good^=one(i);break;
                    }
                }
                if(!good)return;
            }
            ++accepted;
            printf("%d %d %zu",p.n,p.serial,Q.size());
            for(int x:D)printf(" %d",x);
            printf(" %llu %llu\n",b,good);
            fflush(stdout);
        });
    }
};
int main(int argc,char**argv){
    int count=argc>1?atoi(argv[1]):4;
    assert(count==2||count==4);
    FILE *f=fopen("projections.bin","rb");assert(f);
    Support p;
    int serial,a,b,c,d;
    W mask;
    auto read=[&](){
        if(count==2)return scanf("%d%d%d%llu",&serial,&a,&b,&mask);
        return scanf("%d%d%d%d%d%llu",&serial,&a,&b,&c,&d,&mask);
    };
    int next=read();
    while(p.read(f)){
        if(p.n!=56-2*count || p.m!=7 || next!=count+2 || p.serial!=serial)continue;
        p.prepare();
        Tester test(p);
        while(next==count+2 && serial==p.serial){
            if(count==2)test.group({a,b},mask);else test.group({a,b,c,d},mask);
            next=read();
        }
        fprintf(stderr,"Y=%d dim=%d prepared=%llu trials=%llu balanced=%llu physical=%llu sufficient=%llu final=%llu\n",p.serial,test.ctx.d,test.prepared,test.trials,test.balanced,test.physical,test.sufficient,test.accepted);
    }
    assert(next==EOF);
    fclose(f);
}
