#include "lift.hpp"
#include "compare.hpp"
struct Tally{
    long long groups=0,orientations=0,trials=0,triple_ok=0,diff_ok=0,cost_ok=0,valid=0;
    Exact56 bench;
    void check(const Lift& lift,W b,int o,int outer,int triples,int minpair){
        ++triple_ok;
        Support X;lift.support(X,b);X.prepare();
        for(int w=1;w<(1<<X.m);w++)if(X.pairs[w]<minpair)return;
        ++diff_ok;
        int mark=o|(outer<<lift.m);
        assert(!X.in[mark]);
        int observed=0;
        for(int i=0;i<56;i++)observed+=X.pairs[X.y[i]^mark];
        assert(observed==3*triples);
        Centered C(X,mark);
        int cmp=bench.compare(C.hist,X.m);
        if(cmp<0)return;
        ++cost_ok;
        ++valid;
        printf("%d %d %d %d %d %d",X.m,lift.p.n,X.serial,mark,triples,cmp);
        for(int j=0;j<56;j++)printf(" %d",X.y[j]^mark);
        printf("\n");fflush(stdout);
    }
    void test(const Support& Y,const vector<int>& D,int o,int base,int peak,int minpair){
        if(peak<236)return;
        if(find(D.begin(),D.end(),o)!=D.end())return;
        Lift w(Y,D);
        if(!w.prepare(6))return;
        ++orientations;
        int point=Y.in[o]?int(find(Y.y,Y.y+Y.n,o)-Y.y):-1;
        Bin masks;
        for(int i=0;i<Y.n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)
            if((Y.y[i]^Y.y[j]^Y.y[k])==o)masks.push_back(one(i)^one(j)^one(k));
        assert(int(masks.size())==base && base<=384);
        int gaps=peak-236;
        const int d=int(w.Q.size());
        assert(d<=20);
        trials+=one(d);
        Bin left=span(Bin(w.Q.begin(),w.Q.begin()+min(10,d)));
        Bin right=span(Bin(w.Q.begin()+min(10,d),w.Q.end()));
        int words=(base+63)/64;
        using Bits=array<W,6>;
        auto signature=[&](W z){
            Bits v={};
            for(int i=0;i<base;i++)v[i/64]|=W(par(masks[i]&z))<<(i%64);
            return v;
        };
        vector<Bits> bottom(left.size()),top(right.size());
        bottom[0]=signature(w.base);
        for(int j=0;j<d;j++){
            auto t=signature(w.Q[j]);
            auto& table=j<10?bottom:top;
            int len=1<<(j<10?j:j-10);
            for(int k=0;k<len;k++)for(int r=0;r<words;r++)table[k+len][r]=table[k][r]^t[r];
        }
        for(int j=0;j<int(right.size());j++)for(int i=0;i<int(left.size());i++){
            int diff=0,done=0;
            for(;done<words;done++){
                diff+=wt(bottom[i][done]^top[j][done]);
                if(diff>gaps && min(64*(done+1),base)-diff>gaps)break;
            }
            if(done<words)continue;
            W b=w.base^right[j]^left[i];
            for(int r=0;r<2;r++){
                if(point>=0 && int((b>>point)&1)==r)continue;
                int t=peak-(r?base-diff:diff);
                if(t>=236)check(w,b,o,r,t,minpair);
            }
        }
    }
};
int main(){
    FILE*f=fopen("projections.bin","rb");assert(f);
    Support p;
    map<pair<int,int>,vector<array<int,7>>> cases;
    int n,serial;
    while(scanf("%d%d",&n,&serial)==2){
        array<int,7> r={};
        int d=(56-n)/2;
        for(int j=0;j<d+3;j++)assert(scanf("%d",&r[j])==1);
        cases[{n,serial}].push_back(r);
    }
    Tally T;
    while(p.read(f)){
        if(p.m!=7 || !cases.count({p.n,p.serial}))continue;
        p.prepare();
        for(auto r:cases.at({p.n,p.serial})){
            ++T.groups;
            int d=(56-p.n)/2;
            T.test(p,vector<int>(r.begin(),r.begin()+d),r[d],r[d+1],r[d+2],d);
        }
    }
    fclose(f);
    fprintf(stderr,"Groups %lld orientations %lld trials %lld triples %lld differences %lld cost %lld\n",T.groups,T.orientations,T.trials,T.triple_ok,T.diff_ok,T.cost_ok);
    assert(!T.valid);
}
