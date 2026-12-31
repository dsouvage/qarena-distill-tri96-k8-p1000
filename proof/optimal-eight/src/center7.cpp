#include "compare.hpp"
#include "slices.hpp"
struct Pointed{
    W color[128]={};
    bool occupied[128]={};
    static W mix(W x){
        x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;
        x*=0x94d049bb133111ebULL;return x^(x>>31);
    }
    W signature=0,lo=0,hi=0;
    Pointed(const Support& X,int o){
        W base[128]={};
        for(int i=0;i<128;i++){
            occupied[i]=X.in[i^o];
            if(occupied[i])(i<64?lo:hi)|=one(i%64);
            base[i]=mix(1+2*X.pairs[i]+int(occupied[i])+100*(i==0));
        }
        for(int i=0;i<128;i++){
            W sum=0;
            for(int j=0;j<128;j++)sum+=base[j]*base[i^j];
            color[i]=mix(base[i]^sum);
            signature+=color[i];
        }
    }
};
struct Iso{
    const Pointed& a;
    const Pointed& b;
    // An unsuccessful or interrupted comparison keeps the new row.
    int budget=2048;
    int src[128]={},dst[128]={};
    bool used[128]={};
    bool solve(int n){
        if(--budget<0)return false;
        if(n==128){
            for(int i=0;i<128;i++)assert(a.occupied[src[i]]==b.occupied[dst[i]]);
            return true;
        }
        for(int y=1;y<128;y++)if(!used[y] && b.color[y]==a.color[src[n]]){
            bool ok=true;
            for(int j=0;j<n;j++){
                dst[n+j]=y^dst[j];
                if(a.color[src[n+j]]!=b.color[dst[n+j]] || a.occupied[src[n+j]]!=b.occupied[dst[n+j]]){
                    ok=false;break;
                }
            }
            if(!ok)continue;
            for(int j=n;j<2*n;j++)used[dst[j]]=true;
            if(solve(2*n))return true;
            for(int j=n;j<2*n;j++)used[dst[j]]=false;
        }
        return false;
    }
    bool same(){
        if(a.occupied[0]!=b.occupied[0] || a.color[0]!=b.color[0])return false;
        bool covered[128]={};covered[0]=true;
        int count[128]={};
        for(int i=1;i<128;i++)for(int j=1;j<128;j++)count[i]+=a.color[i]==b.color[j];
        for(int n=1;n<128;n*=2){
            int best=999,x=-1;
            for(int j=1;j<128;j++)if(!covered[j] && count[j]<best){best=count[j];x=j;}
            if(best==0)return false;
            for(int j=0;j<n;j++)covered[src[n+j]=x^src[j]]=true;
        }
        used[0]=true;
        return solve(1);
    }
};
int main(){
    Exact56 bench;
    map<W,vector<Pointed>> unique;
    map<tuple<int,int,int>,int> dims;
    map<int,int> hits,kept,passed;
    char tag;
    int id,t;
    W lo,hi,p;
    while(scanf(" %c%d%d%llu%llu%llu",&tag,&id,&t,&lo,&hi,&p)==6){
        assert(tag=='A' || tag=='B');
        Support X;X.n=56;X.m=7;int n=0;
        for(int i=0;i<128;i++)if((i<64?lo:hi)&one(i%64))X.y[n++]=i;
        assert(n==56);X.prepare();
        auto inspect=[&](int o){
            ++hits[tag];
            int cmp=0;
            if(tag=='B'){
                Centered C(X,o);
                cmp=bench.compare(C.hist,7);
                if(cmp<0)return;
                for(W h:C.words)if(wt(h)>36){
                    Space H;
                    for(W s:C.S)H.push(s&~h);
                    if(56-wt(h)<2*H.rank+8)return;
                }
            }
            ++kept[tag];
            Pointed P(X,o);
            auto& bucket=unique[P.signature];
            for(const auto& prior:bucket)if(Iso{P,prior}.same())return;
            bucket.push_back(P);++passed[tag];
            int d=t;
            if(tag=='B'){
                Centered C(X,o);
                Bin V=C.logical();
                if(!C.sufficient(V))return;
                d=int(V.size());
            }
            ++dims[{tag,cmp,d}];
            printf("%c %d %d %llu %llu\n",tag,cmp,d,P.lo,P.hi);
            fflush(stdout);
        };
        if(tag=='A'){
            for(W b=p;b;b&=b-1)inspect(X.y[low(b)]);
        }else inspect(int(p));
    }
    for(int c:{'A','B'})fprintf(stderr,"%c inputs %d eligible %d retained for rank checks %d\n",c,hits[c],kept[c],passed[c]);
    for(auto [key,n]:dims){
        auto [tag,cmp,d]=key;fprintf(stderr,"%c %d %d %d\n",tag,cmp,d,n);
    }
}
