#include "geometry.hpp"
int main(){
    FILE*f=fopen("projections.bin","rb"); assert(f);
    Support p;
    map<int,int> dims,after;
    int tested=0,coarse=0,origin=0;
    long long d_count=0, lift_count=0;
    while(p.read(f)){
        if(p.n!=52 || p.m!=8)continue;
        ++tested;
        p.prepare(false);
        Bin Q=p.quotient();int d=int(Q.size());
        ++dims[d];
        W ok=p.eligible(Q,6);
        if(!ok)continue;
        ++after[d];++coarse;
        p.prepare();
        // At a proposed origin, project the required multiplicities.
        // A sheet pair contributes two for each singleton it meets,
        // and the two sheet pairs together contribute four at a+b.
        vector<int> deficits;
        for(int u=1;u<256;u++)if(p.pairs[u]<4)deficits.push_back(u);
        sort(deficits.begin(),deficits.end(),[&](int a,int b){return p.pairs[a]<p.pairs[b];});
        auto count=[&](int u,int a,int b){
            return p.pairs[u]+2*p.in[u^a]+2*p.in[u^b]+4*((a^b)==u);
        };
        for(int a=0;a<256;a++)if(!p.in[a])for(int b=0;b<a;b++)if(!p.in[b]){
            bool good=true;
            for(int u:deficits)if(count(u,a,b)<4){good=false;break;}
            if(!good)continue;
            ++d_count;
            for(W os=ok;os;os&=os-1){
                int o=p.y[low(os)];
                if(count(a^o,a,b)<8 || count(b^o,a,b)<8)continue;
                bool possible=true;
                for(int i=0;i<p.n;i++){
                    int u=o^p.y[i];
                    if(u && count(u,a,b)<6){possible=false;break;}
                }
                ++origin;
                if(!possible)continue;
                ++lift_count;
                printf("%d %d %d %d %d\n",p.serial,d,o,a,b);
            }
        }
    }
    fclose(f);
    fprintf(stderr,"Supports %d after bilinear %d pairs %lld origins %d candidate lifts %lld\n",tested,coarse,d_count,origin,lift_count);
    for(auto [k,c]:dims)fprintf(stderr,"d=%d count=%d passed=%d\n",k,c,after[k]);
}
