#include "lift.hpp"
int main(){
    FILE*input=fopen("rank9.txt","r");assert(input);
    map<int,map<pair<int,int>,W>> candidates;
    FILE*f=fopen("projections.bin","rb"); assert(f);
    Support p;
    vector<array<int,5>> rows;
    int serial,d,o,a,b;
    while(fscanf(input,"%d%d%d%d%d",&serial,&d,&o,&a,&b)==5)rows.push_back({serial,d,o,a,b});
    fclose(input);
    map<int,long long> dims,after;
    long long groups=0,screened=0,trials=0,lowrank=0,minpairs=0,marks=0,valid=0;
    size_t index=0;
    while(p.read(f) && index<rows.size()){
        if(p.n!=52 || p.m!=8 || rows[index][0]!=p.serial)continue;
        p.prepare(false);
        map<pair<int,int>,W> options;
        while(index<rows.size() && rows[index][0]==p.serial){
            auto r=rows[index++];
            int bit=int(find(p.y,p.y+p.n,r[2])-p.y);assert(bit<p.n);
            options[{r[3],r[4]}]|=one(bit);
        }
        for(auto [D,allowed]:options){
            ++groups;
            Lift w(p,{D.first,D.second});
            if(!w.prepare(8))continue;
            ++screened;
            trials+=one(int(w.Q.size()));
            w.enumerate(8,[&](W v,int dim){
                ++lowrank;++dims[dim];
                Support X;
                w.support(X,v);
                X.prepare();
                for(int j=1;j<512;j++)if(X.pairs[j]<2 || (X.pairs[j]&1))return;
                ++minpairs;
                W origin=0;
                for(W bits=allowed;bits;bits&=bits-1){
                    int i=low(bits);bool ok=true;
                    for(int j=0;j<X.n;j++)if(i!=j && X.pairs[X.y[i]^X.y[j]]<4){
                        ok=false;break;
                    }
                    if(ok)origin|=one(i);
                }
                if(!origin)return;
                ++marks;
                Bin Q=X.quotient();
                assert(int(Q.size())==dim);
                W eligible=origin&X.eligible(Q,8);
                if(!eligible)return;
                ++after[dim];
                ++valid;
                printf("%d %d %d %d %llu %llu\n",p.serial,D.first,D.second,dim,v,eligible);
            });
        }
    }
    assert(index==rows.size());
    fprintf(stderr,"Y,D %lld prepared %lld trials %lld sufficient quotient %lld minimum multiplicities %lld origin %lld bilinear %lld\n",groups,screened,trials,lowrank,minpairs,marks,valid);
    for(auto [k,c]:dims)fprintf(stderr,"d=%d count=%lld passed=%lld\n",k,c,after[k]);
}
