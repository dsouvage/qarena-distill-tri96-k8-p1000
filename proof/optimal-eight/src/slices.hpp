#pragma once
#include "prefilter.hpp"
struct SliceTable{
    const Pairings& A;
    Space envelope[256];
    explicit SliceTable(const Pairings& family):A(family){
        const auto& p=A.p;
        for(int j=0;j<2*A.N;j++)for(W t=A.chars[j];t;t&=t-1)
            envelope[j].push(p.y[low(t)]|A.N);
    }
    W origins(const vector<int>& D,W available)const{
        int s=A.p.n;
        for(int j=1;j<2*A.N;j++){
            int weight=wt(A.chars[j]);
            if(weight>=2*(A.p.m+1)+8)continue;
            W mask=A.chars[j];bool any=false;
            int count=0;
            for(int l=0;l<int(D.size());l++)if(par(j&(A.N|D[l]))){
                mask|=3ULL<<(s+2*l);any=true;count+=2;
            }
            if(!(mask&available))continue;
            int bound=2*(envelope[j].rank+int(any))+8;
            if(weight+count<bound){
                available&=~mask;
                if(!available)return 0;
            }else if(any && weight+count<2*(A.p.m+1)+8 && envelope[j].rank<A.p.m){
                Space extra=envelope[j];
                for(int x:D)if(par(j&(A.N|x)))extra.push(A.N|x);
                if(weight+count<2*(extra.rank+1)+8){
                    available&=~mask;
                    if(!available)return 0;
                }
            }
        }
        return available;
    }
};
W physical_low(const Pairings& ctx,W b,const vector<int>& D,W available){
    // Extra affine forms containing the sheet bit use one point per
    // paired site. On the singleton sites their values are b xor L.
    auto& p=ctx.p;
    int d=int(D.size());
    for(int j=0;j<2*ctx.N;j++){
        W v=(b^ctx.chars[j])&ones(p.n);int weight=wt(v)+d;
        if(weight>=2*(p.m+1)+8)continue;
        W full=v;
        for(int a=0;a<d;a++){
            int bit=par(j&(D[a]|ctx.N))^1;
            full|=one(p.n+2*a+bit);
        }
        if(!(available&full))continue;
        if(weight>18){
            Space P;
            for(int x:D)P.push(x|ctx.N);
            for(W h=v;h && 2*P.rank+8<=weight;h&=h-1)P.push(p.y[low(h)]|ctx.N);
            if(2*P.rank+8<=weight)continue;
        }
        available&=~full;
        if(!available)return 0;
    }
    return available;
}
W nondegenerate(const Support& X,const Bin& Q,W allowed){
    if(X.rank_b(Q,ones(X.n))<8)return 0;
    Bin a=span(Bin(X.row,X.row+X.m));
    for(W y:a){
        if((allowed&y) && X.rank_b(Q,y)<8)allowed&=~y;
        if((allowed&~y) && X.rank_b(Q,y^ones(X.n))<8)allowed&=y;
        if(!allowed)return 0;
    }
    return allowed;
}
