#pragma once
#include "geometry.hpp"
struct Lift{
    const Support& p;
    Bin Q;
    int m,n,width;
    int extra[28]={};
    W x[12]={};
    Space P;
    W directions[32][12]={};
    W base=0;
    explicit Lift(const Support& y,const vector<int>& doubles):p(y),m(p.m),n(p.n+2*int(doubles.size())),width(int(doubles.size())){
        assert(m<=8 && n<=56);
        for(int i=0;i<width;i++)extra[i]=doubles[i];
        for(int j=0;j<=m;j++){
            x[j]=p.row[j];
            for(int i=0;i<width;i++)if(j==m || ((extra[i]>>j)&1))
                x[j]|=3ULL<<(p.n+2*i);
        }
    }
    bool prepare(int need){
        int dmax=n-(m+2)-need;
        Space A,physical,D;
        W twice=0;
        for(int i=0;i<width;i++){
            twice|=one(p.n+2*i+1);
            D.push(extra[i]|(1<<m));
        }
        for(int j=0;j<=m;j++){
            physical.push(p.row[j]);
            for(int k=0;k<=j;k++){
                W poly=x[j]&x[k];
                P.push(poly);
                A.push((poly&ones(p.n))|W(par(poly&twice))<<p.n);
            }
        }
        if(A.piv&one(p.n))return false;
        if(P.rank+D.rank>dmax)return false;
        base=one(p.n);
        for(int j=p.n-1;j>=0;j--)if(A.B[j] && par(base&A.B[j]))base|=one(j);
        base^=one(p.n);
        base|=twice;
        for(W w:A.dual(p.n))if(physical.push(w))Q.push_back(w);
        assert(int(Q.size())==p.n-A.rank-m-1);
        assert(Q.size()<32);
        for(int j=0;j<=m;j++){
            directions[0][j]=P.reduce(base&x[j]);
            for(int i=0;i<int(Q.size());i++)directions[i+1][j]=P.reduce(Q[i]&x[j]);
        }
        return true;
    }
    template<class F>void enumerate(int need,F filter){
        int target=n-(m+2)-need-P.rank;
        W y[12]={},current=base;
        for(int count=0;count<(1<<int(Q.size()));count++){
            int index=count?1+low(count):0;
            if(count)current^=Q[index-1];
            for(int j=0;j<=m;j++)y[j]^=directions[index][j];
            Space P2;
            for(int j=m;j>=0 && P2.rank<=target;j--)P2.push(y[j]);
            if(P2.rank>target)continue;
            filter(current,n-(m+2)-P.rank-P2.rank);
        }
    }
    void support(Support& X,W b)const{
        X.m=m+1;
        X.n=n;
        X.serial=p.serial;
        for(int i=0;i<n;i++){
            X.y[i]=(i<p.n?p.y[i]:extra[(i-p.n)/2])|int((b>>i)&1)<<m;
        }
    }
};
