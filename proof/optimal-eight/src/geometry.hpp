#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using W=unsigned long long;
using Bin=vector<W>;
int wt(W x){return popcount(x);}
int par(W x){return wt(x)&1;}
int low(W x){return countr_zero(x);}
W one(int b){return 1ULL<<b;}
W ones(int n){return n==64?~0ULL:(one(n)-1);}
struct Space{
    W B[64]={},piv=0;
    int rank=0;
    W reduce(W x)const{
        while(x&piv)x^=B[low(x&piv)];
        return x;
    }
    bool push(W x){
        while(x && B[low(x)]) x^=B[low(x)];
        if(!x)return false;
        ++rank;
        B[low(x)]=x;
        piv|=x&-x;
        return true;
    }
    Bin basis()const{
        Bin ans;
        for(W x=piv;x;x&=x-1)ans.push_back(B[low(x)]);
        return ans;
    }
    Bin dual(int n)const{
        Bin ans;
        for(W x=ones(n)&~piv;x;x&=x-1){
            W y=x&-x;
            for(W t=piv;t;){
                int i=bit_width(t)-1;t^=one(i);
                y|=W(par(B[i]&y))<<i;
            }
            ans.push_back(y);
        }
        return ans;
    }
};
int rank(const Bin& basis){
    Space E;
    for(W x:basis)E.push(x);
    return E.rank;
}
Bin span(const Bin& rows){
    Bin words={0};
    for(W r:rows){
        int n=int(words.size());
        for(int i=0;i<n;i++)words.push_back(words[i]^r);
    }
    return words;
}
struct Support{
    int m,n,serial;
    int y[64]={};
    W row[12]={};
    bool in[1024]={};
    int pairs[1024]={};
    bool read(FILE*f){
        unsigned char rec[38];
        if(fread(rec,1,38,f)!=38)return false;
        n=rec[0];m=rec[1];serial=0;
        assert(4<=m && m<=8 && 16<=n && n<=52);
        for(int j=0;j<4;j++)serial|=int(rec[2+j])<<(8*j);
        int cnt=0;
        for(int x=0;x<(1<<m);x++)if((rec[6+x/8]>>(x%8))&1)y[cnt++]=x;
        assert(cnt==n);
        return true;
    }
    void prepare(bool diff=true){
        row[m]=ones(n);
        for(int i=0;i<m;i++)row[i]=0;
        fill_n(in,1<<m,false);
        if(diff)fill_n(pairs,1<<m,0);
        for(int j=0;j<n;j++){
            int x=y[j];assert(0<=x && x<(1<<m) && !in[x]);
            in[x]=true;
            for(int p=x;p;p&=p-1)row[low(p)]|=one(j);
            if(diff)for(int k=0;k<j;k++)++pairs[x^y[k]];
        }
    }
    Bin quotient(){
        Space P,C;
        for(int i=0;i<=m;i++){
            assert(C.push(row[i]));
            for(int j=0;j<=i;j++)P.push(row[i]&row[j]);
        }
        Bin Q;
        for(W x:P.dual(n))if(C.push(x))Q.push_back(x);
        assert(int(Q.size())==n-P.rank-m-1);
        return Q;
    }
    int rank_b(const Bin& Q,W mask)const{
        int d=int(Q.size());assert(d<=63);
        Space P;
        for(int i=0;i<d;i++){
            W v=0;
            for(int j=0;j<d;j++)v|=W(par(Q[i]&Q[j]&mask))<<j;
            P.push(v);
        }
        return P.rank;
    }
    W eligible(const Bin& Q,int need)const{
        const int d=int(Q.size());
        if(d<need)return 0;
        W ok=ones(n);
        const int max_rank=2*(d-need);
        if(max_rank>=d-1)return ok;
        Bin chars{0};
        for(int j=0;j<m;j++){
            for(int k=0;k<(1<<j);k++){
                W s=chars[k]^row[j];
                if((ok&~s) && rank_b(Q,s)>max_rank)ok&=s;
                if((ok&s) && rank_b(Q,s^ones(n))>max_rank)ok&=~s;
                if(!ok)return 0;
                chars.push_back(s);
            }
        }
        return ok;
    }
};
