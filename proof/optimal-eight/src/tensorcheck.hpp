#pragma once
#include "filtered.hpp"
#include "compare.hpp"
struct TensorCheck{
    int inputs,defect;
    W all=ones(56);
    Bin S;
    const Bin canon;
    W tests=0,high=0,hits=0;
    bool stop;
    TensorCheck(int n,int delta,const Centered& C,bool first):inputs(n),defect(delta),S(C.S),canon(C.words),stop(first){}
    static unsigned projection(W x,const W* v,int n){
        unsigned y=0;
        for(int j=0;j<n;j++)y|=unsigned(par(x&v[j]))<<j;
        return y;
    }
    bool possible(const Bin& selected,const W* extra,int d)const{
        int f=int(selected.size());
        if(!f)return true;
        W vectors[32];
        for(int i=0;i<f;i++)vectors[i]=selected[i];
        if(inputs==56)vectors[f++]=all;
        int n=d+f;
        for(int i=0;i<d;i++)vectors[f+i]=extra[i];
        Filtered::Basis gram;
        for(int i=0;i<f;i++)gram.push(projection(vectors[i],vectors,n));
        if(gram.dim<f-defect)return false;
        for(int i=f;i<n && gram.dim<8;i++)gram.push(projection(vectors[i],vectors,n));
        if(gram.dim<8)return false;
        if(n<=12){
            // All affine characters taking value one at the origin must
            // induce the same nonsingular pairing on the target space.
            for(W s:canon)if(s){
                Filtered::Basis opposite;
                for(int i=0;i<n;i++){
                    opposite.push(projection(vectors[i]&~s,vectors,n));
                    if(opposite.dim>=8)break;
                    if(opposite.dim+n-1-i<8)return false;
                }
            }
        }
        return true;
    }
    bool operator()(const Bin& input){
        ++tests;
        Bin E=input;
        if(inputs==55){
            for(W& x:E)if(x&1)x^=all;
            E.push_back(all^1);
        }else E.push_back(all);
        int n=int(E.size()),k=n-defect;
        assert(k==(inputs==55?9:8));
        Filtered::Basis G;
        for(W x:E)G.push(projection(x,E.data(),n));
        if(G.dim!=k)return false;
        ++high;
        W radical=0;
        if(defect){
            unsigned basis[32];
            assert(G.dual(n,basis)==1);
            for(int i=0;i<n;i++)if(basis[0]&(1<<i))radical^=E[i];
            for(W x:E)if(projection(radical&x,E.data(),n))return false;
        }
        Bin prim;
        Space span0;
        if(radical)span0.push(radical);
        for(W v:span(E))if(par(v)){
            // For a primitive idempotent, multiplication by v is the
            // outer product of the functional <v,-> with itself.
            bool ok=true;
            W target=projection(v,E.data(),n);
            for(int i=0;i<n;i++){
                if(projection(v&E[i],E.data(),n)!=((target>>i)&1?target:0)){
                    ok=false;break;
                }
            }
            if(ok && span0.push(v))prim.push_back(v);
        }
        if(int(prim.size())!=k)return false;
        for(int i=0;i<k;i++)for(int j=0;j<i;j++){
            W p=prim[i]&prim[j];
            if(par(p))return false;
            for(int a=0;a<j;a++)if(par(prim[a]&p))return false;
        }
        ++hits;
        printf("%d %d %llu %zu",inputs,defect,radical,S.size());
        for(W x:S)printf(" %llu",x);
        for(W x:prim)printf(" %llu",x);
        printf("\n");fflush(stdout);
        return stop;
    }
};
