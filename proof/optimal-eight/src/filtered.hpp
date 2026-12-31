#pragma once
#include "geometry.hpp"
// Simultaneous totally isotropic subspaces for alternating binary forms.
// Each internal direction class is represented by a physical mask.
struct Filtered{
    static constexpr int MAX=32;
    static constexpr int FORMS=10;
    using Row=unsigned;
    struct Basis{
        Row piv=0,B[MAX]={};
        int dim=0;
        bool push(Row v){
            while(v && B[low(v)])v^=B[low(v)];
            if(!v)return false;
            ++dim;
            B[low(v)]=v;piv|=v&-v;
            return true;
        }
        int dual(int n,Row *out)const{
            int count=0;
            for(Row p=Row(ones(n))&~piv;p;p&=p-1){
                Row x=p&-p;
                for(Row r=piv;r;){
                    int i=bit_width(r)-1;r^=1u<<i;
                    x|=par(B[i]&x)<<i;
                }
                out[count++]=x;
            }
            return count;
        }
    };
    struct Pencil{
        int d,m;
        Row matrix[FORMS][MAX];
        W word[MAX];
        void initialize(const Bin& V,const Bin& masks){
            d=int(V.size());m=int(masks.size());assert(d<MAX && m<=FORMS);
            for(int i=0;i<d;i++)word[i]=V[i];
            for(int f=0;f<m;f++)for(int i=0;i<d;i++){
                Row row=0;
                for(int j=0;j<d;j++)row|=par(V[i]&V[j]&masks[f])<<j;
                assert(!(row&(1u<<i)));
                matrix[f][i]=row;
            }
        }
        W physical(Row x)const{
            W v=0;
            for(;x;x&=x-1)v^=word[low(x)];
            return v;
        }
        Row pair(int f,Row x)const{
            Row result=0;
            for(;x;x&=x-1)result^=matrix[f][low(x)];
            return result;
        }
        void restrict_to(const Pencil& old,Row *kernel,int size){
            d=size;m=old.m;
            for(int i=0;i<d;i++)word[i]=old.physical(kernel[i]);
            for(int f=0;f<m;f++)for(int i=0;i<d;i++){
                Row r=old.pair(f,kernel[i]),v=0;
                for(int j=0;j<d;j++)v|=par(r&kernel[j])<<j;
                matrix[f][i]=v;
            }
        }
    };
    W nodes=0,probes=0,leaves=0;
    Bin chosen;
    int find_probe(const Pencil& A,int k,Row* test){
        int d=A.d;
        int maxrank=min(2*k-2,2*(d-k));
        Basis best;
        Row temp[MAX]={};
        for(int step=1;step<(1<<A.m);step++){
            int j=low(step);
            Basis E;
            for(int i=0;i<d;i++){
                temp[i]^=A.matrix[j][i];
                E.push(temp[i]);
            }
            int rank=E.dim;
            if(rank>2*(d-k))return -1;
            if(rank<=maxrank && rank>best.dim){
                best=E;
                if(rank==maxrank)break;
            }
        }
        int width=d-k-best.dim/2+1;
        assert(1<=width && width<=d-best.dim);
        best.dual(d,test);
        return width;
    }
    template<class F>bool search(const Pencil& A,int k,F& visit){
        ++nodes;
        int d=A.d;
        if(d<k)return false;
        if(!visit.possible(chosen,A.word,d))return false;
        if(k==0){++leaves;return visit(chosen);}
        if(d==k){
            for(int j=0;j<A.m;j++)for(int i=0;i<d;i++)if(A.matrix[j][i])return false;
            ++leaves;
            for(int i=0;i<d;i++)chosen.push_back(A.word[i]);
            bool hit=visit(chosen);
            chosen.resize(chosen.size()-d);
            return hit;
        }
        Row test[MAX];
        int width=find_probe(A,k,test);
        if(width<0)return false;
        Row x=0;
        for(int t=1;t<(1<<width);t++){
            x^=test[low(t)];++probes;
            Basis B;
            for(int f=0;f<A.m;f++){
                B.push(A.pair(f,x));
                if(d-B.dim<k)break;
            }
            if(d-B.dim<k)continue;
            bool extra=B.push(x&-x);assert(extra);
            Row kernel[MAX];
            int size=B.dual(d,kernel);
            Pencil next;
            next.restrict_to(A,kernel,size);
            chosen.push_back(A.physical(x));
            bool hit=search(next,k-1,visit);
            chosen.pop_back();
            if(hit)return true;
        }
        return false;
    }
    template<class F>bool run(const Bin& V,const Bin& masks,int k,F visit){
        Pencil A;
        A.initialize(V,masks);
        return search(A,k,visit);
    }
};
