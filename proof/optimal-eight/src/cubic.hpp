#pragma once
#include "geometry.hpp"
// Alternating ternary tensors on F_2^7, indexed by (k,j,i), i<j<k.
struct Tensor{
    W t;
    int form[128][7]={},r[128]={};
    explicit Tensor(W data):t(data){
        int cursor=0;
        for(int k=0;k<7;k++)for(int j=0;j<k;j++)for(int i=0;i<j;i++)if((t>>(cursor++))&1){
            for(auto [a,b,c]:{tuple{i,j,k},tuple{j,i,k},tuple{i,k,j},tuple{k,i,j},tuple{j,k,i},tuple{k,j,i}})
                form[1<<a][b]^=1<<c;
        }
        for(int x=1;x<128;x++){
            if(x&(x-1))for(int i=0;i<7;i++)form[x][i]=form[x&(x-1)][i]^form[x&-x][i];
            Space M;
            for(int i=0;i<7;i++)M.push(form[x][i]);
            r[x]=M.rank;
        }
    }
    int pair(int x,int y)const{
        int out=0;
        for(;y;y&=y-1)out^=form[x][low(y)];
        return out;
    }
    int triple(int x,int y,int z)const{return par(pair(x,y)&z);}
    array<int,8> signature()const{
        array<int,8> key={};
        for(int x=0;x<128;x++)++key[r[x]/2];
        for(int j=0;j<4;j++){
            Space m;
            for(int x=0;x<128;x++)if(r[x]==2*j)m.push(x);
            key[4+j]=m.rank;
        }
        return key;
    }
    W offsets(int x)const{
        W q=0;int at=0;
        for(int j=0;j<7;j++)for(int i=0;i<j;i++)q|=W((form[x][i]>>j)&1)<<(at++);
        return q;
    }
    int value(int x)const{
        int at=0,v=0;
        for(int k=0;k<7;k++)for(int j=0;j<k;j++)for(int i=0;i<j;i++)
            v^=int(((t>>(at++))&(x>>i)&(x>>j)&(x>>k))&1);
        return v;
    }
};
struct TensorGroup{
    const Tensor& T;
    int col[128]={},source[128]={},image[128]={};
    bool used[128]={};
    using Map=array<unsigned char,128>;
    vector<Map> gen;
    W order=1;
    bool compatible(int size,int x,int y)const{
        for(int a=0;a<size;a++){
            if(col[x^source[a]]!=col[y^image[a]])return false;
            if((T.pair(x,source[a])==0)!=(T.pair(y,image[a])==0))return false;
        }
        for(int i=1;i<size;i*=2)for(int j=1;j<i;j*=2)if(
            T.triple(x,source[i],source[j])!=T.triple(y,image[i],image[j]))return false;
        return true;
    }
    void apply(int size,int y,bool mark){
        for(int j=0;j<size;j++)used[image[size+j]=y^image[j]]=mark;
    }
    bool extend(int size){
        if(size==128)return true;
        for(int y=1;y<128;y++)if(!used[y] && compatible(size,source[size],y)){
            apply(size,y,true);
            if(extend(2*size))return true;
            apply(size,y,false);
        }
        return false;
    }
    explicit TensorGroup(const Tensor& data):T(data){
        for(int x=0;x<128;x++)col[x]=T.r[x];
        used[0]=true;
        for(int n=1;n<128;n*=2){
            int best=-1,cost=999;
            for(int x=1;x<128;x++)if(!used[x]){
                int options=0;
                for(int y=1;y<128;y++)if(!used[y] && compatible(n,x,y))++options;
                if(options<cost){best=x;cost=options;}
                if(cost==1)break;
            }
            assert(best>0);
            apply(n,best,true);
            for(int i=n;i<2*n;i++)source[i]=image[i];
        }
        for(int n=1;n<128;n*=2){
            W possibilities=1;
            for(int x=1;x<128;x++)if(x!=source[n]){
                fill_n(used,128,false);
                for(int j=0;j<n;j++)used[image[j]=source[j]]=true;
                if(used[x] || !compatible(n,source[n],x))continue;
                apply(n,x,true);
                if(!extend(2*n))continue;
                Map g{};
                for(int j=0;j<128;j++)g[source[j]]=image[j];
                for(int j=0;j<128;j++)for(int k=0;k<7;k++)
                    assert((g[j]^g[j^(1<<k)])==g[1<<k]);
                for(int i=0;i<7;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)
                    assert(T.triple(1<<i,1<<j,1<<k)==T.triple(g[1<<i],g[1<<j],g[1<<k]));
                ++possibilities;gen.push_back(g);
            }
            order*=possibilities;
        }
    }
    static W GL(){
        W g=1;
        for(int i=1;i<128;i*=2)g*=128-i;
        return g;
    }
};
