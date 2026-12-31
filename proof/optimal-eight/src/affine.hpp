#pragma once
#include "geometry.hpp"
// Find a generating list of affine symmetries by a stabilizer chain.
// Exact verification of every map on the full point space is compulsory.
struct Affine{
    static constexpr int M=128;
    using Perm=array<unsigned char,M>;
    int size,m;
    int pc[M]={},dc[M]={};
    int source[M]={},target[M]={};
    bool used[M]={};
    vector<Perm> gen;
    W order=1;
    static W mix(W x){
        x^=x>>30; x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;
        x*=0x94d049bb133111ebULL;return x^(x>>31);
    }
    int refine(int* color,bool point){
        W keys[M]={};
        for(int i=0;i<size;i++){
            keys[i]=mix(color[i]);
            for(int j=0;j<size;j++)if(point){
                keys[i]+=mix((pc[j]<<9)|dc[i^j]);
            }else{
                keys[i]+=mix((pc[j]<<9)|pc[i^j]);
                keys[i]+=mix((dc[j]<<9)|dc[i^j]|(1<<18));
            }
        }
        map<pair<int,W>,int> index;
        for(int i=0;i<size;i++){
            auto key=pair<int,W>(color[i],keys[i]);
            if(!index.count(key))index[key]=int(index.size());
            color[i]=index[key];
        }
        return int(index.size());
    }
    bool matches(int count,int x,int y)const{
        if(pc[x]!=pc[y])return false;
        for(int j=0;j<count;j++){
            if(dc[x^source[j]]!=dc[y^target[j]])return false;
            if(pc[x^source[j]^source[0]]!=pc[y^target[j]^target[0]])return false;
        }
        return true;
    }
    void fill(int count,int y,bool flag){
        if(!count){used[y]=flag;target[0]=y;return;}
        for(int i=0;i<count;i++){
            int z=target[i]^target[0]^y;
            target[count+i]=z;used[z]=flag;
        }
    }
    bool completion(int count){
        if(count==size)return true;
        int x=source[count];
        for(int y=0;y<size;y++)if(!used[y] && matches(count,x,y)){
            fill(count,y,true);
            if(completion(count*2))return true;
            fill(count,y,false);
        }
        return false;
    }
    explicit Affine(const Support& p):size(1<<p.m),m(p.m){
        assert(size<=M);
        for(int i=0;i<size;i++){
            pc[i]=p.in[i];
            dc[i]=i?p.pairs[i]:100;
        }
        int last=-1;
        for(int k=0;k<6;k++){
            int n1=refine(pc,true),n2=refine(dc,false);
            if(last==n1+n2)break;
            last=n1+n2;
        }
        for(int count=0;count<size;count=count?count*2:1){
            int best=-1,least=10000;
            for(int x=0;x<size;x++)if(!used[x]){
                int choices=0;
                for(int y=0;y<size;y++)if(!used[y] && matches(count,x,y))++choices;
                if(choices<least){least=choices;best=x;}
                if(least==1)break;
            }
            assert(best>=0 && least>0);
            fill(count,best,true);
            for(int i=count;i<max(1,2*count);i++)source[i]=target[i];
        }
        for(int count=0;count<size;count=count?count*2:1){
            int x=source[count];
            W orbit=1;
            for(int y=0;y<size;y++)if(x!=y){
                fill_n(used,size,false);
                for(int j=0;j<count;j++){used[source[j]]=true;target[j]=source[j];}
                if(used[y] || !matches(count,x,y))continue;
                fill(count,y,true);
                if(!completion(max(1,2*count)))continue;
                Perm perm{};
                for(int j=0;j<size;j++)perm[source[j]]=target[j];
                for(int u=0;u<size;u++){
                    assert(p.in[u]==p.in[perm[u]]);
                    for(int i=0;i<m;i++)assert((perm[u]^perm[u^(1<<i)])==(perm[0]^perm[1<<i]));
                }
                gen.push_back(perm);
                ++orbit;
            }
            order*=orbit;
        }
    }
    vector<vector<int>> pairs(const Support& p)const{
        bool visited[M*M]={};
        vector<vector<int>> out;
        for(int a=0;a<size;a++)if(!p.in[a])for(int b=0;b<a;b++)if(!p.in[b]){
            int root=a*M+b;if(visited[root])continue;
            visited[root]=true;out.push_back({a,b});
            vector<int> todo={root};
            for(int i=0;i<int(todo.size());i++){
                int x=todo[i]/M,y=todo[i]%M;
                for(const Perm& g:gen){
                    int u=g[x],v=g[y];if(u<v)swap(u,v);
                    int id=u*M+v;
                    if(!visited[id]){visited[id]=true;todo.push_back(id);}
                }
            }
        }
        return out;
    }
};
