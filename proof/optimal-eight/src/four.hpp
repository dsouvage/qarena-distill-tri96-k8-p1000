#pragma once
#include "affine.hpp"
struct FourOrbit{
    const Support& p;
    const Affine& g;
    int choose[129][5]={},lab[128]={},index[128]={},u=0;
    Bin defects;
    vector<unsigned char> seen;
    W total=0,raw=0,canonical=0;
    W key[128]={};
    void signatures(){
        // The extra points must annihilate every quadratic vanishing on Y.
        int dim=p.m;
        auto moments=[&](int x){
            W v=0;
            int at=0;
            x|=1<<dim;
            for(int j=0;j<=dim;j++)for(int i=0;i<j;i++)
                v|=W((x>>i)&(x>>j)&1)<<(at++);
            return v|one(at);
        };
        Space R;
        for(int j=0;j<p.n;j++)R.push(moments(p.y[j]));
        for(int a=0;a<128;a++)key[a]=R.reduce(moments(a));
    }
    FourOrbit(const Support& source,const Affine& group):p(source),g(group){
        for(int i=0;i<=128;i++){
            choose[i][0]=1;
            for(int j=1;j<=min(i,4);j++)choose[i][j]=choose[i-1][j-1]+choose[i-1][j];
        }
        for(int x=0;x<128;x++){
            if(!p.in[x]){lab[u]=x;index[x]=u++;}
            if(x && p.pairs[x]<8)defects.push_back(x);
        }
        sort(defects.begin(),defects.end(),[&](W a,W b){return p.pairs[a]<p.pairs[b];});
        seen.assign(choose[u][4],0);
        signatures();
    }
    static void order(int& a,int& b,int& c,int& d){
        if(a<b)swap(a,b);if(c<d)swap(c,d);
        if(a<c)swap(a,c);if(b<d)swap(b,d);
        if(b<c)swap(b,c);
    }
    int id(int a,int b,int c,int d)const{
        return choose[index[a]][4]+choose[index[b]][3]+choose[index[c]][2]+index[d];
    }
    bool admissible(int a,int b,int c,int d)const{
        if(key[a]^key[b]^key[c]^key[d])return false;
        for(int h:defects){
            int y=p.pairs[h]+2*(p.in[a^h]+p.in[b^h]+p.in[c^h]+p.in[d^h]);
            if(y>=8)continue;
            y+=4*(((a^b)==h)+((a^c)==h)+((a^d)==h)+((b^c)==h)+((b^d)==h)+((c^d)==h));
            if(y<8)return false;
        }
        return true;
    }
    void mark(int a,int b,int c,int d){
        seen[id(a,b,c,d)]=1;
        vector<array<int,4>> queue={{a,b,c,d}};
        for(int k=0;k<int(queue.size());k++){
            auto t=queue[k];
            for(const auto& map:g.gen){
                int w=map[t[0]],x=map[t[1]],y=map[t[2]],z=map[t[3]];
                order(w,x,y,z);
                int r=id(w,x,y,z);
                if(seen[r])continue;
                seen[r]=1;
                queue.push_back({w,x,y,z});
            }
        }
    }
    template<class F>void visit(F callback){
        for(int i=3;i<u;i++)for(int j=2;j<i;j++)for(int k=1;k<j;k++)for(int l=0;l<k;l++){
            int a=lab[i],b=lab[j],c=lab[k],d=lab[l];
            ++total;
            if(!admissible(a,b,c,d))continue;
            ++raw;
            if(seen[id(a,b,c,d)])continue;
            mark(a,b,c,d);
            ++canonical;
            callback(vector<int>{a,b,c,d});
        }
    }
};
