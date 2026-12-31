#pragma once
#include "geometry.hpp"
struct Exact56{
    using Wide=__int128;
    long long K[57][57]={};
    long long ref[57]={};
    Exact56(){
        for(int w=0;w<=56;w++){
            K[w][0]=1;K[w][1]=56-2*w;
            for(int l=2;l<=56;l++){
                long long x=(56-2*w)*K[w][l-1]-(58-l)*K[w][l-2];
                assert(x%l==0);
                K[w][l]=static_cast<long long>(x/l);
            }
        }
        for(int t=0;t<=56;t++){
            Wide sum=Wide(K[0][t])+12*Wide(K[22][t])+4*Wide(K[24][t])+12*Wide(K[26][t])
                     +48*Wide(K[28][t])+36*Wide(K[30][t])+11*Wide(K[32][t])+4*Wide(K[34][t]);
            assert(sum%128==0);
            ref[t]=static_cast<long long>(sum/128);
        }
        assert(ref[3]==240 && ref[4]==2946);
    }
    int compare(const int *hist,int m)const{
        Wide v=0;
        for(int t=0;t<=56;t++){
            Wide count=0;
            for(int w=0;w<=56;w++)if(hist[w])count+=Wide(hist[w])*K[w][t];
            assert(count>=0 && (count&ones(m))==0);
            v=999*v+(count>>m)-ref[t];
            if(v>Wide(one(56)))return 1;
            if(v<-Wide(one(56)))return -1;
        }
        return (v>0)-(v<0);
    }
};
struct Centered{
    int m;
    Bin S,words;
    int hist[57]={};
    Centered(const Support& X,int o):m(X.m){
        for(int i=0;i<m;i++)S.push_back(X.row[i]^(((o>>i)&1)?ones(56):0));
        words=span(S);
        for(W x:words)++hist[wt(x)];
        assert(hist[0]==1);
    }
    Bin logical()const{
        Space P,A;
        for(int i=0;i<m;i++){
            A.push(S[i]);
            for(int j=0;j<=i;j++)P.push(S[i]&S[j]);
        }
        Bin V;
        if(!P.reduce(ones(56)))return V;
        for(W x:P.dual(56))if(A.push(x))V.push_back(x);
        return V;
    }
    bool sufficient(const Bin& V)const{
        if(V.size()<8)return false;
        for(W h:words)if(wt(h)>56-2*(m-1)-8){
            Space W0;
            for(W x:S)W0.push(x&~h);
            if(56-wt(h)<2*W0.rank+8)return false;
        }
        Support temp;temp.n=56;
        if(temp.rank_b(V,ones(56))<8)return false;
        int bound=2*(int(V.size())-8);
        for(W w:words){
            if(temp.rank_b(V,w)>bound || temp.rank_b(V,ones(56)^w)<8)return false;
        }
        return true;
    }
};
