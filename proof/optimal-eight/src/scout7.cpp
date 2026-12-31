#include "slices.hpp"
#include "affine.hpp"
int main(){
    W t,q,lo,hi;int a,c;
    int index=0,good=0,total=0,reduced=0;
    map<int,int> triples;
    while(scanf("%llu%llu%d%d%llu%llu",&t,&q,&a,&c,&lo,&hi)==6){
        ++index;
        Support X;X.n=56;X.m=7;
        int n=0;
        for(int v=0;v<128;v++)if((v<64?lo:hi)&one(v%64))X.y[n++]=v;
        assert(n==56);
        X.prepare();
        bool covered=true;
        for(int h=1;h<128;h++)if(!X.pairs[h])covered=false;
        if(!covered)continue;
        W marks=0;
        for(int i=0;i<n;i++){
            bool possible=true;
            for(int j=0;j<n;j++)if(j!=i && X.pairs[X.y[i]^X.y[j]]<4)possible=false;
            if(possible)marks|=one(i);
        }
        Bin spanrows=span(Bin(X.row,X.row+7));
        for(W mask:spanrows){
            for(W h:{mask,mask^ones(n)}){
                if(wt(h)>=22 || !(marks&h))continue;
                Space R;
                for(W b=h;b;b&=b-1)R.push(X.y[low(b)]|128);
                if(wt(h)<2*R.rank+8)marks&=~h;
            }
        }
        Bin Q=X.quotient();
        if(marks)marks=nondegenerate(X,Q,marks);
        if(marks){
            ++good;total+=wt(marks);
            Affine G(X);
            W reps=0;
            while(marks){
                int v=low(marks);reps|=one(v);marks^=one(v);
                vector<int> pending={X.y[v]};
                for(int j=0;j<int(pending.size());j++)for(const auto& g:G.gen){
                    int y=g[pending[j]];
                    int h=int(find(X.y,X.y+n,y)-X.y);
                    if(marks&one(h)){marks^=one(h);pending.push_back(y);}
                }
            }
            reduced+=wt(reps);
            printf("A %d %zu %llu %llu %llu\n",index,Q.size(),lo,hi,reps);
        }
        for(int o=0;o<128;o++)if(!X.in[o]){
            int T=0;
            for(int j=0;j<n;j++)T+=X.pairs[X.y[j]^o];
            assert(T%3==0);T/=3;
            if(T<236)continue;
            ++triples[T];
            printf("B %d %d %llu %llu %d\n",index,T,lo,hi,o);
        }
    }
    fprintf(stderr,"Total %d good %d marks %d reduced %d\n",index,good,total,reduced);
    for(auto [u,k]:triples)fprintf(stderr,"Triples %d count %d\n",u,k);
}
