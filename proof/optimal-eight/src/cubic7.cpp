#include "cubic.hpp"
int monomials(int x){
    int v=0,at=0;
    for(int j=0;j<7;j++)for(int i=0;i<j;i++)v|=((x>>i)&(x>>j)&1)<<(at++);
    return v;
}
struct Chart{
    int d=0;
    Space shifts;
    Bin reps;
    int pack(W q)const{
        q=shifts.reduce(q);
        int result=0;
        for(int j=0;j<d;j++)if(reps[j]&q)result|=1<<j;
        return result;
    }
    explicit Chart(const Tensor& T){
        for(int h=1;h<128;h*=2)shifts.push(T.offsets(h));
        for(int j=0;j<21;j++)if(!(one(j)&shifts.piv))reps.push_back(one(j));
        d=int(reps.size());
    }
};
struct Move{
    int bottom[1024]={},top[2048]={};
    Move(const Tensor& T,const Chart& c,const TensorGroup::Map& g){
        auto pull=[&](auto f){
            int q=0,at=0;
            for(int j=0;j<7;j++)for(int i=0;i<j;i++){
                int x=g[1<<i],y=g[1<<j];
                q|=(f(x)^f(y)^f(x^y))<<(at++);
            }
            return c.pack(q);
        };
        bottom[0]=pull([&](int x){return T.value(x);});
        for(int j=0;j<c.d;j++){
            int v=pull([&](int x){return par(monomials(x)&c.reps[j]);});
            int *target=j<10?bottom:top;
            int n=1<<(j<10?j:j-10);
            for(int a=0;a<n;a++)target[a+n]=target[a]^v;
        }
    }
    int apply(int q)const{return bottom[q&1023]^top[q>>10];}
};
Bin charts(const Tensor& T,const TensorGroup& G){
    Chart c(T);
    if(!T.t){
        Bin result{0};
        W y=0;
        for(int j=1;j<7;j+=2){
            y|=one(j*(j-1)/2+j-1);
            result.push_back(y);
        }
        return result;
    }
    vector<Move> transforms;
    for(const auto& g:G.gen)transforms.emplace_back(T,c,g);
    Bin coeffs=span(c.reps),representatives;
    vector<unsigned char> visited(one(c.d));
    for(int i=0;i<(1<<c.d);i++)if(!visited[i]){
        representatives.push_back(coeffs[i]);visited[i]=1;
        vector<int> pending{i};
        for(int j=0;j<int(pending.size());j++)for(const auto& h:transforms){
            int v=h.apply(pending[j]);
            if(!visited[v]){visited[v]=1;pending.push_back(v);}
        }
    }
    return representatives;
}
int main(){
    const Bin cases={0,16,17179901952,268443648,539099136,524356,2105360,17184064016,17181966360,4298244128,34873600,9697247361};
    W mass=0;int count=0;
    set<array<int,8>> keys;
    for(W t:cases){
        Tensor T(t);
        assert(keys.insert(T.signature()).second);
        TensorGroup G(T);
        assert(G.GL()%G.order==0);
        mass+=G.GL()/G.order;
        auto q=charts(T,G);
        int raw=0;
        for(W b:q){
            int values[128],W0[128];
            for(int x=0;x<128;x++){
                values[x]=T.value(x)^par(b&monomials(x));
                W0[x]=values[x]?-1:1;
            }
            for(int d=1;d<128;d*=2)for(int i=0;i<128;i+=2*d)for(int j=i;j<i+d;j++){
                int u=W0[j],v=W0[j+d];W0[j]=u+v;W0[j+d]=u-v;
            }
            for(int a=0;a<128;a++)if(abs(W0[a])==16){
                W lo=0,hi=0;
                for(int x=0;x<128;x++)if(values[x]^par(x&a)^(W0[a]<0)){
                    if(x<64)lo|=one(x);else hi|=one(x-64);
                }
                assert(wt(lo)+wt(hi)==56);
                printf("%llu %llu %d %d %llu %llu\n",t,b,a,int(W0[a]<0),lo,hi);
                ++raw;
            }
        }
        fprintf(stderr,"cubic %llu group %llu quadratic classes %zu weight-56 forms %d\n",t,G.order,q.size(),raw);
        count+=raw;
    }
    assert(mass==one(35));fprintf(stderr,"Full cubic mass %llu, coefficient cases %d\n",mass,count);
}
