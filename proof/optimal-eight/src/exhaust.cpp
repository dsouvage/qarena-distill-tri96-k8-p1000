#include "tensorcheck.hpp"
#include "lift.hpp"

struct Census{
    W cases=0,runs=0,probes=0,nodes=0,visits=0,hits=0;
    void check(const Support& X,bool inside,int expected){
        ++cases;
        Centered C(X,0);
        Bin V;
        if(inside){
            assert(X.y[0]==0);
            Support copy=X;
            V=copy.quotient();
        }else{
            assert(!X.in[0]);
            Bin W0=C.logical();
            Space B;
            for(W s:C.S)B.push(s);
            assert(B.push(ones(56)));
            for(W v:W0)if(B.push(v))V.push_back(v);
        }
        assert(int(V.size())==expected-int(!inside));
        for(int defect=0;defect<=int(!inside);defect++){
            Filtered engine;Filtered::Pencil A;
            A.initialize(V,C.S);
            TensorCheck output(inside?55:56,defect,C,false);
            engine.search(A,inside?8:7+defect,output);
            ++runs;probes+=engine.probes;nodes+=engine.nodes;
            visits+=output.tests;hits+=output.hits;
        }
    }
    void report()const{
        fprintf(stderr,"Cases %llu runs %llu probes %llu nodes %llu leaves %llu T witnesses %llu\n",
            cases,runs,probes,nodes,visits,hits);
    }
};
void cubic(){
    Census inside,outside;
    char tag;int cmp,d;
    W lo,hi;
    while(scanf(" %c%d%d%llu%llu",&tag,&cmp,&d,&lo,&hi)==5){
        assert((tag=='A' || tag=='B') && (cmp==0 || cmp==1));
        Support X;X.m=7;X.n=56;
        int n=0;
        for(int x=0;x<128;x++)if(((x<64?lo:hi)>>(x%64))&1)X.y[n++]=x;
        assert(n==56);
        X.prepare(false);
        (tag=='A'?inside:outside).check(X,tag=='A',d);
    }
    inside.report();outside.report();
    assert(!inside.hits && outside.hits);
}
void projected_cases(){
    FILE *f=fopen("projections.bin","rb");assert(f);
    Support p;
    map<pair<int,int>,Support> sectors;
    while(p.read(f))if(p.m==7)sectors[{p.n,p.serial}]=p;
    fclose(f);
    Census inside;
    int n,serial,d;W b,possible;
    while(scanf("%d%d%d",&n,&serial,&d)==3){
        p=sectors.at({n,serial});p.prepare(false);
        vector<int> D((56-n)/2);
        for(int& x:D)assert(scanf("%d",&x)==1);
        assert(scanf("%llu%llu",&b,&possible)==2);
        Lift w(p,D);Support X;
        w.support(X,b);
        for(W m=possible;m;m&=m-1){
            Support Y=X;
            int mark=X.y[low(m)];
            for(int i=0;i<56;i++)Y.y[i]^=mark;
            swap(Y.y[0],Y.y[low(m)]);
            Y.prepare(false);
            inside.check(Y,true,d);
        }
    }
    inside.report();assert(!inside.hits);
}
int main(int argc,char**argv){
    assert(argc==2);
    if(!strcmp(argv[1],"--cubic"))cubic();
    else if(!strcmp(argv[1],"--projected"))projected_cases();
    else return 1;
}
