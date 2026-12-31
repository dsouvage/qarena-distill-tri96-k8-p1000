#include "four.hpp"
#include "lift.hpp"
struct Triples{
    const Support& y;
    int base[128]={},peak=0;
    W groups=0,eligible=0,orientations=0,assignments=0;
    explicit Triples(const Support& p):y(p){
        for(int o=0;o<128;o++){
            int sum=0;
            for(int i=0;i<y.n;i++)sum+=y.pairs[o^y.y[i]];
            if(y.in[o])sum-=y.n-1;
            assert(sum>=0 && sum%3==0);
            base[o]=sum/3;
        }
    }
    void test(const vector<int>& D){
        ++groups;
        int d=int(D.size());
        bool reported=false;
        for(int o=0;o<128;o++){
            if(find(D.begin(),D.end(),o)!=D.end())continue;
            int bound=base[o]+d*y.in[o];
            for(int i=0;i<d;i++){
                bound+=y.pairs[D[i]^o];
                for(int j=0;j<i;j++){
                    bound+=2*y.in[o^D[i]^D[j]];
                    for(int k=0;k<j;k++)bound+=4*((o^D[i]^D[j]^D[k])==0);
                }
            }
            peak=max(peak,bound);
            if(bound<236)continue;
            if(!reported){
                Lift w(y,D);
                if(!w.prepare(6))return;
                ++eligible;
                assignments+=one(int(w.Q.size()));
                reported=true;
            }
            ++orientations;
            printf("%d %d",y.n,y.serial);
            for(int a:D)printf(" %d",a);
            printf(" %d %d %d\n",o,base[o],bound);
        }
    }
};
int main(){
    FILE*f=fopen("projections.bin","rb");assert(f);
    Support p;
    W groups=0,eligible=0,orientations=0,assignments=0;
    int peak=0;
    while(p.read(f)){
        if(p.m!=7 || (p.n!=52 && p.n!=48))continue;
        p.prepare();
        Affine g(p);
        Triples T(p);
        if(p.n==52){
            for(const auto& D:g.pairs(p))T.test(D);
        }else{
            FourOrbit v(p,g);
            v.visit([&](const vector<int>& D){T.test(D);});
        }
        fprintf(stderr,"%d %d %llu %llu %llu %llu %d\n",p.n,p.serial,T.groups,T.eligible,T.orientations,T.assignments,T.peak);
        groups+=T.groups;eligible+=T.eligible;orientations+=T.orientations;assignments+=T.assignments;
        peak=max(peak,T.peak);
    }
    fclose(f);
    fprintf(stderr,"Groups %llu eligible %llu orientations %llu assignments %llu peak %d\n",groups,eligible,orientations,assignments,peak);
}
