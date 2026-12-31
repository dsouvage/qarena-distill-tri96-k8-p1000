#include "affine.hpp"
#include "slices.hpp"
int main(){
    FILE *f=fopen("projections.bin","rb");assert(f);
    Support p;
    W orbits=0,retained=0,work=0;
    while(p.read(f)){
        if(p.m!=7 || p.n!=52)continue;
        p.prepare();
        Affine g(p);
        auto cases=g.pairs(p);
        Pairings A(p);
        SliceTable S(A);
        W count=0;
        for(const auto& D:cases){
            auto allowed=S.origins(D,ones(52));
            if(!allowed)continue;
            Lift lift(p,D);
            if(!lift.prepare(8))continue;
            ++count;
            printf("%d %d %d %llu\n",p.serial,D[0],D[1],allowed);
        }
        fprintf(stderr,"%d %d %zu %llu\n",p.serial,A.d,cases.size(),count);
        orbits+=cases.size();retained+=count;work+=count*one(A.d);
    }
    fclose(f);
    fprintf(stderr,"Orbits %llu retained %llu work %llu\n",orbits,retained,work);
}
