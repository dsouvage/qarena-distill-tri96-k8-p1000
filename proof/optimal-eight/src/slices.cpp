#include "four.hpp"
#include "slices.hpp"
int main(int argc,char**argv){
    FILE *f=fopen("projections.bin","rb");assert(f);
    Support p;
    W orbits=0,retained=0,work=0;
    while(p.read(f)){
        if(p.m!=7 || p.n!=48)continue;
        p.prepare();
        Affine g(p);
        FourOrbit v(p,g);
        Pairings A(p);
        SliceTable S(A);
        W count=0,inner=0;
        v.visit([&](const vector<int>& D){
            auto allowed=S.origins(D,ones(56));
            if(!allowed)return;
            ++count;
            if(allowed&ones(p.n))++inner;
            if(argc>1){
                printf("%d %d %d %d %d %llu\n",p.serial,D[0],D[1],D[2],D[3],allowed);
            }
        });
        fprintf(stderr,"%d %d %llu %llu %llu\n",p.serial,A.d,v.canonical,count,inner);
        orbits+=v.canonical;retained+=count;work+=count*one(A.d);
    }
    fclose(f);
    fprintf(stderr,"Orbits %llu retained %llu work %llu\n",orbits,retained,work);
}
