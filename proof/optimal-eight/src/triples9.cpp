#include "geometry.hpp"
int main(){
    FILE*f=fopen("projections.bin","rb");assert(f);
    Support Y;
    int total=0,retained=0,maxpeak=0,peakCode=-1,peakOrigin=-1;
    while(Y.read(f)){
        if(Y.n!=52 || Y.m!=8)continue;
        ++total;
        Y.prepare();
        int a=0,b=0;
        for(int h=1;h<256;h++){
            int v=Y.pairs[h];
            if(v>a){b=a;a=v;}
            else if(v>b)b=v;
        }
        for(int o=0;o<256;o++){
            int sum=0;
            for(int j=0;j<Y.n;j++)sum+=Y.pairs[o^Y.y[j]];
            if(Y.in[o])sum-=Y.n-1;
            assert(sum>=0 && sum%3==0);
            int bound=sum/3+a+b+2+2*Y.in[o];
            if(bound>maxpeak){maxpeak=bound;peakCode=Y.serial;peakOrigin=o;}
            if(bound<236)continue;
            ++retained;
            printf("%d %d %d %d %d %d\n",Y.serial,o,sum/3,a,b,bound);
        }
    }
    fclose(f);
    fprintf(stderr,"Total %d survivors %d peak %d source %d origin %d\n",total,retained,maxpeak,peakCode,peakOrigin);
}
