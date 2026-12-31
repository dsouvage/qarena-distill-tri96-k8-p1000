#include "geometry.hpp"
// Affine equivalence preserves every statistic below.
// Hash collisions lead only to further checks.
W mix(W x){
    x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;
    x*=0x94d049bb133111ebULL;return x^(x>>31);
}
struct Record{
    W key;
    unsigned char bits[32];
    int n,m,number;
    void restore(Support& p)const{
        p.n=n;p.m=m;p.serial=number;
        int j=0;
        for(int x=0;x<(1<<m);x++)if((bits[x/8]>>(x%8))&1)p.y[j++]=x;
        assert(j==n);p.prepare();
    }
};
W initial(const Support& p){
    W tag[32];
    for(int i=0;i<32;i++)tag[i]=mix(i+1);
    W hash=mix(100*p.n+p.m);
    for(int i=0;i<p.n;i++){
        W s=0;
        for(int j=0;j<p.n;j++)s+=tag[p.pairs[p.y[i]^p.y[j]]];
        hash+=mix(s);
    }
    return hash;
}
W refine(const Support& p){
    int n=1<<p.m;
    W c[256],next[256],pcolor[256],newcolor[256];
    for(int x=0;x<n;x++){c[x]=mix(p.pairs[x]+1);pcolor[x]=mix(1+p.in[x]);}
    W hash=0;
    for(int step=0;step<3;step++){
        for(int x=0;x<n;x++){
            W a=0,b=0;
            for(int y=0;y<n;y++){
                a+=pcolor[x^y]*c[y];
                b+=c[x^y]*c[y]+pcolor[x^y]*pcolor[y];
            }
            newcolor[x]=mix(a+pcolor[x]);next[x]=mix(b+c[x]);
            hash+=newcolor[x]+next[x];
        }
        copy_n(next,n,c);copy_n(newcolor,n,pcolor);
    }
    // Refine also by the joint spectra of pairs of linear functions
    // after translating each support point to the origin.
    Bin chars=span(Bin(p.row,p.row+p.m));
    int weight[256]={};
    for(int x=0;x<n;x++)weight[x]=wt(chars[x]);
    for(int i=0;i<p.n;i++){
        W labels[256];
        for(int x=0;x<n;x++)
            labels[x]=mix(1+(par(p.y[i]&x)?p.n-weight[x]:weight[x]));
        W total=0;
        for(int x=0;x<n;x++){
            W r=0;
            for(int y=0;y<n;y++)r+=labels[y]*labels[x^y];
            total+=mix(labels[x]+r);
        }
        hash+=mix(total);
    }
    return hash;
}
W second(const Support& p){
    Bin chars=span(Bin(p.row,p.row+p.m));
    int n=1<<p.m,w[256]={};
    W answer=0;
    for(int x=0;x<n;x++)w[x]=wt(chars[x]);
    for(int i=0;i<p.n;i++)for(int j=0;j<p.n;j++)if(i!=j){
        W hue[256],sum=0;
        for(int x=0;x<n;x++){
            int vote=par(p.y[i]&x)?p.n-w[x]:w[x];
            hue[x]=mix(1+2*vote+par((p.y[i]^p.y[j])&x));
        }
        for(int x=0;x<n;x++){
            W u=0;
            for(int y=0;y<n;y++)u+=hue[y]*hue[x^y];
            sum+=mix(u+hue[x]);
        }
        answer+=mix(sum);
    }
    return answer;
}
int main(){
    FILE*f=fopen("projections.bin","rb");assert(f);
    Support p;
    vector<Record> table;
    table.reserve(1321500);
    map<pair<int,int>,int> counts;
    while(p.read(f)){
        p.prepare();
        assert(counts[make_pair(p.n,p.m)]++==p.serial);
        assert(::rank(Bin(p.row,p.row+p.m+1))==p.m+1);
        for(int i=0;i<=p.m;i++)for(int j=0;j<=i;j++)for(int k=0;k<=j;k++)
            assert(!par(p.row[i]&p.row[j]&p.row[k]));
        Record r{};r.n=p.n;r.m=p.m;r.number=p.serial;
        for(int j=0;j<p.n;j++)r.bits[p.y[j]/8]|=1<<(p.y[j]%8);
        r.key=initial(p);
        table.push_back(r);
    }
    fclose(f);
    auto cmp=[](const Record& a,const Record& b){return a.key<b.key;};
    sort(table.begin(),table.end(),cmp);
    int tied=0,left=0;
    for(int i=0;i<int(table.size());){
        int j=i+1;
        while(j<int(table.size()) && table[j].key==table[i].key)j++;
        if(j>i+1){
            tied+=j-i;
            map<W,vector<int>> seen;
            for(int s=i;s<j;s++){
                table[s].restore(p);
                auto& earlier=seen[refine(p)];
                for(int v:earlier){
                    Support old;
                    table[v].restore(old);
                    if(second(p)==second(old)){
                        ++left;
                        printf("TIE %d %d %d %d\n",p.n,p.m,p.serial,old.serial);
                    }
                }
                earlier.push_back(s);
            }
        }
        i=j;
    }
    for(auto [pair,n]:counts)printf("Length %d affine dimension %d classes %d\n",pair.first,pair.second,n);
    printf("Verified %zu supports. Refined %d tied records. Unresolved collisions %d.\n",table.size(),tied,left);
    return int(left!=0);
}
