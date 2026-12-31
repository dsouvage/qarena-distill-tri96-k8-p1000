#pragma once
#include "lift.hpp"
// For a projected support Y and an affine form L, let A_L be the
// multiplication pairing on Q=(C*C)^perp/C. Cache its radical on Y.
struct Pairings{
    const Support& p;
    Bin Q,chars;
    Bin radical[256];
    int d,N;
    explicit Pairings(Support& y):p(y),Q(y.quotient()),chars(span(Bin(y.row,y.row+y.m+1))),d(int(Q.size())),N(1<<y.m){
        assert(p.m<=7);
        for(int i=0;i<2*N;i++){
            Space E;
            for(int j=0;j<d;j++){
                W v=0;
                for(int h=0;h<d;h++)v|=W(par(Q[j]&Q[h]&chars[i]))<<h;
                E.push(v);
            }
            for(W u:E.dual(d)){
                W w=0;
                for(;u;u&=u-1)w^=Q[low(u)];
                radical[i].push_back(w);
            }
            assert(!(E.rank&1));
        }
    }
};

