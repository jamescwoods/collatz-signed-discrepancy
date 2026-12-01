#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <algorithm>
using I=std::uint64_t;
static constexpr I H=1500000000, mod=65536;
static I odd(I n) {
    if(n>UINT64_MAX/3) std::abort();
    I u=3*n-1;return u/(u&-u);
}
int main(){
    assert(odd(1)==1 && odd(5)==7 && odd(7)==5);
    I cycle[]={17,25,37,55,41,61,91};
    for(unsigned i=0;i<7;i++) assert(odd(cycle[i])==cycle[(i+1)%7]);
    I tested=0,remaining=0,most=0,big=0;
    for(I r=1;r<mod;r+=2) {
        I y=r,p3=1;bool desc=false;
        for(int j=1;j<=16;j++){
            if(y&1){y=3*y-1;p3*=3;}
            y/=2;
            if(y<r && p3<=(I(1)<<j)){desc=true;break;}
        }
        if(desc)continue;
        remaining++;
        for(I n=r;n<=H;n+=mod) {
            if(n==1||n==5||n==17)continue;
            I x=n;int j=0;
            do{x=odd(x);big=std::max(big,x);++j;}while(x>=n && j<4096);
            if(x>=n) {std::cerr<<"unresolved "<<n<<"\n";return 1;}
            most=std::max(most,I(j));
            tested++;
        }
    }
    std::cout<<"odd minima through "<<H<<" live residues "<<remaining<<" direct "<<tested<<" largest stopping time "<<most<<" largest intermediate "<<big<<"\n";
}
