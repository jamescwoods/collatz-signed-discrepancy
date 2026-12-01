// Exact finite prime sums for the Marcovecchio parameter bridge.
// upper/lower logarithms and all interpolation bounds use directed integers.
#include <vector>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
using i64=int64_t;using I=__int128_t;using u64=uint64_t;
const i64 Q=1<<27,cap=1<<29;
I up(I a,I b){return (a+b-1)/b;}
int bits(i64 n){return 64-__builtin_clzll(n);}
i64 isqrt(i64 n){i64 k=std::sqrt((double)n);while(I(k+1)*(k+1)<=n)++k;while(I(k)*k>n)--k;return k;}
struct Row{i64 lower,upper;};
std::vector<Row> grid;
i64 loPsi[62], extra[62];
std::vector<std::pair<i64,i64>> pp, smallp;
i64 index_of(i64 n){if(n<(1<<20))return n;int h=bits(n)-1;return (i64(h-19)<<20)+((n-(1ll<<h))>>(h-20));}
void table(const char* name){
 std::ifstream in(name);std::vector<i64> mant(8192);i64 L;in>>L;for(auto&x:mant)in>>x;if(!in)throw std::runtime_error("lookup");
 const int block=1<<19;std::vector<int> primes;
 for(int p=2;p*p<=cap;p++){bool ok=true;for(int f:primes){if(f*f>p)break;if(p%f==0){ok=false;break;}}if(ok)primes.push_back(p);}
 i64 low=0,high=0;grid.reserve(index_of(cap)+2);
 for(int a=0;a<cap;a+=block){
  std::vector<bool>s(block,true);if(!a){s[0]=s[1]=false;}
  for(int p:primes){int st=std::max(p*p,(a+p-1)/p*p);for(int b=st;b<a+block;b+=p)s[b-a]=false;}
  for(int b=0;b<block;b++){
   int x=a+b;
   if(s[b]){
    int h=bits(x)-1; i64 idx=((i64(x)<<13)>>h)-8192;
    i64 rem=(i64(x)<<13)-((8192+idx)<<h), den=(8192+idx)<<h;
    i64 lin=rem*Q/den;
    i64 l=h*L+mant[idx]+lin-lin/16384-2;
    i64 v=h*(L+1)+mant[idx]+lin+4;
    // atanh fixed-point LUT error < 2 units; log-mantissa cell width <=128 units.
    low+=l;high+=v;

    if(x<=23171)for(i64 p=i64(x)*x;p<=cap;p*=x)pp.emplace_back(p,v);
   }
   if((i64)grid.size()==index_of(x))grid.push_back({low,high});
  }
 }
 grid.push_back({low,high}); // cap is composite, hence value at endpoint is unchanged.
 std::sort(pp.begin(),pp.end());i64 c=0;for(auto&r:pp){c+=r.second;r.second=c;}
}
I theta(i64 x,bool upper){
 if(x<cap){auto i=index_of(x);return upper?grid[i+1].upper:grid[i].lower;}
 if(upper)return up(I(x)*Q*100000002,100000000);
 // Broadbent Table 8 for psi, and Rosser-Schoenfeld (3.36).
 i64 den=x>=(1ll<<44)?1000000:x>=(1ll<<37)?125000:9000;
 return std::max(I(x)*Q*(den-1)/den, I(x)*Q-(I(x)*extra[bits(x)-1]+((1ll<<38)-1))/(1ll<<38));
}
I psi(i64 x){
 if(x<cap){
  auto it=std::upper_bound(pp.begin(),pp.end(),std::make_pair(x,INT64_MAX));
  return theta(x,true)+(it==pp.begin()?0:std::prev(it)->second);
 }
 return std::min(theta(x,true)+I(1427)*Q*(isqrt(x)+1)/1000+1,I(x)*Q+up(I(x)*loPsi[bits(x)-1],1ll<<38));
}

int main(int argc,char**argv){
 if(argc!=3)return 2;
 table(argv[1]);
 for(int h=29;h<57;h++){
   i64 rt=isqrt(1ll<<h); I d=I(Q)*(1ll<<38);
   loPsi[h]=up(d,50000000)+up(94*d,100*rt);
   extra[h]=up(d,50000000)+up(237*d,100*rt);
 }
 std::ifstream in(argv[2]);std::vector<std::vector<i64>> bands;
 i64 a,b,c,d;
 while(in>>a>>b>>c>>d)bands.push_back({a,b,c,d});
 if(bands.empty())throw std::runtime_error("empty window");
 i64 top=1ll<<39, N0=25, worst=0, wn=0,ct=0;
 const std::vector<i64> slopes={99000000,98600000,98300000,98200000,98150000,98130000,98112000,98095000,98085000};
 std::vector<i64> intercept(slopes.size(),0);
 for(i64 lo=N0;lo<top;){
  i64 hi=std::min(top,lo+std::max(i64(1),lo/100000));
  if(lo<7000000 && hi>7000000)hi=7000000;
  if(lo<15000000 && hi>15000000)hi=15000000;
  I oct=psi(26*hi/25+6);
  for(auto& v:bands){
    i64 bot=hi*v[3]/v[2],end=(lo*v[1]-1)/v[0];
    bot=std::max({bot,i64(7),isqrt(3*hi+10)});
    if(end<=bot)continue;
    I diff=theta(end,false)-theta(bot,true);
    if(diff>0)oct-=diff;
  }
  // exceptional primes divide ten nonzero integers each at most 2N.
  oct+=I(10)*bits(2*hi)*Q; // log(2)<1.
  for(size_t j=0;j<slopes.size();++j){
   I gap=oct*100000000-I(slopes[j])*lo*Q;
   if(gap>0)intercept[j]=std::max(intercept[j],i64(up(gap,100000000ll*Q)));
  }
  i64 cost=up(oct*100000000,lo*I(Q));
  if(cost>worst){worst=cost;wn=lo;}lo=hi;++ct;
  if(lo==7000000){ct=0;worst=0;}
  if(lo==15000000){std::cout<<"for 7M<=N<15M, 1e-8 units: "<<worst<<" intervals "<<ct<<std::endl;ct=0;worst=0;}
 }
 for(size_t j=0;j<slopes.size();++j){std::cout<<"clearance slope/1e8 and all-N intercept in nats: "<<slopes[j]<<" "<<intercept[j]<<std::endl;}
 std::cout<<"all-N prime cost excluding pole content, in 1e-8: "<<worst<<" largest at mesh left "<<wn<<" intervals "<<ct<<std::endl;
}
