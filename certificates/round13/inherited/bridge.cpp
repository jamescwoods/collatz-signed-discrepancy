// MPFR gives directed logarithms. GMP half-gcd proposes fractions only.
// Remove an unsupported private interface by substituting any candidate finder:
// every single returned fraction is independently certified by public operations.
#include <gmpxx.h>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <algorithm>
#include <string>
#if __has_include(<mpfr.h>)
#include <mpfr.h>
#else
extern "C" {
struct __mpfr_struct {long _mpfr_prec; int _mpfr_sign; long _mpfr_exp; mp_limb_t *_mpfr_d;};
typedef __mpfr_struct mpfr_t[1];
void mpfr_init2(__mpfr_struct*,long);void mpfr_clear(__mpfr_struct*);
int mpfr_set_ui(__mpfr_struct*,unsigned long,int);
int mpfr_log(__mpfr_struct*,const __mpfr_struct*,int);
int mpfr_log2(__mpfr_struct*,const __mpfr_struct*,int);
long mpfr_get_z_2exp(mpz_ptr,const __mpfr_struct*);
}
#define MPFR_RNDD 3
#endif
extern "C" {
struct HMat {mp_size_t alloc,n; mp_ptr p[2][2];};
void __gmpn_hgcd_matrix_init(HMat*,mp_size_t,mp_ptr);
mp_size_t __gmpn_hgcd_itch(mp_size_t);
mp_size_t __gmpn_hgcd(mp_ptr,mp_ptr,mp_size_t,HMat*,mp_ptr);
}
mpz_class entry(const HMat&mat,int i,int j){mpz_class x;mpz_import(x.get_mpz_t(),mat.n,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,mat.p[i][j]);return x;}
mpz_class p2(long k){return mpz_class(1)<<k;}
long bits(const mpz_class&x){return mpz_sizeinbase(x.get_mpz_t(),2);}
void require(bool b,const char*s){if(!b)throw std::runtime_error(s);}
mpz_class enclosure(long B,int n,bool ratio){
  mpfr_t x; mpfr_init2(x,B+8);mpfr_set_ui(x,n,MPFR_RNDD);
  int round=ratio?mpfr_log2(x,x,MPFR_RNDD):mpfr_log(x,x,MPFR_RNDD);
  mpz_class t;long e=mpfr_get_z_2exp(t.get_mpz_t(),x);mpfr_clear(x);
  require(round<0&&e+B<=0,"unexpected MPFR format");
  // spacing is 2^e; strict downward rounding traps the true value below
  // the next B-bit grid boundary, even when the low significand bits are zero.
  return (t>>(-e-B))+p2(B);
}
void small(const mpz_class&a,const mpz_class&d){
  const mpz_class cutoff=p2(64);
  mpz_class n=a, b=d, pp=0, p=1, qq=1, q=0;
  while (b>0){
    mpz_class k=n/b,r=n%b,newp=k*p+pp,newq=k*q+qq;
    if(q>0 && newq>2){
      // q is the previous convergent denominator and newq the next.
      mpz_class start=std::max(mpz_class(2),q), err=abs(q*a-p*d)-cutoff;
      if(start<newq && start<=cutoff){
        require(err>0 && 4*start*start*start*start*start*err*err>d*d,"small best-approximation test");
      }
    }
    if(newq>cutoff)return;
    pp=p;p=newp;qq=q;q=newq;n=b;b=r;
  }
  throw std::runtime_error("too few small convergents");
}
bool slab(const mpz_class&lower,long B,long j,long u,long padding,long& qbits){
  long b=2*u+padding;mpz_class a=lower>>(B-b),d=p2(b);
  long n=mpz_size(a.get_mpz_t());std::vector<mp_limb_t> ap(n),bp(n),data(4*n+32),scratch(__gmpn_hgcd_itch(n)+32);
  mpn_copyi(ap.data(),mpz_limbs_read(a.get_mpz_t()),n);mpn_copyi(bp.data(),mpz_limbs_read(d.get_mpz_t()),mpz_size(d.get_mpz_t()));
  HMat mat;__gmpn_hgcd_matrix_init(&mat,n,data.data());__gmpn_hgcd(ap.data(),bp.data(),n,&mat,scratch.data());
  for(int col=0;col<2;col++){
    mpz_class p=entry(mat,0,col),q=entry(mat,1,col);
    if(q<=p2(u) || 2*bits(q)>5*j || gcd(p,q)!=1)continue;
    mpz_class lo=q*a-p*d,hi=lo+q;
    if((abs(lo)<<(u+1))<d && (abs(hi)<<(u+1))<d){qbits=bits(q);return true;}
  }
  return false;
}
int main(int argc,char**argv){
 if(argc!=4)return 2;int a=std::atoi(argv[1]);bool ratio=std::string(argv[2])=="ratio";long top=std::atol(argv[3]),B=2*top+1024;
 require(top>=128 && (a==2||a==3||a==5) && !(a==2&&ratio),"bad target");
 mpz_class t=enclosure(B,a,ratio);small(t>>(B-440),p2(440));long n=0,weak=top;
 for(long j=64;j<top;){long u=std::min(top,j+j/2), qb=0;bool ok=false;
   for(long pad:{50,70,90,120,160,256,384}){if(slab(t,B,j,u,pad,qb)){ok=true;break;}}
   require(ok,"could not certify fraction");weak=std::min(weak,5*j-2*qb);j=u;++n;
 }
 std::cout<<"base "<<a<<(ratio?" ratio":" natural")<<" up to log2 denominator "<<top<<", certified slabs "<<n<<", minimum doubled size surplus "<<weak<<std::endl;
}
