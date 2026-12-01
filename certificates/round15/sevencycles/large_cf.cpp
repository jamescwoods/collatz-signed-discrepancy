// GMP is used to propose a fraction. Only the public MPFR/GMP endpoint
// and gcd tests below certify the fraction. On GMP 6.x the half-gcd
// interface makes searching very large slabs practical.
#include <gmpxx.h>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <algorithm>
#ifdef __has_include
#if __has_include(<mpfr.h>)
#include <mpfr.h>
#define HAS_MPFR_H
#endif
#endif
#ifndef HAS_MPFR_H
extern "C" {
struct __mpfr_struct {long _mpfr_prec; int _mpfr_sign; long _mpfr_exp; mp_limb_t *_mpfr_d;};
typedef __mpfr_struct mpfr_t[1];
void mpfr_init2(__mpfr_struct*,long);
void mpfr_clear(__mpfr_struct*);
int mpfr_set_ui(__mpfr_struct*,unsigned long,int);
int mpfr_log2(__mpfr_struct*,const __mpfr_struct*,int);
long mpfr_get_z_2exp(mpz_ptr,const __mpfr_struct*);
}
#define MPFR_RNDD 3
#endif
extern "C" {
struct HMat {mp_size_t alloc, n; mp_ptr p[2][2];};
void __gmpn_hgcd_matrix_init(HMat*,mp_size_t,mp_ptr);
mp_size_t __gmpn_hgcd_itch(mp_size_t);
mp_size_t __gmpn_hgcd(mp_ptr,mp_ptr,mp_size_t,HMat*,mp_ptr);
}
mpz_class ent(const HMat& h,int i,int j){
 mpz_class z; mpz_import(z.get_mpz_t(),h.n,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,h.p[i][j]); return z;
}
long bits(const mpz_class& z){return mpz_sizeinbase(z.get_mpz_t(),2);}
int main(int argc,char** argv){
 if(argc!=3 && argc!=4) return 2;
 long start=std::atol(argv[1]), top=std::atol(argv[2]);
 if(start<256||start>=top) return 2;
 mpz_class lower; long B=2*top+1024; mpfr_t x;mpfr_init2(x,B+2);mpfr_set_ui(x,7,MPFR_RNDD);
 int direction=mpfr_log2(x,x,MPFR_RNDD);
 long exponent=mpfr_get_z_2exp(lower.get_mpz_t(),x);mpfr_clear(x);
 if(exponent!=-B||direction>=0)throw std::runtime_error("dyadic log enclosure");
 // lower/2^B < log_2(7) < (lower+1)/2^B by correctly rounded MPFR.
 std::cout<<"j u bits(q) ell bits-slack\n";
 for(long j=start;j<top;){
  long u=std::min(top,j+j/5), b=2*u+680; mpz_class a=lower>>(B-b), d=mpz_class(1)<<b;
  long n=mpz_size(a.get_mpz_t());
  std::vector<mp_limb_t> ap(n),bp(n),data(4*n+32),scratch(__gmpn_hgcd_itch(n)+32);
  mpn_copyi(ap.data(),mpz_limbs_read(a.get_mpz_t()),n);
  mpn_copyi(bp.data(),mpz_limbs_read(d.get_mpz_t()),mpz_size(d.get_mpz_t()));
  HMat mat;__gmpn_hgcd_matrix_init(&mat,n,data.data());
  __gmpn_hgcd(ap.data(),bp.data(),n,&mat,scratch.data()); bool ok=false;
  for(int col=0;col<2&&!ok;++col){
   auto p=ent(mat,0,col), q=ent(mat,1,col);
   if(q<=(mpz_class(1)<<u)||bits(q)>u+600)continue;
   mpz_class lo=q*a-p*d, hi=lo+q;
   if ((abs(lo)<<(u+1))>=d||(abs(hi)<<(u+1))>=d||gcd(p,q)!=1)continue;
   // For m<=2^u, |k-m theta|>1/(2q).  Xmax<14*2^u*q; use 7^100>2^280.
   // With span<=2 there are at most (ell+1) 2^ell factors.
   long ell=((u+bits(q)+4)*100+279)/280;
   long cost=ell+bits(mpz_class(ell+1));
   if(cost>=j)throw std::runtime_error("slab margin");
   if(argc==4)std::cerr<<j<<" "<<u<<" "<<p.get_str(16)<<" "<<q.get_str(16)<<"\n";
   std::cout<<j<<" "<<u<<" "<<bits(q)<<" "<<ell<<" "<<j-cost<<std::endl;ok=true;
  }
  if(!ok) throw std::runtime_error("no certified denominator");
  j=u;
 }
}
