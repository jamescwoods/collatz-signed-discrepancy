"""Standalone auditor for the long signed-three CF bands, no C++ compiler/headers.
Uses correctly rounded MPFR and GMP's half-gcd as a proposal. All accepted
witnesses pass a separate coprimality and directed endpoint test. Requires
a standard 64-bit little-endian GMP 6/Linux runtime and MPFR 4.
Install optional gmpy2 for practical full-ring gcd and large-integer products.
"""
import ctypes as C
from ctypes.util import find_library
from pathlib import Path
import argparse,sys
from functools import lru_cache
from math import gcd
try:
    from gmpy2 import mpz as Integer,gcd
except ImportError:
    Integer=int
U=C.c_ulong; S=C.c_long; P=C.POINTER(U)
class MPFR(C.Structure):
    _fields_=[('precision',S),('sign',C.c_int),('exponent',S),('limbs',P)]
class HMat(C.Structure):
    _fields_=[('alloc',S),('n',S),('p',(P*2)*2)]
class ZInt(C.Structure):
    _fields_=[('allocation',C.c_int),('size',C.c_int),('limbs',P)]
@lru_cache(None)
def bigops():
    """Optional fast integer operations supplied by the installed GMP runtime."""
    g=C.CDLL(find_library('gmp'))
    z=C.POINTER(ZInt)
    def sig(name,*args):
        f=getattr(g,'__gmpz_'+name);f.argtypes=args;f.restype=None;return f
    init=sig('init',z);clear=sig('clear',z)
    imp=sig('import',z,C.c_size_t,C.c_int,C.c_size_t,C.c_int,C.c_size_t,C.c_void_p)
    mul=sig('mul',z,z,z);gcdop=sig('gcd',z,z,z)
    def op(a,b,f):
        zs=[ZInt() for _ in range(3)]
        for t in zs:init(C.byref(t))
        try:
            for t,n in zip(zs,(a,b)):
                assert n>=0
                v=n.to_bytes((n.bit_length()+7)//8,'little')
                imp(C.byref(t),len(v),-1,1,0,0,v)
            f(C.byref(zs[2]),C.byref(zs[0]),C.byref(zs[1]))
            assert zs[2].size>=0
            return int.from_bytes(C.string_at(zs[2].limbs,8*zs[2].size),'little')
        finally:
            for t in zs:clear(C.byref(t))
    return lambda a,b:op(a,b,mul),lambda a,b:op(a,b,gcdop)
def setup():
    assert sys.byteorder=='little' and C.sizeof(U)==C.sizeof(S)==8
    mp=C.CDLL(find_library('mpfr'));g=C.CDLL(find_library('gmp'))
    def sig(lib,name,rest,*args):
        f=getattr(lib,name);f.argtypes=args;f.restype=rest;return f
    Z=C.POINTER(MPFR);M=C.POINTER(HMat)
    return (sig(mp,'mpfr_init2',None,Z,S),sig(mp,'mpfr_set_ui',C.c_int,Z,U,C.c_int),
        sig(mp,'mpfr_log2',C.c_int,Z,Z,C.c_int),sig(mp,'mpfr_clear',None,Z),
        sig(g,'__gmpn_hgcd_itch',S,S),sig(g,'__gmpn_hgcd_matrix_init',None,M,S,P),
        sig(g,'__gmpn_hgcd',S,P,P,S,M,P))
def bands(start,top,multiplier=3):
    assert 256<=start<top and multiplier in (3,7)
    init,setui,log2,clear,itch,initmat,hgcd=setup()
    B=2*top+1024; x=MPFR();e=1 if multiplier==3 else 2
    init(C.byref(x),B+e)
    try:
        assert setui(C.byref(x),multiplier,3)==0
        assert log2(C.byref(x),C.byref(x),3)<0 and x.exponent==e
        size=(B+e+63)//64
        raw=int.from_bytes(C.string_at(x.limbs,size*8),'little')
        shift=64*size-B-e
        assert raw%(1<<shift)==0
        lower=Integer(raw>>shift)
    finally:clear(C.byref(x))
    j=start
    while j<top:
        u=min(top,j+j//(2 if multiplier==3 else 5));b=2*u+680
        a=lower>>(B-b);d=Integer(1)<<b;n=(a.bit_length()+63)//64
        inputs=[(U*n).from_buffer_copy(v.to_bytes(n*8,'little')) for v in (a,d)]
        buf=(U*(4*n+32))();scr=(U*(itch(n)+32))()
        mm=HMat();initmat(C.byref(mm),n,buf)
        hgcd(*inputs,n,C.byref(mm),scr)
        assert 1<=mm.n<=n
        def val(i,j):
            return Integer(int.from_bytes(C.string_at(mm.p[i][j],8*mm.n),'little'))
        for c in range(2):
            r,q=val(0,c),val(1,c)
            if q<=Integer(1)<<u or q.bit_length()>u+600:continue
            # Directed lower/upper sides using 0 < alpha-a/2^b < 1/2^b.
            if Integer is int:
                mul,coprime=bigops()
                l=mul(q,a)-(r<<b)
            else:
                coprime=gcd;l=q*a-(r<<b)
            h=l+q
            if max(abs(l),abs(h))<<(u+1)>=d or coprime(r,q)!=1:continue
            if multiplier==3:
                ell=((u+q.bit_length()+3)*50+78)//79
                legacy_budget=(43*(ell+1)+99)//100+(3*(ell+1)).bit_length()+4
            else:
                ell=((u+q.bit_length()+4)*100+279)//280
                legacy_budget=ell+(ell+1).bit_length()
            yield j,u,q.bit_length(),ell,j-legacy_budget
            break
        else:raise AssertionError((j,u,'no valid candidate'))
        j=u
def main():
    pa=argparse.ArgumentParser()
    pa.add_argument('--all',action='store_true');pa.add_argument('--seven',action='store_true');pa.add_argument('--seven-extension',action='store_true')
    args=pa.parse_args();root=Path(__file__).resolve().parent
    multiplier=7 if args.seven or args.seven_extension else 3
    table=(root.parent/'sevencycles'/'cf_bands.txt') if args.seven else (root/'long-band-data.txt')
    if args.seven_extension:table=root.parent/'sevencycles'/'cf_extension.txt'
    record=[tuple(map(int,s.split())) for s in table.read_text().splitlines()[1:]]
    if not args.all: record=record[:1]
    start,top=record[0][0],record[-1][1]
    for row,expected in zip(bands(start,top,multiplier),record,strict=True):
        assert row==expected;print(*row,flush=True)
if __name__=='__main__':main()
