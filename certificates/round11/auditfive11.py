"""Independent brute checks of the arithmetic cutoffs and 5-adic residues."""
from fractions import Fraction
from math import gcd
from itertools import product
import fivecycle11 as core

def rows():
    tested=0;total=0
    cs=list(core.forsmallbands())
    power5=5
    for j in range(1,16):
        lo=1<<j;hi=lo*2; snap=set(core.finite_candidates(j,cs)); counted=set()
        for m in range(lo,hi):
            power5*=5
            k0=power5.bit_length()
            assert m*core.UTH<k0*core.SCALE and m*core.LTH>(k0-1)*core.SCALE
            # If the rounded x_max bound can reach m, gap<= (400/345)*m/(m-1),
            # hence at most the three consecutive integers starting at ceil(m theta).
            assert Fraction(400*m,345*(m-1))<3
            for k in range(k0,min(3*m,k0+3)):
                if gcd(m,k)!=1:continue
                gap=k*core.SCALE-m*core.UTH
                cap=-(-400*m*core.SCALE//(345*gap))
                ell=core.length5(cap)
                assert 5**(ell-1)<=cap<5**ell
                tested+=1
                if cap<m or (ell+1)*(1<<ell)<m:continue
                counted.add((m,k,cap))
        assert counted==snap,(counted-snap,snap-counted)
        total+=len(snap)
    print('phase determinant vs independent direct m enumeration to 65535:',tested,'positive coprime rows tested;',total,'surviving rows matched')

def residues():
    # Compose the MOD 5^ell maps by division at every step, with fresh levels
    # that eliminate all memory of the unknown initial point.
    cs=list(core.forsmallbands()); rows=total=0
    for j in range(1,128):
        for m,k,cap in core.finite_candidates(j,cs):
            if core.factor_cells(m,k,cap):continue
            ell=core.length5(cap)
            cur={0}; modulus=1
            for t in range(ell,0,-1):
                rank=(t*k)%m; nxt=((t-1)*k)%m; d=(k+nxt-rank)//m
                modulus*=5
                inverse=pow(2,-d,modulus)
                cur={(5*v+mark)*inverse % modulus for v in cur for mark in (range(1,2) if rank==0 else range(1,3))}
            odd={v for v in cur if v&1 and v<=cap}
            assert odd==set(core.legal_zeros(m,k,cap))
            total+=len(odd);rows+=1
    print('all hard rows: independent rolling prime powers;',rows,'rows',total,'odd root candidates')

def phases():
    tested=0
    for m in range(2,33):
        for k in range(2*m+1,3*m):
            if gcd(k,m)!=1:continue
            for ell in range(1,10):
                cuts={0,m}
                # Build all past base words directly as functions of endpoint.
                words=[]
                for i in range(m):
                    dst=i;w=[]
                    for h in range(ell):
                        src=(dst+k)%m
                        w.append((k+dst-src)//m)
                        dst=src
                    words.append(w[::-1])
                cuts|={(-t*k)%m for t in range(ell+1)}
                for i in range(m):
                    if words[i]!=words[i-1]:assert i in cuts
                tested+=1
    print('distinct past-clock phase partition tests pass',tested)

if __name__=='__main__':
    rows();residues();phases()
