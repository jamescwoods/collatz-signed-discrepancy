"""Regenerate all 558 individual rows and 102 CF bands, with exact integer margins.

Usage: python round9/tables9.py > tables9.out . Run from any directory. The
Round 7 verifier bundled under ../round7 supplies only the Euclidean and
directed-logarithm algorithms. No precomputed .out file is read.
"""
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'round7'))
from cf7 import Approximation, intervals, log_interval, shortest_length

CUTOFF=285820186
TOP=262144
PREC=70
SCALE=1<<PREC

def ceildiv(a,b):
    return -(-a//b)

def log2_floor_ratio(a,b):
    shift=a.bit_length()-b.bit_length()
    if shift>=0:
        return shift-(a<(b<<shift))
    return shift-((a<<-shift)<b)

def hash_approx(p,q):
    """Length of the numerator field distinguishes all encodings."""
    a=p.to_bytes(ceildiv(p.bit_length(),8),'big')
    b=q.to_bytes(ceildiv(q.bit_length(),8),'big')
    return sha256(len(a).to_bytes(4,'big')+a+b).hexdigest()

def tables():
    l3,h3=log_interval(2,96)
    l2,h2=log_interval(3,96)
    lower=(l3*SCALE)//h2
    upper=ceildiv(h3*SCALE,l2)
    assert upper-lower<=2
    assert 2**143<3**100 and 2*(Q(1,3)+Q(1,81))>Q(69,100)
    print(f'# theta in [{lower},{upper}] / 2^{PREC}; odd-start cutoff {CUTOFF}')
    print('# gap_num/2^70 <= k-m*theta; heights rounded up. '
          'margin_millibits_lb floors the rigorous entropy surplus.')
    print('m,k,gap_num,xmin_upper,xmax_upper,ell,max_cells,beta,margin_millibits_lb')
    count=0
    for m in range(1<<14,1<<20):
        k=m*lower//SCALE+1
        assert (k-1)*SCALE<=m*lower<=m*upper<k*SCALE
        if gcd(k,m)>1:continue
        gap=k*SCALE-m*upper
        xmin=ceildiv(100*m*SCALE,207*gap)
        if xmin<=CUTOFF:continue
        count+=1
        num=100*m*SCALE
        den=69*gap
        ell=0
        while 2*3**ell*den<=num:ell+=1
        cells=2*(ell+1)
        assert 16*(ell+1)<m
        assert (cells**400 << (172*(ell+1)+25))<m**400
        margin=log2_floor_ratio(m**1000,cells**1000)-ceildiv(430*16*(ell+1)+1000,16)
        assert margin>0
        print(f'{m},{k},{gap},{xmin},{ceildiv(num,den)},{ell},{cells},43/100,{margin}')
    assert count==558
    print('# Intermediate CF bands. j<=log_2(m)<u; qbits=bit_length(q).')
    print('j,u,qbits,ell,max_cells,beta,margin_millibits_lb,approximant_sha256')
    approx=Approximation(2*TOP+100)
    last=20;cnt=0
    for j,u in list(intervals(14,36,18))+list(intervals(36,TOP,9)):
        p,q=approx.solve(u)
        if j<20:continue
        assert j==last
        assert q>1<<u and gcd(p,q)==1
        ell=shortest_length(q,u); cells=2*(ell+1)
        a,b=(43,100) if j<36 else (7,16)
        assert 16*(ell+1)<1<<j
        assert (cells**(16*b) << (16*a*(ell+1)+b)) < 1<<(16*b*j)
        margin=1000*j+log2_floor_ratio(1,cells**1000)-ceildiv(16000*a*(ell+1)+1000*b,16*b)
        assert margin>0
        print(f'{j},{u},{q.bit_length()},{ell},{cells},{a}/{b},{margin},{hash_approx(p,q)}')
        last=u;cnt+=1
    assert last==TOP and cnt==102
    print(f'# {count} individual slopes, {cnt} continued-fraction bands; all surplus bounds strictly positive.')

if __name__=='__main__':tables()
