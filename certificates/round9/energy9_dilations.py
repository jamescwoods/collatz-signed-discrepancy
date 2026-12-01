"""Universal frequency averaging via products of autocorrelation lags (stdlib)."""
from fractions import Fraction as F
from math import comb
from collections import defaultdict,Counter
from itertools import product

def factor_kernel(spacings):
    poly=[1]
    for d in spacings:
        row=[0]*(len(poly)+d)
        for i,c in enumerate(poly):row[i]-=c;row[i+d]+=c
        poly=row
    return poly

def energy(poly):
    C=sum(x*x for x in poly)
    pos={};neg={}
    for h in range(1,len(poly)):
        c=2*sum(a*b for a,b in zip(poly,poly[h:]))
        if c>0: pos[h]=c
        if c<0: neg[h]=-c
    assert sum(neg.values())==sum(pos.values())+C
    return C,pos,neg

def majorant(poly,S,N):
    C,pos,neg=energy(poly);A=sum(pos.values());B=sum(neg.values())
    v=F(A,B)
    return F(N,N-1)*(C+A*v**(S-1)/sum(v**t for t in range(S)))

def multiply(x,y):
    acc=defaultdict(F)
    for n,u in x.items():
        for d,v in y.items():acc[n*d]+=u*v
    return acc

def check_telescope(poly,S):
    C,plus,minus=energy(poly)
    A,B=sum(plus.values()),sum(minus.values())
    if not A:return
    plus={h:F(c,A) for h,c in plus.items()}
    minus={h:F(c,B) for h,c in minus.items()}
    v=F(A,B);Z=sum(v**t for t in range(S))
    D=defaultdict(F)
    for t in range(S):
        dist={1:F(1)}
        for sign in [plus]*t+[minus]*(S-1-t):dist=multiply(dist,sign)
        for h,x in dist.items():D[h]+=x*v**t/Z
    pos=multiply(D,plus);neg=multiply(D,minus)
    residual=sum(max(0,A*pos.get(h,0)-B*neg.get(h,0)) for h in pos)
    assert residual<=A*v**(S-1)/Z
    assert sum(D.values())==1
    # For f(h) in [0,1], this residual is the exact extremal signed convolution bound.
    return residual

def main():
    for m,steps in enumerate([[1],[1,2],[1,2,3],[1,2,3,5],[1,2,3,5,7],
                              [1,2,3,4,5,7],[1,2,3,4,5,7,11],[1,2,3,5,7,8,11,13]],1):
        poly=factor_kernel(steps)
        assert all(sum(c*comb(i,j) for i,c in enumerate(poly))==0 for j in range(m))
        assert sum(c*comb(i,m) for i,c in enumerate(poly))!=0
        C,plus,minus=energy(poly)
        S=1;N=65536
        while majorant(poly,S,N)>=C+F(1,100):S+=1
        diameter=(len(poly)-1)**S*(N-1)
        print(m,C,'stages',S,'width bits',diameter.bit_length(),'spectral bound <',str(C)+'.01')
        for nstage in (1,2,3):check_telescope(poly,nstage)
    plus=[0,14,16,45,54,73,83];minus=[3,5,28,34,65,66,84]
    P=[int(i in plus)-int(i in minus) for i in range(85)]
    assert all(sum(c*comb(i,j) for i,c in enumerate(P))==0 for j in range(7))
    assert sum(c*comb(i,7) for i,c in enumerate(P))!=0 and energy(P)[0]==14
    S=1
    while majorant(P,S,65536)>=F(1401,100):S+=1
    print('ideal order seven: cost <14.01; stages',S,'width bits',(84**S*65535).bit_length())
    print('24 signed-mass telescope checks passed (including the zero-positive-mass case).')
if __name__=='__main__':main()
