"""Third auxiliary profile including cubic and quintic factors. Independent exact extrema and affine bounds."""
import importlib.util
from pathlib import Path
from fractions import Fraction as F
from functools import reduce
spec=importlib.util.spec_from_file_location('_logthree_profile',Path(__file__).resolve().with_name('logthree11.py'))
L=importlib.util.module_from_spec(spec);spec.loader.exec_module(L)
FACTORS=[((1, -49), 49793294), ((1, -25), 49996324), ((1, 0), 49648058), ((113, -1225), 73104), ((61, -3066, 25725), 4682), ((29, -245), 44719), ((201, -7938, 60025), 66782), ((361, -9506, 60025), 54764), ((797, -35770, 300125), 40713), ((17037, -1013467, 15786575, -73530625), 32423), ((8772985, -717127005, 20644436666, -276995326650, 1776279308125, -4413675765625), 2670)]
L.P=[list(reversed(p)) for p,w in FACTORS];L.NUM=[w for p,w in FACTORS];L.W=[F(w,L.DEN) for w in L.NUM]
L.CONT=[[min(L.vp(c,pr)+scale*i for i,c in enumerate(L.as_x(poly))) for poly in L.P] for pr,scale in zip(L.primes,L.scales)]
offset=4*sum(len(p)-1 for p in L.P)
BR=[8419863,9546021,9811031,10051436,10311439,10371017,10563225,10625436,10681932,11016152,11257627,11483523,12426062,15840899,29294372,33699981,38124940,38860854,39033100,39626768]
def ip(poly,l,u):
    # Exact rational interval Horner evaluation.
    lo=hi=poly[-1]
    for a in poly[-2::-1]:
        v=(lo*l,lo*u,hi*l,hi*u);lo=min(v)+a;hi=max(v)+a
    return (0 if lo<=0<=hi else min(abs(lo),abs(hi))),max(abs(lo),abs(hi))
L.bounds=ip
def getprofile():
    p=L.stationary(L.NUM,L.DEN);s=L.sturm(p)
    assert L.variations(s,0)-L.variations(s,49)==len(BR)
    hi=[];lo=[]
    for v in BR:
        l,u=F(v-8000,10**6),F(v+8000,10**6)
        assert L.variations(s,l)-L.variations(s,u)==1,(v,float(l),float(u))
        for t in range(30):
            mid=(l+u)/2
            if L.at(p,l)*L.at(p,mid)<=0:u=mid
            else:l=mid
        h=L.logprofile(l,u)[1];hi.append(h)
        lo.append(L.logprofile(F(v*100-1,10**8),F(v*100+1,10**8))[0])
    print('interior maxima log2, ceil(1e7 · max)', [(a*10**7).__ceil__() for a in hi])
    print('lower profile at 1e-8 around peak, floor(1e7 · min)',[(a*10**7).__floor__() for a in lo])
    # All factor roots simple and in [0,49]; necessary for the Cauchy bound.
    Q=reduce(L.multiply,L.P,[1]);s=L.sturm(Q)
    assert L.variations(s,-1)-L.variations(s,50)==len(Q)-1
    assert Q[0]==0 and L.at(Q,49)==0
    # Count every zero of every numerator factor on [0,49] via a single rational Sturm chain.
    assert L.variations(s,0)-L.variations(s,49)==len(Q)-2
    assert L.R**2<70*28
    for n in (1,3,5):
        ps=L.sturm(L.stationary(L.powerlist(n),n+1))
        assert L.variations(ps,0)-L.variations(ps,49)==len(BR)
    errhi=L.dot_log([F(2)]*len(L.P),[max(1,L.bounds(p,F(0),F(49))[1]) for p in L.P])[1]
    t=max(range(10),key=lambda i:lo[i]);v=BR[t];a,b=F(v*100-1,10**8),F(v*100+1,10**8)
    assert b<25
    errlo=L.dot_log([F(2)]*len(L.P),[min(1,L.bounds(p,a,b)[0]) for p in L.P])[0]
    zlo=max(0,(-errlo).__ceil__())
    bits=zlo+((14*1225/(b-a)).__ceil__()).bit_length()
    print('U upper/u lower/peak bracket/round-high/integral-lower bits:',float(max(hi)),float(lo[t]),v,errhi.__ceil__(),bits)
    return max(hi),lo[t],errhi.__ceil__(),bits

def form(delta,A,mu=None,params=None):
    if params is None:params=L.parameters()+getprofile()
    c,b,be,U,u,E,F0=params
    lim=(1+delta)*L.LOG2E
    a0=A+offset*(1+delta)
    C=7+a0*(L.LOG2E if a0>=0 else 1/L.ULOG2)
    h=-U-c-lim;j=b+c+lim;s=b-u
    mu0=max(j/h,s/h-1)
    K=max(1+C+be+j*(1+C+E)/h+j,
          3+F0+be+s*(1+C+E)/h+s).__ceil__()
    if mu is not None:assert mu0<mu,(float(mu0),float(mu))
    return K,h,j,s,mu0

def main():
    params=L.parameters()+getprofile()
    rows=[(500,63),(1000,114),(2000,229),(4000,396),(6000,683),(8000,827)]
    for dd,A in rows:
        K,h,j,s,mu=form(F(1,dd),F(A),params=params)
        print('finite psi row: d,A,K,mu in billionths:',dd,A,K,(mu*10**9).__ceil__())
    for d in (1000,5000,20000,100000,1000000):
        delta=F(1,d);A=F('1.42620')**2/(4*(delta-F('0.0000000193378')))
        K,h,j,s,mu=form(delta,A,params=params)
        print('standalone psi row: d,K,mu in billionths:',d,K,(mu*10**9).__ceil__())
    L.endpoint_audit()
if __name__=='__main__':main()
