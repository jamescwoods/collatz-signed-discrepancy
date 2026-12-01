"""Exact checks for full-period rational lower exponents (no optimization library)."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from pathlib import Path
from math import gcd
from lap8 import cycle, normalize, primitive

theta=F(158496250,10**8)
P=F(5116201,10**6)
h={2:F('1.811278126'), 3:F('2.447753933'), 4:F('2.897193197')}
target=F('1.1338')

def clip(poly,A,B,C):
    """Closed intersection with A*p+B*s<=C, exact even at a point/segment."""
    out=[]
    for v,w in zip(poly,poly[1:]+poly[:1]):
        t=A*v[0]+B*v[1]-C
        u=A*w[0]+B*w[1]-C
        if t<=0: out.append(v)
        if t*u<0:
            out.append(tuple((t*y-u*x)/(t-u) for x,y in zip(v,w)))
    return out

def slabs():
    # exact, inexpensive log_2(3)>theta from an integer recurrence enclosing log(3)/log(2)
    def ln_int(n):
        z=F(n-1,n+1)
        t=F(); a=z
        for j in range(100):
            t+=2*a/(2*j+1); a*=z*z
        return t,t+2*a/((201)*(1-z*z))
    assert ln_int(3)[0]>theta*ln_int(2)[1]
    q=3*theta
    assert q-P/4>target and q-1>target
    rect=[(F(1),F(1)),(P,F(1)),(P,F(4)),(F(1),F(4))]
    for jumps in [(0,2),(2,3),(3,4),(4,5)]:
        lo,hi=jumps
        poly=clip(rect,-1,1,-lo)
        poly=clip(poly,1,-1,hi)
        poly=clip(poly,-1,q-target,0) # single factor s
        for r,hr in h.items():
            if r<=lo:
                # q*(r+s-1)/hr <= p + target*s
                poly=clip(poly,-hr,q-target*hr,-q*(r-1))
            else:
                assert hi<=r
                # q*(p-1)/hr <= p + target*s
                poly=clip(poly,q-hr,-target*hr,q)
        assert not poly
        print(f'p-s in [{lo},{hi}], no feasible violating point')
    sc=2/(h[3]-1) # where s=(3+s-1)/h3
    pc=1+h[4]*sc
    upper_theta=F('1.58496251')
    assert ln_int(3)[1]<upper_theta*ln_int(2)[0]
    gain=max([sc]+[min(r+sc-1,pc-1)/hr for r,hr in h.items()])
    assert 3*upper_theta*gain < pc+F('1.14')*sc
    print('3-way limiting crossover p,s and gamma (display only):',float(pc),float(sc),float(q-pc/sc))

def numerical_controls():
    total=nc=gapchecks=0
    # Independent global and reference-lap curve tests (no floating point).
    for n in range(2,10):
        for w in product((1,2,3),repeat=n):
            if not primitive(w): continue
            ww,height,m,k,g=normalize(w)
            if 3**n >= 2**sum(ww) or max(height)*3>4*m: continue
            b,row=cycle(3,ww)
            Y=[a*(1<<(v//m)) for a,v in zip(row,height)]
            ranks=[v % m for v in height]
            assert len(set(Y))==n
            largest=max(range(n),key=lambda j:(Y[j]**m << ranks[j]))
            anchors=[j for j,i in enumerate(ranks) if i==0]
            dist=lambda j,jj:min((j-jj)%n,(jj-j)%n)
            c=min(anchors,key=lambda j:dist(j,largest))
            assert dist(c,largest)*2<=m
            Q=Y[c] # bX at zero rank
            assert max(row)*2 <= 2*Q+b*m
            for j,y in enumerate(Y):
                rad=dist(j,c)
                lower=y-b*rad; upper=y+b*rad
                assert (upper**m<<ranks[j])>=Q**m
                assert lower<=0 or (lower**m<<ranks[j])<=Q**m
                gapchecks+=1
            nc+=g>1; total+=1
    print('q=3 ordered primitive positive rows / noncoprime / global curve checks:',total,nc,gapchecks)
    # Transfer of centered second moments and injectivity when zeroth term
    # samples either copy, independently of the levels. Exact small masks.
    masks=list(product((0,1),repeat=4))
    # Adjacent centered differences, averaged over both shift orders.
    for f,g in product(masks,repeat=2):
        for e in (range(3),range(1,3)):
            # mask at baseline may use both copies; higher mask is fixed-lap f
            from collections import Counter
            base=Counter(2*z[j]-1 for j in e for z in (f,g))
            dif=Counter(2*sign*(f[j+1]-f[j]) for sign in (-1,1) for j in e)
            E=sum((a+b)**2*na*nb for a,na in base.items() for b,nb in dif.items())
            totalmass=sum(base.values())*sum(dif.values())
            assert F(E,totalmass)==1+F(sum(b*b*t for b,t in dif.items()),sum(dif.values()))
    print('two-fiber binary masks / trimmed cells checked:',len(masks)**2*2)

if __name__=='__main__':
    slabs(); numerical_controls()
