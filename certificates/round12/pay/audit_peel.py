"""Independent finite tests of dilation measures and multi-time grouping."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import factorial
from peel12 import DATA
def mult(*ds):
    r={1:1}
    for d in ds:
        z=Counter()
        for i,x in r.items():
            for j,y in d.items():
                z[i*j]+=x*y
        r=z
    return r
def linear(f):
    words=Counter()
    for mask in product([0,1],repeat=len(f)):
        words[sum(n*i for n,i in zip(f,mask))]+=(-1)**sum(mask)
    return {i:w for i,w in words.items() if w}
def dilation():
    small=0
    for order,f in enumerate(DATA):
        p=linear(f)
        assert all(sum(w*i**k for i,w in p.items())==0 for k in range(order))
        assert sum(w*i**order for i,w in p.items())==(-1)**order*factorial(order)*__import__('math').prod(f)
        if not order or order>6:continue
        auto=Counter()
        for a,x in p.items():
            for b,y in p.items():
                if b>a:auto[b-a]+=x*y
        pos={k:v for k,v in auto.items() if v>0}
        neg={k:-v for k,v in auto.items() if v<0}
        for t in (1,2,3):
            mass=Counter()
            for j in range(t+1):mass.update(mult(*([pos]*j+[neg]*(t-j))))
            lhs=Counter(mult(pos,mass));lhs.subtract(mult(neg,mass))
            rhs=Counter(mult(*([pos]*(t+1))));rhs.subtract(mult(*([neg]*(t+1))))
            assert lhs==rhs
            # For q=2,3,4,6 use twice the real part of exp(2 pi i k/q).
            for mask in ((2,-2),(2,-1,-1),(2,0,-2,0),(2,1,-1,-2,-1,1)):
                q=len(mask);D=4;val=0
                for v,w in mass.items():
                    for a,b in product(range(D),repeat=2):
                        if a==b:continue
                        by=Counter()
                        for i,c in p.items():by[(i*v*(a-b))%q]+=c
                        val+=w*sum(c*d*mask[(i-j)%q] for i,c in by.items() for j,d in by.items())
                T=sum(mass.values());u=sum(pos.values());v=sum(neg.values())
                assert F(val,2*T*D*(D-1)) <= (sum(x*x for x in p.values())+F(2*u**(t+1),T))*F(D,D-1)
                small+=1
    print('all 15 stencil moment identities, exact telescoping & independent root-of-unity energy cases',small)
def groups():
    n=0
    for q,m,k,b in [(5,25,58,13),(3,17,27,8)]:
        for r in range(m):
            i=r;d=[];marks=[]
            for j in range(9):
                ip=(i-k)%m;d.append((k+ip-i)//m)
                marks.append((i<b)*(int((i*i+2*r+3)%7)-3));i=ip
            for u in range(9):
                for t in range(u,9):
                    s=sum(q**(t-v)*2**sum(d[u:v])*marks[v] for v in range(u,t+1))
                    y=marks[t];bound=int(marks[t]!=0)
                    for v in reversed(range(u,t)):
                        y=2**d[v]*y+q**(t-v)*marks[v]
                        bound=2**d[v]*bound+q**(t-v)*(marks[v]!=0)
                    assert y==s and abs(s)<=3*bound
                    n+=1
    print('exact time-symbol numerator & coefficient checks',n)
if __name__=='__main__':dilation();groups()
