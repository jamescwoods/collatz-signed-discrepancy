"""Fractional-weight four-number linear-form certificate, with eight interval sign choices."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from itertools import product
from math import gcd,lcm,prod
import logfive11 as old
from entropy9 import log2_bounds
P=old.POL+[[4860,-242,3],[-140,3]]
W=[F(z,10**8) for z in (43158103,58022453,37892653,33879177,2035028,1976320,3994,69570)]
R=F(262,5)
ends=old.ENDS
B=sum(len(p)-1 for p in P)
ceil=lambda x:-(-x//1)

def dp(w,a):
 d=prodpoly(P)
 v=[-a*c for c in d]
 for i,(p,m) in enumerate(zip(P,w)):
  h=prodpoly([old.deriv(p)]+P[:i]+P[i+1:])
  v=old.add(v,[0]+[m*c for c in h])
 return v

def prodpoly(ps):
 z=[1]
 for p in ps:z=old.mul(z,p)
 return z

def profile():
 assert sum((len(z)-1)*w for z,w in zip(P,W))<2
 for p,e in ((2,4),(3,2),(5,1)):
  assert sum(min(old.v(g,p)+e*i for i,g in enumerate(z))*w for z,w in zip(P,W))>=e
 f=dp(W,1);ss=old.sturm(f)
 def diff(l,r):return old.var(ss,l)-old.var(ss,r)
 def rec(l,r):
  n=diff(l,r)
  if n==0:return []
  if n==1 and r-l<F(1,10**12):return [(l,r)]
  m=(l+r)/2
  if old.evalp(f,m)==0:m=(l+2*r)/3
  assert old.evalp(f,m)
  return rec(l,m)+rec(m,r)
 boxes=rec(F(36),F(48))
 assert len(boxes)==B-1==diff(36,48)
 heights=[]
 vertices=[F(-p[1],2*p[2]) for p in P if len(p)==3]
 for p in P:
  if len(p)==3:
   vx=F(-p[1],2*p[2]);assert 36<vx<48 and old.evalp(p,vx)<0 and old.evalp(p,36)>0 and old.evalp(p,48)>0
  else:assert 36<=F(-p[0],p[1])<=48
 for l,r in boxes:
  assert not any(l<=u<=r for u in vertices)
  heights.append(sum(w*log2_bounds(max(abs(old.evalp(p,l)),abs(old.evalp(p,r))))[1] for p,w in zip(P,W))-log2_bounds(l)[0])
 print(str(B-1)+' profile maxima, upper heights in billionth bits',[ceil(h*10**9) for h in heights])
 xQ=sum(w*log2_bounds(abs(old.evalp(p,-R)))[1] for p,w in zip(P,W))-log2_bounds(R)[0]
 F0=prod(max(1,*[abs(old.evalp(p,x)) for x in [F(36),F(48)]+vertices])**2 for p in P)
 Q0=prod(max(1,abs(old.evalp(p,-R)))**2 for p in P)
 ln2lo=F('0.6931471805599453')
 U=log2_bounds(F(34*12*F0,36))[1];V=log2_bounds(Q0)[1]
 results={}
 for d,targ in [(8000,F('14.562')),(100000,F('14.557')),(1000000,F('14.556')),(None,F('22'))]:
  if d is None:steprate=F('1.1056');A=0
  else:
   steprate=1+F(1,d)
   A=827 if d==8000 else F('1.42620')**2/(4*(F(1,d)-F('0.0000000193378')))
  ellrate=steprate/ln2lo
  constant=(2*B*steprate+A)/ln2lo
  h=-max(heights)-ellrate;j=xQ+ellrate
  mu=j/h
  pref=ceil(2+constant+V+j+mu*(2+constant+U))
  assert mu<targ
  results[d]=(pref,mu)
  print("denominator",d,"loss",pref,"exponent upper in 1e-8",ceil(mu*10**8))
 return results

def actual(n,signs,sg):
 w=[int(ceil(n*c)) for c in W]
 s=[int(v<0) for v in signs]
 target=[None,s[0]^s[1],s[1]^s[2],s[2]]+[0]*(len(P)-4)
 for i in range(1,len(P)):w[i]+=(target[i]-w[i])%2
 deg=sum((len(p)-1)*v for p,v in zip(P,w))
 w[0]+=((1 if sg>0 else 0)-(deg-n))%2
 return w

def small():
 for n in [1,3,5]:
  for signs in product((-1,1),repeat=3):
   for sg in (-1,1):
    w=actual(n,signs,sg)
    ss=old.sturm(dp(w,n+1));assert old.var(ss,36)-old.var(ss,48)==B-1
    poly=prodpoly([p for z,p in zip(w,P) for _ in range(z)])
    L=lcm(*range(1,n+2*B+1));Q=L*poly[n]
    assert (Q>0)!=(sg>0)
    pts=[sum(F(c,i-n)*F(y)**(i-n) for i,c in enumerate(poly) if i!=n) for y in ends]
    Js=[L*(b-a) for a,b in zip(pts,pts[1:])]
    assert all(z.denominator==1 for z in Js)
    if n==1:
     with localcontext() as ctx:
      ctx.prec=200
      truth=[(D(Q)*(D(y)/D(x)).ln()+D(z.numerator))/D(L) for x,y,z in zip(ends,ends[1:],Js)]
     with localcontext() as ctx:
      ctx.prec=76
      nodes=old.gauss_nodes(32)
      for lo,hi,ex,ts in zip(ends,ends[1:],truth,signs):
       assert (ex>0)==(ts>0)
       val=D(0);panels=2;h=D(hi-lo)/(2*panels)
       for j in range(panels):
        mid=D(lo)+(2*j+1)*h
        for r,v in nodes:
         x=mid+h*r
         val+=v*prod(old.evalp(p,x)**u for p,u in zip(P,w))/x**(n+1)
       assert abs(val*h/ex-1)<D('1e-50')
  print('n',n,'all 16 signature/residue choices passed exact Fraction and Sturm tests'+('; 48 quadratures relative error <1e-50' if n==1 else ''))
if __name__=='__main__':profile();small()
