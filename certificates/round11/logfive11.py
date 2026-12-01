"""Independent rational/integer certificate for the homogeneous ln(2), ln(5) form."""
from fractions import Fraction as Q
from math import gcd, lcm, cos, pi
from decimal import Decimal as D, localcontext
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'round9'))
from entropy9 import log2_bounds
POL=[[-36,1],[-40,1],[-45,1],[-48,1],[-75,2],[1740,-84,1]]
ENDS=[36,40,45,48]
# Pole order, multiplicities, Chebyshev envelope divisor and intercept.
CASES=[(100,[43,58,38,34,2,2],1000,114),(1000,[431,580,379,339,20,21],4000,396)]

def mul(p,q):
 z=[0]*(len(p)+len(q)-1)
 for i,a in enumerate(p):
  for j,b in enumerate(q):z[i+j]+=a*b
 return z

def add(p,q):
 r=[0]*max(len(p),len(q))
 for i,v in enumerate(p):r[i]+=v
 for i,v in enumerate(q):r[i]+=v
 while len(r)>1 and r[-1]==0:r.pop()
 return r

def deriv(p):return [i*p[i] for i in range(1,len(p))]
def evalp(p,x):
 z=0
 for a in reversed(p):z=z*x+a
 return z

def sturm(p):
 chain=[p,deriv(p)]
 while len(chain[-1])>1:
  z=list(map(Q,chain[-2])); d=chain[-1]
  while len(z)>=len(d):
   c=z[-1]/d[-1]
   for i in range(1,len(d)+1):z[-i]-=c*d[-i]
   while z and z[-1]==0:z.pop()
  if not z:break
  den=lcm(*(v.denominator for v in z))
  pp=[-int(v*den) for v in z];gg=gcd(*pp);chain.append([t//gg for t in pp])
 return chain

def var(chain,x):
 vals=[evalp(p,x) for p in chain]
 vals=[v>0 for v in vals if v]
 return sum(x!=y for x,y in zip(vals,vals[1:]))

def Dpoly(ws,pole):
 den=[1]
 for p in POL:den=mul(den,p)
 out=[-pole*c for c in den]
 for i,(p,w) in enumerate(zip(POL,ws)):
  d=deriv(p)
  for j,p1 in enumerate(POL):
   if i!=j:d=mul(d,p1)
  out=add(out,[0]+[w*c for c in d])
 return out

def v(n,p):
 if n==0:return 10**9
 j=0
 while n%p==0:j+=1;n//=p
 return j

def check(a,w,t,A):
 assert sum(len(z[1:])*i for z,i in zip(POL,w))+8 <=2*a
 for p,e in [(2,4),(3,2),(5,1)]:
  assert sum(min(v(g,p)+e*i for i,g in enumerate(z))*r for z,r in zip(POL,w))>=e*a
 # Strictly increasing new chamber selection away from all zeroes.
 # Irreducible auxiliary has roots near 37.10 and 46.90.
 dividers=[Q(36),Q(37101,1000),Q(75,2),Q(40),Q(45),Q(46899,1000),Q(48)]
 # Actual quadratics do not have rational roots. These dividers separate the six peaks.
 dp=Dpoly(w,a); ss=sturm(dp)
 assert var(ss,36)-var(ss,48)==6
 us=[]
 for l,r in zip(dividers,dividers[1:]):
  assert var(ss,l)-var(ss,r)==1
  for _ in range(46):
   mid=(l+r)/2
   if var(ss,l)>var(ss,mid):r=mid
   else:l=mid
  # All six factors are monotone on this tiny isolate (only the quadratic has a critical point).
  assert not l<=42<=r
  z=sum(k*log2_bounds(max(abs(evalp(p,l)),abs(evalp(p,r))))[1] for p,k in zip(POL,w))
  us.append(z-a*log2_bounds(l)[0])
 print('pole',a,'stationary maxima upper log2×100 (up)',[int(-(-z*100//1)) for z in us])
 maxG=max(us)
 T=Q(262,5)
 Cauchy=sum(k*log2_bounds(abs(evalp(p,-T)))[1] for p,k in zip(POL,w))-a*log2_bounds(T)[0]
 # Extra fixed factors: force the 2nd/3rd chamber sign and orient the residue.
 # Interior or right factors of odd multiplicity get one additional copy to make them even.
 # 36 is free on the interior; the sign switch required at 45 is built in.
 # Universal maxima on x in [36,48] and at -T.
 extras=[1,1,1,1,1,1]
 F0=1;Q0=1
 for p in POL:
  # the curvature of the quadratic is treated at 42 as well.
  F0*=max(1,*[abs(evalp(p,x)) for x in [36,42,48]])
  Q0*=max(1,abs(evalp(p,-T)))
 # extra factors occur at most once each, including 45 by choosing its parity directly.
 loge=log2_bounds(Q(2*F0*12,36))[1]
 logq=log2_bounds(Q(Q0))[1]
 ln2lo=Q(6931471805599453,10**16)
 assert Q(2)*sum(Q(1,3)**(2*k+1)/(2*k+1) for k in range(20))>ln2lo
 L=Q(a*(t+1),t)/ln2lo
 h=Q((-(L+maxG)*10**4)//1,10**4); j=Q(-(-(L+Cauchy)*10**4//1),10**4)
 const=Q(A)/ln2lo
 # Take least n >=1 with hn >= log2(m)+E0.
 E0=const+loge+2
 pref=Q(2)+const+logq+j+(j/h)*E0
 mu=Q(-(-(j/h)*10000//1),10000)
 print('h, j (directed)',h,j,'mu upper',mu,'prefactor bits',int(-(-pref//1)))
 bound={100:(Q('14.6984'),3728),1000:(Q('14.5902'),16791)}[a]
 if t in (1000,4000):assert mu<=bound[0] and pref<bound[1]
 return mu,int(-(-pref//1))

def actual(ws,a,n,sign):
 w=[u*n for u in ws]
 # Choose parity 40 even,45 odd,48 even, 2x−75 and quadratic even.
 for i,target in enumerate((None,0,1,0,0,0)):
  if target is not None:w[i]+=(target-w[i])%2
 deg=sum((len(q)-1)*v for q,v in zip(POL,w))
 desired=1 if sign>0 else 0
 w[0]+=(desired-(deg-a*n))%2
 return w

def coefficients(w):
 # logarithmic derivative V P'=U P, V product of the distinct base factors.
 # This recurrence constructs coefficients one at a time in integers.
 V=[1]
 for p in POL:V=mul(V,p)
 U=[0]
 for i,(p,k) in enumerate(zip(POL,w)):
  term=deriv(p)
  for j,p2 in enumerate(POL):
   if i!=j:term=mul(term,p2)
  U=add(U,[k*x for x in term])
 size=sum((len(p)-1)*k for p,k in zip(POL,w))
 constant=1
 for p,k in zip(POL,w):constant*=p[0]**k
 arr=[constant]
 for j in range(size):
  u=sum(U[t]*arr[j-t] for t in range(min(len(U),j+1)))
  u-=sum(V[t]*(j+1-t)*arr[j+1-t] for t in range(1,min(len(V),j+2)))
  c,rem=divmod(u,V[0]*(j+1));assert rem==0;arr.append(c)
 return arr

def exact_primitive(a,w,n,sg):
 zz=actual(w,a,n,sg); pol=coefficients(zz);z=a*n
 L=lcm(*range(1,z+1));A=L*pol[z];assert (A>0)!=(sg>0)
 P=[]
 for y in ENDS:
  val=0
  for i,c in enumerate(pol):
   if i==z:continue
   if i<z:
    div,rem=divmod(c,pow(y,z-i));assert rem==0
    val-=div*(L//(z-i))
   else:val+=c*(L//(i-z))*pow(y,i-z)
  P.append(val)
 Js=[t-s for s,t in zip(P,P[1:])]
 # Independently check using genuine Fraction arithmetic on the primitive terms.
 # Perform explicit division after using the proven termwise cancellation.
 for y,iy in zip(ENDS,P):
  val=sum(Q(c*y**(i-z),i-z) if i>z else Q(c//y**(z-i),i-z)
          for i,c in enumerate(pol) if i!=z)
  assert val*L==iy
 return A,Js,L

def gauss_nodes(count):
 # The float seeds here are used only for independent numerical quadrature.
 nodes=[]
 for k in range(1,count+1):
  x=D(cos(pi*(k-.25)/(count+.5)))
  def evaluate(t):
   prev,cur=D(1),t
   for j in range(2,count+1):
    prev,cur=cur,((2*j-1)*t*cur-(j-1)*prev)/j
   return cur,count*(prev-t*cur)/(1-t*t)
  for _ in range(8):
   v0,d0=evaluate(x);x-=v0/d0
  v0,d0=evaluate(x);assert abs(v0)<D('1e-65')
  nodes.append((x,2/((1-x*x)*d0*d0)))
 assert len({int(v*10**15) for v,w in nodes})==count
 return nodes

def quadrature(a,ws,sg,A,J,L):
 # The exact finite sum suffers >2800 decimal digits of cancellation at a=1000.
 with localcontext() as ctx:
  ctx.prec=3600
  truth=[(D(A)*(D(y)/D(x)).ln()+D(q))/D(L) for x,y,q in zip(ENDS,ENDS[1:],J)]
 with localcontext() as ctx:
  ctx.prec=76
  zs=actual(ws,a,1,sg)
  nodes=gauss_nodes(32)
  errors=[]
  for lo,hi,ex in zip(ENDS,ENDS[1:],truth):
   val=D(0);panels=32;h=D(hi-lo)/(2*panels)
   for j in range(panels):
    mid=D(lo)+(2*j+1)*h
    for loc,weight in nodes:
     x=mid+h*loc
     fun=D(1)
     for p,z in zip(POL,zs):fun*=evalp(p,x)**z
     val+=weight*fun/x**(a+1)
   errors.append(abs(val*h/ex-1))
  assert max(errors)<D('1e-32')
  return [e.adjusted() for e in errors]

def small():
 for a,w,_,_ in CASES:
  for n in (1,3,5):
   for sg in (-1,1):
    z=actual(w,a,n,sg)
    for pole in (a*n,a*n+1):
     c=sturm(Dpoly(z,pole))
     assert var(c,36)-var(c,48)==6
    A,J,L=exact_primitive(a,w,n,sg)
    assert 0 not in J
    if n==1: print("pole",a,"orientation",sg,"n=1 quadrature relative-error decades",quadrature(a,w,sg,A,J,L))
   print('pole',a,'n',n,'both orientation primitive triples certified, coefficient bits',abs(A).bit_length())

def elementary_psi():
 # L=floor-factorial, F(x)=log(x! (x/30)! / ((x/2)! (x/3)! (x/5)!)).
 vals=[j-j//2-j//3-j//5+j//30 for j in range(30)]
 assert all(v in (0,1) for v in vals) and all(vals[j]==1 for j in range(1,6))
 ln2lo=Q('0.6931471805599453'); ln2hi=Q('0.6931471805599454')
 alog2=Q(1,2)+log2_bounds(Q(3))[1]/3+log2_bounds(Q(5))[1]/5-log2_bounds(Q(30))[0]/30
 assert Q(6,5)*alog2*ln2hi<Q('1.10557')
 assert 27*ln2hi<19 and Q(5*21*20,1<<27)<Q('0.00003')
 # The *finite* part of psi11.run gives psi <=1.001x+114 through 2^27.
 assert Q('1.001')*1200+114<Q('1.1056')*1200
 L=1
 for k in range(1,1200):
  L=lcm(L,k)
  assert log2_bounds(Q(L))[1]*ln2hi<Q('1.1056')*k
 print("30-cell elementary Chebyshev comparison; psi(x)<=1.1056x (finite sieve) or 1.1056x+2200 without a sieve.")
 a,w,t,A=CASES[0]
 mu,pref=check(a,w,Q(625,66),0)
 assert mu<=Q('21.3111') and pref<=1319
 a,w,t,A=CASES[1]
 mu,pref=check(a,w,Q(625,66),0)
 assert mu<=Q('21.1488') and pref<=8192

def large_prefactor():
 # The intermediate ranges use the independent CF slab assertions checked
 # by fivecycle11.cf_check() in the unified verifier. This routine checks
 # the finite lower part and the two deductions from those assertions.
 from fivecycle11 import J,LTH,UTH,SCALE
 for m in range(1,1<<18):
  k,r=divmod(m*LTH,SCALE)
  gap=min(r,(k+1)*SCALE-m*UTH)
  assert 345*gap*m**4>100*SCALE
 assert Q(20,3)*Q('2.322')-1<Q('14.655')
 assert (Q('14.655')-Q('14.5902'))*J>16791
 print("CF corollary with fivecycle11.cf_check: all-m |Lambda| > (1/5) m^-14.655")
 
if __name__=='__main__':
 for a,w,t,A in CASES:check(a,w,t,A)
 small()
 large_prefactor()
 elementary_psi()
