"""Entropy certificates for a signed sum of independent symmetric bounded marks."""
from fractions import Fraction as F
from itertools import combinations,product
from math import prod
from pathlib import Path
import sys

def vertices(radius,variance):
    """Vertices of the law of |Z| on 0..radius with E Z^2 <= variance."""
    out=[]
    for j in range(radius+1):
        if j*j<=variance:
            x=[F(0)]*(radius+1);x[j]=1;out.append(x)
        for k in range(j+1,radius+1):
            if j*j<variance<k*k:
                a=(F(k*k)-variance)/(k*k-j*j)
                x=[F(0)]*(radius+1);x[j],x[k]=a,1-a;out.append(x)
    for row in out:
        yield [F(row[abs(j)],2 if j else 1) for j in range(-radius,radius+1)]

def convolve(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,p in enumerate(a):
        for j,q in enumerate(b):c[i+j]+=p*q
    return c

def profiles(r):
    laws=[[F(1,2),F(1,2)]]
    for n in [2,4,6,12][:r-1]:
        laws=[convolve(x,y) for x in laws for y in vertices(n//2,F(n,4))]
    return laws

def search():
    import numpy as np
    from scipy.optimize import minimize
    for r in (3,4,5):
        A=np.array(profiles(r),dtype=float)
        def objective(x):
            z=np.maximum(x@A,1e-25)
            return np.log(z)@z
        def jac(x):
            return A@(np.log(np.maximum(x@A,1e-25))+1)
        # Optimize dual code lengths directly. Equal-center symmetry halves variables.
        A=A[:,:len(A[0])//2]*2
        def loss(x):
            return x[-1]
        def probs(x):
            t=np.exp(-x[:-1]);return np.sum(t)
        def cb(x):return np.concatenate((x[-1]-A@x[:-1],[1-probs(x)]))
        def jc(x):
            return np.vstack((np.column_stack((-A,np.ones(len(A)))),np.append(np.exp(-x[:-1]),0)))
        ini=np.append(np.full(len(A[0]),np.log(len(A[0]))),np.log(len(A[0]))+.01)
        res=minimize(loss,ini,constraints=[dict(type='ineq',fun=cb,jac=jc)],method='SLSQP',options=dict(maxiter=10000,ftol=1e-14))
        q=np.exp(-res.x[:-1]);q=q/q.sum()
        ints=np.maximum(1,np.round(q*10**13).astype(int))
        print(r,repr(ints.tolist()), 'cert near',(max(A@(-np.log2(ints/sum(ints))))+1))
if __name__=='__main__' and '--search' in sys.argv:search()
# Trial distributions for |W-1/2|, in decreasing order of distance from zero.
# Constants selected numerically, certified without an optimizer below.
trial={
3:[193530828163,1056469173129,3169407523161,5580592475547],
4:[6704629966,42448571562,196942745317,674008694130,1692589501970,3131225884291,4256079972764],
5:[11894395,81130990,471561869,2335656876,9857978616,35455544634,108665058281,283799832108,631603920734,1197823865910,1935764725805,2665794355366,3128334474417]}
caps={3:F('2.447732673'),4:F('2.897193131'),5:F('3.369023441')}
def log2_upper(x,precision=48):
    # Exact binary logarithm enclosure using repeated interval squaring, dyadic
    # floors, and upper ceil after each square. Avoid expensive high powers.
    assert x>=1
    e=x.numerator.bit_length()-x.denominator.bit_length()
    if x<F(2)**e:e-=1
    x/=F(2)**e
    B=1<<128
    hi=(x.numerator*B+x.denominator-1)//x.denominator
    bits=0
    for i in range(precision):
        hi=(hi*hi+B-1)//B
        bits*=2
        if hi>=2*B:
            hi=(hi+1)//2;bits+=1
    return e+F(bits+1,1<<precision)

def certify():
    for r,x in trial.items():
        costs=[log2_upper(F(2*sum(x),n)) for n in x]
        all_costs=costs+costs[::-1]
        vertex=profiles(r)
        worst=max(sum(c*p for c,p in zip(all_costs,marginal)) for marginal in vertex)
        assert worst<caps[r]
        print('levels',r,'vertex products',len(vertex),'entropy <',caps[r])
    theta=F(158496250071,100000000000)
    assert theta<log2_upper(F(3))-F(2,1<<48) # additionally certify lower independently below
    # Use positive atanh-series at exact rational endpoints for lower bound.
    def lns(z):
        n=32
        tail=2*z**(2*n+1)/((2*n+1)*(1-z*z))
        lo=sum(2*z**(2*i+1)/(2*i+1) for i in range(n))
        return lo,lo+tail
    assert theta<lns(F(1,2))[0]/lns(F(1,3))[1]
    h=[0,F(1),F('1.811278126'),caps[3],caps[4]]
    beta=F('0.42685647');den=F('1.27683487')
    for j in range(1,4):
        p=1+j*h[j+1]/h[j]
        assert j+1<=p<=j+2
        assert j*theta/(p*h[j])>beta and 3*j*theta/h[j]-p>den
    assert 4*theta/(F('5.116201')*h[4])>beta and 12*theta/h[4]-F('5.116201')>den
    assert 3*theta/h[4]>den
    print('single-time fallback exponent bounds (beta, denominator):',beta,den)
if __name__=='__main__' and '--search' not in sys.argv:certify()
