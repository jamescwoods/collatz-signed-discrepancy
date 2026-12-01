"""Small prefactors for log lcm(1,...,n). Exact interval logs and segmented Eratosthenes."""
from fractions import Fraction as F
from math import isqrt
import numpy as np
N=2**27
B=2**15
S=2**28
DIV=(500,1000,2000,4000,6000,8000)

def logcap(a,b):
    # FP upper bound for 2 atanh((a-b)/(a+b)); error charged at each multiply.
    ceil=lambda x,y:-(-x//y)
    z=ceil((a-b)*S,a+b)
    z2=ceil(z*z,S);v=z;sum_=0
    for j in range(15):
        sum_+=ceil(2*v,2*j+1);v=ceil(v*z2,S)
    return sum_+ceil(2*v*S,31*(S-z2))

def run():
    step=2**18
    assert 2**27==N and N%step==0
    primes=[]
    sieve=bytearray([1])*(isqrt(N)+1);sieve[0:2]=b'\0\0'
    for p in range(2,len(sieve)):
        if sieve[p]:
            primes.append(p)
            if p*p<len(sieve):sieve[p*p::p]=bytes((len(sieve)-1-p*p)//p+1)
    rt=np.array([logcap(B+i,B) for i in range(B+1)],dtype='int64')
    log2=logcap(2,1)
    def logs(x):
        result=np.empty_like(x)
        # Each change of dyadic decade appears monotonically in the sorted input.
        begin=0
        while begin<len(x):
            j=int(x[begin]).bit_length()-1;end=x.searchsorted(2**(j+1))
            ii=(x[begin:end]*B+(1<<j)-1)//(1<<j)-B
            result[begin:end]=j*log2+rt[ii]
            begin=end
        return result
    powers={}
    for p in primes:
        y=p*p
        while y<=N:powers[y]=p;y*=p
    powers_sorted=np.array(sorted(powers),dtype='int64')
    sums=0; maxima={d:0 for d in DIV};at={d:0 for d in DIV}
    for low in range(0,N+1,step):
        high=min(low+step,N+1)
        alive=np.ones(high-low,dtype=bool)
        if low==0:alive[:2]=False
        for p in primes:
            if p*p>=high:break
            at0=max(p*p, -(-low//p)*p)-low
            alive[at0::p]=False
        x=low+np.flatnonzero(alive)
        logjumps=logs(x)
        a,b=powers_sorted.searchsorted((low,high))
        if a<b:
            u=powers_sorted[a:b]
            vals=np.array([int(powers[int(v)]) for v in u]);idx=np.argsort(vals)
            add=np.empty_like(vals);add[idx]=logs(vals[idx])
            x=np.concatenate([x,u]);logjumps=np.concatenate([logjumps,add])
            order=np.argsort(x);x=x[order];logjumps=logjumps[order]
        if not len(x):continue
        assert 0 <= sums < 1<<56 and np.all((logjumps>=0) & (logjumps<=28*S))
        partial=np.cumsum(logjumps)+sums;sums=int(partial[-1])
        assert sums<1<<56
        # after subtracting the unit slope, the auxiliary term S*x/D is rounded DOWN.
        net=partial-x*S
        for d in DIV:
            diff=net-(x*S)//d
            j=int(diff.argmax());z=int(diff[j])
            if z>maxima[d]:maxima[d]=z;at[d]=int(x[j])
    print('finite psi upper intercepts, natural logs, full range',N)
    for d in DIV:
        k=-(-maxima[d]//S)
        assert (F(1,d)-F(193378,10**13))**2*N>F(142620,100000)**2
        print('delta=1/'+str(d),'A',k,'upper-envelope max at',at[d])
    print('These bounds are global by Cor. 2.1 of Broadbent et al. and (3.36) of Rosser-Schoenfeld.')
if __name__=='__main__':run()
