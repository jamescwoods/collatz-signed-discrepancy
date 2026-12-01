"""Directed Chebyshev-sum bound for the full lcm in the symmetric integral."""
from fractions import Fraction as Q
from math import isqrt
from array import array

def logbounds(x):
    z=(x-1)/(x+1); u=z; s=0; terms=70
    for n in range(terms):
        s+=2*u/(2*n+1);u*=z*z
    return s, s+2*u/((2*terms+1)*(1-z*z))

LOW=128000
HIGH=1<<20
def main():
    c=Q(1483,200)   # c=7.415; ensure psi(2n) < n log(c)
    cap=Q(10017,10000)
    a,b=logbounds(Q(2)); ln2_hi=Q(693148,1000000); assert b<ln2_hi
    assert logbounds(c)[0]>2*cap
    assert 1+Q(193378,10**13)+Q(142620,10**5*1024)<cap
    div=512
    prime=bytearray(b'\x01')*(HIGH+1)
    prime[:2]=b'\x00\x00'
    for p in range(2,isqrt(HIGH)+1):
        if prime[p]: prime[p*p::p]=b'\x00'*((HIGH-p*p)//p+1)
    # Amount to add to 512 log_2 lcm(1,...,x) at each prime power.
    jump=array('H',[0])*(HIGH+1)
    for p in range(2,HIGH+1):
        if not prime[p]:continue
        w=(p**div).bit_length()
        q=p
        while q<=HIGH: jump[q]=w;q*=p
    best_num=0;best_den=1;num=0
    for x,w in enumerate(jump):
        num+=w
        if x>=LOW and num*best_den>best_num*x:best_num,best_den=num,x
    upper=Q(best_num,div*best_den)*ln2_hi
    assert upper<cap
    print('psi(x)/x rigorous ceiling on',LOW,'<= x <=',HIGH,':',upper,
          'maximum of the majorant at',best_den)
    print('psi bound for x >=',HIGH,':',1+Q(193378,10**13)+Q(142620,10**5*1024))
    print('lcm(1,...,2n)< (1483/200)^n for 2n>=128000')
if __name__=='__main__':main()
