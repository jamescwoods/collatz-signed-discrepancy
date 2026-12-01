"""Exact finite power slabs. Python standard library; default largest endpoint M=2^262144."""
import argparse
from math import gcd


def log_interval(c, bits):
    """Integers lo,hi with lo/2^bits <= log((c+1)/(c-1)) <= hi/2^bits."""
    n = (bits + 1) // 2 + 4
    cc = c*c

    def split(a, b):
        # Sum cc^(b-1-i)/(2i+1), i=a,...,b-1, as a common-denominator fraction.
        if b == a + 1:
            return 1, 2*a+1
        m = (a+b)//2
        p, q = split(a, m)
        v, w = split(m, b)
        g = gcd(q, w)
        u, z = q//g, w//g
        return p*z*cc**(b-m)+v*u, u*w

    num, den = split(0, n)
    lower = ((2*num)<<bits)//(den*c*cc**(n-1))
    # Positive geometric tail < 2 c^[-(2n+1)]/(1-c^-2) < 2^-bits.
    assert (2*cc << bits) < c*cc**n*(cc-1)
    return lower, lower+2


class Approximation:
    """Convergents are a candidate finder; each output is checked by exact endpoint inequalities."""

    def __init__(self, bits):
        self.x0,self.x1 = log_interval(2, bits)  # ln 3
        self.y0,self.y1 = log_interval(3, bits)  # ln 2
        self.n,self.d = self.x0+self.x1, self.y0+self.y1
        self.p,self.oldp,self.q,self.oldq = 1,0,0,1

    def step(self, target_bits):
        # Batching Euclidean steps using just the leading bits saves time. An invalid
        # batch is harmlessly discarded. Each step retains a unimodular matrix.
        n,d,p,oldp,q,oldq=self.n,self.d,self.p,self.oldp,self.q,self.oldq
        room=target_bits-q.bit_length()
        limit=min(2048,max(1,room-2))
        shift=max(0,n.bit_length()-2*limit-40)
        x,y=n>>shift,d>>shift
        a,b,c,w=1,0,0,1   # matrix [a,b;c,w] maps (n,d) to new Euclidean remainders
        sign=1
        while y>0:
            v,w1=divmod(x,y)
            if v==0:break
            a,b,c,w=c,w,a-v*c,b-v*w
            sign=-sign
            x,y=y,w1
            if max(abs(c).bit_length(),abs(w).bit_length())>=limit:break
        nd,dd=a*n+b*d,c*n+w*d
        if not (0<dd<nd<=d) or (a,b,c,w)==(1,0,0,1):
            v,rem=divmod(n,d)
            assert rem>0
            a,b,c,w,sign=0,1,1,-v,-1
            nd,dd=d,rem
        self.n,self.d=nd,dd
        self.p,self.oldp=sign*(p*w-oldp*c),sign*(oldp*a-p*b)
        self.q,self.oldq=sign*(q*w-oldq*c),sign*(oldq*a-q*b)
        assert self.q>0

    def solve(self, u):
        h=1<<u
        while True:
            p,q=self.p,self.q
            if q>h:
                # Check 2h |q x - p|<1 at both endpoints of
                # [x0/y1,x1/y0]. No need to assume the candidates are convergents.
                if (2*h*abs(q*self.x0-p*self.y1)<self.y1 and
                    2*h*abs(q*self.x1-p*self.y0)<self.y0):
                    assert gcd(p,q)==1
                    return p,q
            self.step(u)


def intervals(start, stop, step_den):
    j=start
    while j<stop:
        u=min(stop,j+max(1,j//step_den))
        yield j,u
        j=u


def shortest_length(q, u):
    # 2*3^ell > 8*2^u*q.
    n=q<<(u+2)
    lo=(n.bit_length()-1)//2
    hi=n.bit_length()
    while hi-lo>1:
        mid=(hi+lo)//2
        if 3**mid>n:
            hi=mid
        else:
            lo=mid
    assert 3**(hi-1)<=n<3**hi
    return hi


def main(top):
    assert top>=36
    # Split the first section into narrow slabs for the strongest direct width.
    short=list(intervals(14,36,18))
    long=list(intervals(36,top,9))
    approx=Approximation(2*top+100)
    print("j,u,qbits,ell,certified_beta")
    for j,u in short+long:
        p,q=approx.solve(u)
        ell=shortest_length(q,u)
        # Beta certificates are rational and the checks avoid computing logarithms.
        a,b=(1,3) if j<36 else (1,2)
        assert (3*(ell+1))**b << (a*(ell+1)) < 1<<(b*j), (j,u,ell)
        print(f"{j},{u},{q.bit_length()},{ell},{a}/{b}")
    print(f"periods [2^14,2^{top}) certified at span 4/3; [2^36,2^{top}) at span 3/2")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--top", type=int, default=262144)
    main(ap.parse_args().top)
