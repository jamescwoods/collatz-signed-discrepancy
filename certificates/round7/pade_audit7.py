"""Independent two-box certificate for the explicit Padé bounds and endpoint clearing."""
from fractions import Fraction as Q
from math import comb,lcm

def stationary(x):
    return ((10*x-41)*x-30)*x+168
def compose(f,g):
    out=[0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            out[i+j]+=x*y
    return out
def coefficients(n,d):
    f=[1]
    for a,k in ((2,6*n+d),(3,7*n),(4,4*n)):
        f=compose(f,[comb(k,j)*(-a)**(k-j) for j in range(k+1)])
    return f
def main():
    # Stationary points on the two open subintervals. The third root is negative.
    assert stationary(-2)<0<stationary(-1)
    boxes=[(Q(605,256),Q(1211,512)),(Q(1879,512),Q(3759,1024))]
    for a,b in boxes:
        assert stationary(a)*stationary(b)<0
        product=(b-2)**6 * max(abs(a-3),abs(b-3))**7 * (4-a)**4 / a**7
        assert 17*Q(17,6)**10*product<1
        print('stationary box',a,b,'normalized error cap <', Q((17*Q(17,6)**10*product*10**6).__ceil__(),10**6))
    c=Q(2727,1000)
    z=(c-1)/(c+1)
    lower_log_c=2*sum(z**(2*j+1)/(2*j+1) for j in range(9))
    assert 1+Q('0.0000000193378')+Q('1.42620')/500 < lower_log_c
    assert 25**25000 < 6*2**131072
    for a,b in (boxes[0],(Q(1879,512),Q(7517,2048))):
        assert stationary(a)*stationary(b)<0
        cap=25*c**10*(b-2)**6*max(abs(a-3),abs(b-3))**7*(4-a)**4/a**7
        assert cap<1
        print('improved envelope upper',Q((10**6*cap).__ceil__(),10**6))
    assert (c**10*4**6*5**7*6**4/2**7)**20 < 25**199
    assert 24*6**10*25**20<2**124 and 20*124<131072
    assert Q(17,6)**10*4**6*5**7*6**4 < 2**54
    assert 24**2 * 2**188 * 6**23 < 2**258
    assert 2**94<17**23
    count=0
    for n in (1,3,5,7,9):
        for d in (0,1):
            f=coefficients(n,d)
            Qn=f[7*n]
            assert Qn*(-1)**d>0
            assert abs(Qn)*2**(7*n)<=4**(6*n+d)*5**(7*n)*6**(4*n)
            L=lcm(*range(1,10*n+2))
            for i,c in enumerate(f):
                h=i-7*n
                if not h:continue
                if h<0:
                    assert c%12**(-h)==0
                for x in (2,3,4):
                    assert (L*c*Q(x)**h/h).denominator==1
                    count+=1
    print('term-by-term rational primitive checks',count)
if __name__=='__main__':main()
