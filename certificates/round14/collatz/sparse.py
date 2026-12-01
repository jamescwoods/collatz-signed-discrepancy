"""Certified unrestricted excess and sparse mark estimates, with period controls."""
from fractions import Fraction as F
from math import gcd,ceil
from sparse_inherited import h_rate,exp_lo,s_upper,log2

def budgets():
    j=2**18; p=F('5.05493');lam=F('4.05491755')
    assert 1+lam+F(2,j)<p
    n=p*(j+1)/F('1.5849625')+3
    af=F('.08428');lf=F('.12423');rate=F('.3135')
    assert 1+lam+F(2,j)<p and n+16386<4*j and F('1.45')+af+10*lf<3
    s=j-20-F('.8')-n*rate-1
    assert s>0
    xx=[]
    for r,dd in ((F('.314'),F('1.011')),(rate,F('1.000043'))):
        qq=[r-F('.100970')-F('2.5')*dd*af,r-F('2.5')*dd*lf]
        xx+=qq; assert min(qq)>0
    print('q3 unrestricted D >',af,'+',lf,'log_m(g); entropy tail bits',s.__floor__(),'pressure spare /1e9',int(min(xx)*1e9))
    aa,bb,cut=F('.08501'),F('.12388'),F('2.1')
    assert F('1.45')+aa+10*bb<3 and F('1.45')+aa+cut*bb<F('1.8')
    pp=F('5.05434');rr=F('.31353')
    assert 1+F('4.054323765')+F(2,j)<pp
    slack=j-20-F('.8')-rr*(pp*(j+1)/F('1.5849625')+3)-1
    assert slack>20
    def gap(rate,guard,v):
        return rate*(1+v)-F('.100970')-F('2.5')*guard*(aa+bb*v)
    assert min(gap(F('.32'),F('1.011'),v) for v in (0,cut))>0
    assert min(gap(F('.314'),F('1.011'),v) for v in (cut,10))>0
    assert min(gap(rr,F('1.000043'),v) for v in (0,10))>0
    print('q3 complementary D >',aa,'+',bb,'log_m(g); sparse tail bits',slack.__floor__())
    j=1<<22;p=F('15.518737');assert 1+F('14.518735351')+F(3,j)<p
    a2=F('.02146');a3=F('.01822');delta=F('.02873')
    nbin=1024
    z=F(0)
    for i in range(nbin):
        q=exp_lo(i,nbin);v=s_upper(q)
        z+=F(ceil(log2(1+v+v**3/(1-v**4))[1]*2**64),2**64)
    rates=[h_rate(1,a2),h_rate(2,a3),z/nbin+F(1,8*65536)+4*delta]
    bits=[(j-(p*(j+1)/F('2.32192')+2)*r-(8*j).bit_length()-13).__floor__() for r in rates]
    s=F(1,32);assert log2(1+s+s**3/(1-s**4))[1]+5*delta<F(1,5)
    assert max(rates[:2])<F(1,5)
    print('q5 alpha2 alpha3 Delta',a2,a3,delta,'tail bits',bits,flush=True)
    return bits
def controls():
    for q,vals in ((3,[('-1','0'),('-5','1/2'),('-17','17/7'),('1/5','0'),('19/5','4/3'),('23/5','2/3'),('2471/295','1'),('3293/1201','9/7')]),(5,[('1','3/2'),('17','4/3'),('13','8/3')])):
        for v,span in vals:
            u=x=F(v);seen=set();s=0;h=[];w=[]
            while x not in seen:
                assert len(w)<50
                seen.add(x);h.append(s);y=q*x+1;n=y.numerator; d=(abs(n)&-abs(n)).bit_length()-1
                w.append(d);s+=d;x=y/2**d
            assert x==u
            M=len(w);g=gcd(s,M);H=[M*t-i*s for i,t in enumerate(h)]
            assert F(max(H)-min(H),M)==F(span)
            e=[(h-min(H))//M for h in H]
            alpha=F(sum(d>0 for d in e),M);excess_lb=F(sum(2**u-1 for u in e),M)
            if q==5:
                assert excess_lb>F('.02873')
                assert alpha>(F('.02146') if F(span)<=2 else F('.01822'))
            print(q,v,'period',M,'gcd',g,'span',span,'alpha',alpha,'word',w)
if __name__=='__main__':
    controls()
    assert min(budgets())>0
