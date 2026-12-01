from fractions import Fraction as F
from math import floor,ceil,isqrt
def bands(T=300):
    w=[F(12,25),F(13,25)]
    br={F(25,26),F(T)}
    br.update(F(i) for i in range(1,T))
    br.update(t for v,h in [(w[0],F(1,2)),(w[1],F(0))] for j in range(1+ceil(v*T)) if F(25,26)<(t:=(j+h)/v)<T)
    out=[]
    for l,h in zip(sorted(br),sorted(br)[1:]):
        y=(l+h)/2
        b=(F(1,2) + floor(w[0]*y-F(1,2))+2*floor(w[1]*y)-floor(y))/F(13,25)
        # G=sum w*y-1/2 - floors -y+floor(y)
        b=min(h,b)
        if b>l:out.append((l,b))
    return out
def certificate():
    from tail_costs import logtail # rational logarithm of 2, directed
    from pathlib import Path
    import re
    lo2,hi2=logtail(F(1,3))
    # 70<2^7. Use 7 instead of a transcendental approximation.
    l70=7*hi2
    def upper_sqrt(v):
        y=F(v);Q=1<<30
        return F(isqrt(y.numerator*Q*Q//y.denominator)+1,Q)
    from bisect import bisect_left
    windows=bands(800)
    starts=[u for u,v in windows]
    for d in range(1,25):
        for a0 in range(d,800*d+1,17):
            t=F(a0,d)
            # All endpoints are deliberately omitted, including floor jumps.
            if any((v*t-h).denominator==1 for v,h in ((F(12,25),F(1,2)),(F(13,25),0),(F(1),0))):continue
            j=bisect_left(starts,t)-1
            inside=j>=0 and t<windows[j][1]
            frac=lambda y:y-floor(y)
            assert inside==(frac(F(12,25)*t-F(1,2))+2*frac(F(13,25)*t)<frac(t))
    # Directed audit of the independently certified moment constants.
    assert F(6727518098,10**9)*hi2<F('4.663161')
    assert F(3872157076,10**9)*lo2>F('2.683974')
    N0=1<<39
    s=F(26,25)+F(6,N0)+F(2,10**8)*(F(26,25)+F(6,N0))+F(1427,1000)*upper_sqrt(F(26,25*N0)+F(6,N0**2))
    for l,h in bands(800):
        # sums over N/h < p < N/l, endpoints nudged inwards by 1 each;
        # the relative theta bound and sqrt apply at both integer floors.
        s-=1/l-1/h-F(2,10**8)*(1/l+1/h)-F(237,100)*upper_sqrt(1/(N0*l))-F(4,N0)
    assert F(N0,800)**2>3*N0+10
    s+=F(10*(2*N0).bit_length(),N0)
    assert s<F('0.980850')
    print('all N >= 2^39 analytic prime cost in 1e-8:', ceil(s*10**8))
    transcript=Path(__file__).with_name('height_mesh.out').read_text()
    rates=re.findall(r'clearance slope/1e8 and all-N intercept in nats: (\d+) (\d+)',transcript)
    small=int(re.search(r'for 7M<=N<15M, 1e-8 units: (\d+)',transcript)[1])
    large=int(re.search(r'all-N prime cost excluding pole content, in 1e-8: (\d+)',transcript)[1])
    assert len(rates)>=5
    def score(budget,loss):
        c=F(9,25)*hi2+budget
        f=F('4.663161')+c; e=F('2.683974')-c
        assert e>0
        nu=f/e
        K=25+(l70+loss+f*(25+(l70+loss+18*hi2)/e))/lo2
        return ceil(K),nu
    for x,y in rates:
        xx=F(int(x),10**8);assert xx>s
        K,nu=score(xx,int(y))
        print('all heights: bit loss',K,'linear exponent ceil at 1e-8:',ceil(nu*10**8))
    for target,N,J,bget,headline in [('natural',7*10**6,2**24,max(s,F(max(small,large),10**8)),F('4.05523')),('ratio',15*10**6,2**25,max(s,F(large,10**8)),F('4.05493'))]:
        assert bget>=s
        K,nu=score(bget,0)
        # n selected with N=25n>=ln(H)/E. Effective upper bound for E.
        E=F('2.683974')-F(9,25)*hi2-bget
        assert J*lo2>N*E
        add=(K+(ceil(nu) if target=='ratio' else 0))/J
        upper=nu+add
        assert upper<headline
        print('optimal coefficient',target,'ceil exponent at 1e-8',ceil(upper*10**8),'bridge bits',J)
    assert 1+F(405491755,10**8)+F(4,2**25)<F('5.05493')
if __name__=='__main__':certificate()
