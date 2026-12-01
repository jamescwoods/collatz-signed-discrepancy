"""All-height inhomogeneous three-logarithm comparison with a freely chosen integral sign."""
from fractions import Fraction as F
from decimal import localcontext,Decimal as D
import loglll11 as G
L=G.L
def run():
    par=L.parameters()+G.getprofile()
    c,b,be,U,ul,E,F0=par
    lo,hi=F(39033100*100-1,10**8),F(39033100*100+1,10**8)
    u2=L.logprofile(lo,hi)[0]
    el=L.dot_log([F(2)]*len(L.P),[min(1,L.bounds(p,lo,hi)[0]) for p in L.P])[0]
    F2=max(0,(-el).__ceil__())+((14*1225/(hi-lo)).__ceil__()).bit_length()
    u=min(ul,u2);floor=max(F0,F2)
    print('second integral lo bits billionths, lower loss, common lower loss',(u2*10**9).__floor__(),F2,floor)
    orig=L.powerlist
    with localcontext() as ctx:
        ctx.prec=180
        for same in (False,True):
            if same:
                L.powerlist=lambda n:[v+v%2 for w in L.W for v in [(w*n).__ceil__()]]
            for n in (1,3,5):
                ps=L.sturm(L.stationary(L.powerlist(n),n+1))
                assert L.variations(ps,0)-L.variations(ps,49)==len(G.BR)
                I,C=L.exact_triple(n)
                vals=[(I[0]*(D(a)/b).ln()+z)/C for (a,b),z in zip(((4,3),(9,8)),I[1:])]
                assert vals[0]>0 and (vals[1]>0)==same
                assert max(abs(L.quad(n,64,a,bb)/v-1) for (a,bb),v in zip([(D(35),D(40)),(D(40),D(42))],vals))<D('1e-70')
                print('same signs',same,'n',n,'Sturm, exact integral and quadrature PASS')
        L.powerlist=orig
    for dd,A in [(8000,F(827)),(20000,None),(100000,None),(1000000,None)]:
        delta=F(1,dd)
        if A is None:A=F('1.42620')**2/(4*(delta-F('0.0000000193378')))
        lim=(1+delta)*L.LOG2E
        C=7+(A+G.offset*(1+delta))*L.LOG2E
        h=-U-c-lim;j=b+c+lim;s=b-u
        mu=max(j/h,s/h-1)
        K=max(1+C+be+j*(C+E+4)/h+j,
              3+floor+be+s*(C+E+4)/h+s).__ceil__()
        print('all k1,k2,k0 with H=max(|k1|,|k2|)>=1: d,K, upper mu billionths',dd,K,(mu*10**9).__ceil__())
if __name__=='__main__':run()
