"""Tail-only Chebyshev linearizations remove the remaining global-intercept loss."""
from fractions import Fraction as F
from pathlib import Path
import loglll11 as G
import logpref11
def main():
    J=logpref11.cf_check(logpref11.BASE/'cfbridge11.out',262144);assert J>=2**25
    par=G.L.parameters()+G.getprofile()
    opts=[]
    for line in (Path(__file__).parent/'psitail11.out').read_text().splitlines():
        if not line.startswith('delta=1/'):continue
        d=int(line.split()[0].split('/')[1]);A=int(line.split()[2])
        K,h,j,s,mu=G.form(F(1,d),F(A),params=par)
        # h*n >= log2(m)+C+E+1. Use the smaller permitted rounded intercept here.
        A0=A+G.offset*(1+F(1,d));C=7+A0*(G.L.LOG2E if A0>=0 else 1/G.L.ULOG2)
        assert J+C+par[-2]+1>16_000_000*h and h>0
        # The chosen n always qualifies for the restricted psi bound.
        opts.append((mu+F(max(0,K),J),K,mu,d,A))
    v,K,mu,d,A=min(opts)
    print('optimal restricted psi row d, A; K,mu in billionths; optimal strong-prefactor exponent in billionths:',d,A,K,(mu*10**9).__ceil__(),(v*10**9).__ceil__())
    for goal in ('4.11422','4.1142','4.11419','4.11418','4.11417','4.11416'):
        margin=(F(goal)-v)*J
        print('prefactor ln(4/3), exponent',goal,'tail bits floor',margin.__floor__())
    assert v<F('4.11422')
if __name__=='__main__':main()
