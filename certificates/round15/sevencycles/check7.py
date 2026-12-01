"""Run with python check7.py. Add --full for the GMP block-price replay and native CF bands."""
from pathlib import Path
from fractions import Fraction as F
import sys,subprocess,tempfile,os
import seven,width_tail as w,sparse7
ROOT=Path(__file__).resolve().parent
def check_bands():
    j=2048
    for name,target in [('cf_bands.txt',2**22),('cf_extension.txt',2**24)]:
        count=0
        for line in (ROOT/name).read_text().splitlines()[1:]:
            lower,u,b,ell,left=map(int,line.split())
            assert lower==j and j<u<b<=u+600 and (u+b+4)*100<=ell*280
            assert left==j-ell-(ell+1).bit_length()>0
            j=u;count+=1
        assert j==target
        print('verified CF table',name,'rows',count,'last log2(m)',j)
def prices_short(exe):
    from bisect import bisect_left
    # Distinct, independently built backward coefficients and independent integer log bounds.
    L=8;beta=F(3,10);hs=[x[0] for x in w.data(128)]
    def ilog(n):return (n**1024-1).bit_length()
    def pu(n):
        e=n.bit_length()-1
        return e*1024+bisect_left(w.thresholds(),-(-(n<<40)//(1<<e)))
    cuts=sorted({(a+t*w.C)%w.DEN for t in range(L+1) for a in (0,int(w.DEN*beta))}|{w.DEN})
    prices=[0]*w.R
    for l,u in zip(cuts,cuts[1:]):
        d=[];mark=[]
        for t in range(L):
            a=(l+u-2*t*w.C)%(2*w.DEN)
            d.append(2+int(a<2*w.C));mark.append(a<2*w.DEN*beta)
        for r in range(1,w.R):
            costs=[0];h=hs[r]
            for t in range(L):
                if not mark[t]:costs.append(costs[-1]);continue
                cand=[]
                for v in range(t+1):
                    if not mark[v]:continue
                    n=sum(7**(t-i)*(1<<sum(d[v:i])) for i in range(v,t+1) if mark[i])
                    assert ilog(n)<=pu(n)
                    cand.append(costs[v]+h+pu(n))
                costs.append(min(cand))
            prices[r]+=(u-l)*costs[-1]
    assert prices==w.cpp(beta,L,hs);print('independent eight-step coefficient/DP check at all 128 levels')
def main():
    seven.finite();seven.small_high();seven.bridges(2048);seven.controls();check_bands()
    sparse7.main(F('117.897'))
    w.J=2**24
    test=lambda:[w.cover(F(b),F('117.897'),L,T=128) for b,L in (('.181',512),('.182',2048))]
    bits=test()
    assert bits==[5790297,1801661]
    if '--full' in sys.argv:
        with tempfile.TemporaryDirectory() as d:
            gmp='-l:libmpfr.so.6';native=Path(d)/'bands';dp=Path(d)/'groups'
            subprocess.run(['g++','-O3','-std=c++17',ROOT/'large_cf.cpp','-lgmpxx','-lgmp',gmp,'-o',native],check=True)
            for j,u,name in [(2048,2**22,'cf_bands.txt'),(2**22,2**24,'cf_extension.txt')]:
                assert subprocess.check_output([native,str(j),str(u)])==(ROOT/name).read_bytes()
            subprocess.run(['g++','-std=c++17','-O3',ROOT/'groups7.cpp','-lgmpxx','-lgmp','-o',dp],check=True)
            os.environ['GROUPS7']=str(dp);prices_short(dp);sys.argv.append('--rebuild');w.rates.cache_clear();assert test()==bits
if __name__=='__main__':main()
