"""Exact 5-adic partial-rank budget, piecewise-linear in the height power."""
from fractions import Fraction as F
from functools import lru_cache
from math import prod,ceil
from bisect import bisect_left
import five_inherited as orig
# price minimization on longer blocks of the same rank rotation
@lru_cache(None)
def prevopts(seq):
    ds=seq[0];ok=seq[1];z=1;opt=[]
    for u in range(1,len(ds)+1):
        z=(z<<ds[-u])+ok[-u]*5**u
        if ok[-u]:opt.append((u,orig.up(z)))
    return opt
def compute(beta,cap=F('15.518737'),L=400, mg=64,return_prices=False, exact_join=False,cpp=None,fast=False):
    J=orig.J; C=orig.C; DEN=orig.DEN; G=orig.G; eta=orig.eta; TH=orig.TH;grid=orig.grid
    assert 1+F('14.518735351')+F(3,J)<cap
    DEN=10**18; C=321928094887362347; assert F(C,DEN)<orig.log_ratio()[0]-2<orig.log_ratio()[1]-2<F(C+1,DEN)
    B=beta*DEN;assert B.denominator==1
    b=int(B); cuts=sorted({(x+t*C)%DEN for t in range(L+1) for x in (0,b)}|{DEN})
    widths,costs,l2=orig.stencils(); assert ((max(widths)*(G+1)*128*J)<<20)<(1<<J)
    hs=[grid];ch=[0]*15
    for r in range(2,16):
        v=(1+(1+F(1,G))*sum(costs[1:r]))/4
        hs.append(ceil(orig.upper_log(F(1708,100)*(v+F(1,12)))*grid/2))
    from pathlib import Path
    import json
    key=f'{L}:{beta}'
    tables=Path(__file__).resolve().with_name('block_prices.json')
    stored=json.loads(tables.read_text()) if tables.exists() else {}
    if fast:
        cs=list(map(F,stored[key]))
    else:
        if (L>=900 if cpp is None else cpp):
            from pathlib import Path
            import subprocess,tempfile
            DEN=10**18; C=321928094887362347; assert F(C,DEN)<orig.log_ratio()[0]-2<orig.log_ratio()[1]-2<F(C+1,DEN)
            f=Path(__file__).resolve().with_name('groups.cpp')
            with tempfile.TemporaryDirectory() as tmp:
                exe=tmp+'/price'
                subprocess.run(['c++','-O3','-std=c++17',str(f),'-o',exe,'-lgmpxx','-lgmp'],check=True)
                args=[L,int(beta*DEN)]+hs+orig.thresholds()
                out=subprocess.check_output([exe],input=' '.join(map(str,args)),text=True)
            ch=list(map(int,out.split())); assert len(ch)==15
        else:
            # Quotient each DP by h, since inactive steps are free. Compute integer
            # baseline of individual active times and discounts for joined symbols.
            for lo,hi in zip(cuts,cuts[1:]):
                phase=[(lo+hi-2*t*C)%(2*DEN) for t in range(L)]
                ok=bytes(v<2*b for v in phase);ds=bytes(2+(v<2*C) for v in phase)
                occ=sum(ok);rows=[]
                for j in range(L):
                    l=max(0,j-mg+1)
                    if ok[j]:
                        pr=prevopts((ds[l:j],ok[l:j]))
                        rows.append((1,[(j-u,cost) for u,cost in pr if cost < sum(ok[j-u:j])*max(hs)]))
                    else:rows.append((0,[]))
                for r in range(1,15):
                    hh=hs[r];dp=[0]
                    for on,opts in rows:
                        last=dp[-1]
                        if on:
                            for i,v in opts:last=min(last,dp[i]+v)
                            last+=hh
                        dp.append(last)
                    ch[r]+=(hi-lo)*dp[-1]
        hsF=[F(x,grid) for x in hs]
        eps=F(12*L*(L+1),DEN)
        cs=[beta/eta]+[(F(val,DEN*grid*L)+eps*h)/eta for val,h in zip(ch[1:],hsF[1:])]
        if key in stored:assert cs==list(map(F,stored[key]))
    hs=[F(x,grid) for x in hs]
    if return_prices:return cs
    joined=[False]*15
    if exact_join:
        other=compute(beta,cap=cap,L=L-1,return_prices=True,fast=fast)
        for r in range(2,16):
            if (r*J)//3>=L*(L-1): # ell can be chosen above rJ/log2(5)>rJ/3
                cs[r-1]=max(cs[r-1],other[r-1]); joined[r-1]=True
    # All compatibility intervals at a target bit surplus: left endpoint closed
    # only when threshold allows. Upper bound on height absorbs constants.
    def cover(bit):
        ints=[]
        for r in range(1,16):
            W=max(widths[:r]); f=prod(1+2**(a+6)*W**(a+1) for a in range(r-1))
            loss=r*(2+orig.powceil(128*J))+orig.powceil(f)+8*r+1000
            c=cs[r-1]; h=hs[r-1]; A=F(J+1,1)/TH*c; B=(F(4*r+10,1)/TH+1)*c+loss+(0 if joined[r-1] else L*h)+bit
            if r==1:
                high=(J-B)/A
                if high>=1:ints.append((F(0),high))
                continue
            if A>=J:continue
            low=max(r+F(2*r+4,J),(J+B)/(J-A))
            high=(r*J-B)/A
            if low<=high:ints.append((low,high))
        until=F(0)
        for low,hi in sorted(ints):
            if low>until:break
            until=max(until,hi)
        return until>=cap
    lower=-J;upper=J
    assert cover(lower)
    while upper-lower>1:
        mid=(lower+upper)//2
        if cover(mid):lower=mid
        else:upper=mid
    print('five',beta,'cap',cap,'block',L,'mean prices /100000',[ceil(100000*x) for x in cs],'certified bits',lower,flush=True)
    return lower
if __name__=='__main__':
    import sys
    for b in sys.argv[1:] or ['.527']:assert compute(F(b))>0
