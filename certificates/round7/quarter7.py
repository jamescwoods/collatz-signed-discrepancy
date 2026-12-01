"""Additional Rhin-only 5/4 exclusion. Read quarter7.md before using."""
from fractions import Fraction as F
from math import factorial,prod
from effective7 import verify_constants, THETA, ent_upper,log2up

def costs(D):
    w,parts=[F(1)],[()]
    for m in range(1,13):
        opt=[]
        for t in range(2,6):
            k=t*(t-1)//2
            if k<=m:
                opt.append((w[m-k]*F(D**t*factorial(t),prod(range(D-t+1,D+1))),parts[m-k]+(t,)))
            k=t*t
            if k<=m:
                opt.append((w[m-k]*F(2**t*factorial(t)*D,D-t*t),parts[m-k]+(-t,)))
        if m>=6:
            opt.append((w[m-6]*F(13*D,D-6),parts[m-6]+('G',)))
        val,path=min(opt,key=lambda row:row[0])
        w.append(val);parts.append(path)
    return w,parts

def certify():
    verify_constants()
    D=32768; J=16384; width=4*D; j0=262144
    w,parts=costs(D);eta=F(2**20-1,2**20)
    # Bound the G2 primitive Fourier multiplier by 13 before conditioning.
    hratio=F(3**2,(3-F(128,D*D))**2)
    assert hratio<F(101,100)
    assert 12*(1+F(1,64))<13 and 12*(1+F(1,16))<13 and 12*(1+F(1,50))<13
    tbits=log2up(40*j0)
    assert 40*j0>3 and (1+J)*12*width*40*j0*2**20<1<<j0
    # The two split points satisfy C12 M^13 < M^13.75 < C13 M^14.
    assert 4*25<3*j0 and width*2<1<<j0
    plan=[(r,F(r+2),2*r+3,False) for r in range(1,12)]
    plan += [(12,F(55,4),0,False), (13,F(14),27,True), (13,F(143,10),14,False)]
    print("r  upper power  entropy bound   worst log fiber (excludes partial power)  partial penalty  gap >=bits")
    for r,p,c,partial in plan:
        ellratio=(p+(p+c+r+2+THETA)/j0)/THETA
        assert 4*(ellratio+F(1,j0))<40
        fiber=prod(1+2**(m+6)*width**(m+1) for m in range(r-1))
        bits=log2up(fiber)
        if r==1:
            cap=1
            gap=1-F(tbits,j0)-(ellratio+F(1,j0))/4
        else:
            cap=ent_upper((1+(1+F(1,J))*sum(w[1:r]))/4)
            gap=r-F(r*(1+tbits)+bits,j0)-ellratio*cap/(4*eta)
        if partial:
            gap-=F(1,4)+F(28,j0)
        assert gap>0,(r,p,cap,gap)
        print(r,p,cap,bits,'j/4+28' if partial else '0',gap.__mul__(j0).__floor__())
    print("degree m=0..12 block partitions:",','.join('x'.join(map(str,j)) or '1' for j in parts))

if __name__=='__main__':certify()
