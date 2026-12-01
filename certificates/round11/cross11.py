"""Consequences of the all-m optimal prefactor for the span-free estimates."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'round9'))
from entropy9 import log2_bounds

def run():
    J=262144
    mu=F('4.11418')
    th=F('1.5849625'); th_up=F('1.585')
    p=F('5.11419'); h=F('1.45')
    assert F(1,4)<=F(1,3)/(1+F(1,3))   # ln(4/3)>1/4
    assert 1+mu+F(2,J)<p
    n=p*(J+1)/th+3;r=F('.30988')
    assert n+16386<=4*J
    slack=J-20-F('.8')-r*n-1
    assert 4*J==2**20 and slack>5
    for a,b in ((F('.0835'),F('.1238')),(F('.08355'),F('.12394'))):
        assert h+a+10*b<3
        assert h+a+10*b<2**5 and b<1 and mu+F(6,14)<10
        for rate,guard in ((F('.314'),F('1.011')),(r,F('1.000043'))):
            margins=(rate-F('.100970')-F(5,2)*guard*a,rate-F(5,2)*guard*b)
            assert min(margins)>0
            print('mean excess coefficients',a,b,'rate',rate,'surpluses millionths',*[int(t*10**6) for t in margins])
    rho=F('.238987050'); g=th/rho-1-mu; loss=1+th_up*(39+rho)/rho
    assert g>F('1.5175') and loss<262
    # Small m / separated slope: log2(EY/b) < 1+40*(1+mu)<206
    assert 1+40*(1+mu)<206 and 206+th_up*(17+F('.94'))/F('.94')<237
    assert 2**28*3*F('.69')/10**8>F(3,2)
    # Rank-free bounded excess, same scalar activity as potential11.relative
    s=F(1,32);Z=1+s+s**3/(1-s**4);rho2=log2_bounds(Z)[1]+F(5,32)+F(1,4096)
    g2=th/rho2-1-mu; loss2=1+th_up*(16+rho2)/rho2
    assert g2>F('2.77') and loss2<130
    print('tail information budget surplus in bits (floor)',int(slack))
    print('mean<=1.5: raw exponent millionths',int(g*10**6),'loss ceiling',loss.__ceil__())
    print('excess<=1/32: raw exponent millionths',int(g2*10**6),'loss ceiling',loss2.__ceil__())
if __name__=='__main__':run()
