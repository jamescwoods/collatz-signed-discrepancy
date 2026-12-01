"""Strict margins for the two BLS conclusions. Run from any directory."""
from fractions import Fraction as F
from combined9 import charges
from geometry9 import gains
from geometry9 import PM, TH, H, restrict

def feasible(lo, hi, beta, gamma, is_integer, slack, costs):
    poly=[(lo,F(0)),(hi,F(0)),(hi,F(1)),(lo,F(1))]
    if is_integer:
        poly=restrict(poly,0,1,0)
    lines=list(gains(lo,hi))
    if 4<=lo<5:
        sheet=F(1,3) if lo>=F(17,4) else F(0)
        lines.append((F(2,3),F(2,3),sheet,H[4]))
    for intercept,p_slope,lap_slope,h in lines:
        charge=costs[h]
        poly=restrict(poly,TH*p_slope-charge,
                      TH*lap_slope-charge*gamma,
                      charge*gamma-TH*intercept+slack)
    return bool(poly)

def main():
    for beta,gamma,inte in [(F('.4290'),F(0),True),(F(1,3),F('1.3595'),False)]:
        print('beta',beta,'gamma',gamma,'integer',inte)
        costs=charges(beta)
        powers=[F(1),F(2),F(3),F(4),F(17,4),F(5),PM]
        for lo,hi in zip(powers,powers[1:]):
            lo_slack,hi_slack=0,10**6
            while lo_slack+1<hi_slack:
                s=(lo_slack+hi_slack)//2
                if feasible(lo,hi,beta,gamma,inte,F(s,10**6),costs):
                    hi_slack=s
                else:
                    lo_slack=s
            assert lo_slack>0
            print('power',lo,hi,'certified slack in millionths:',lo_slack)
        assert gamma<TH and gamma<3*TH-PM/2
    # Separate implication for any external height result p<=3 in the limit:
    # one factor for p<=2, short rank/time return for 2<=p<=3.
    beta=F('0.5833')
    assert TH/2>beta and 2*TH/(3*H[2])>beta
    print('conditional on limiting height exponent at most 3: beta > 0.5833')
if __name__=='__main__':
    main()
