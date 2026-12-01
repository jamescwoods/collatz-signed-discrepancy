"""Endpoint-only rational audit of every continuous intermediate height, no mesh."""
from fractions import Fraction as Q
from height_slab8 import constants,weights,row


def main():
    constants(); w=weights(); checks=[]
    def check(r,p,l,c,partial):
        gap,h=row(r,p,l,c,partial,w)
        assert gap>0
        checks.append(gap.__floor__())
        print(f'{r} {"partial" if partial else "full"} {p or "-"} {l} {c} {h or 1} {gap.__floor__()}')
    print('levels,mode,partial lower power,upper power,log2 prefactor,bit cost,margin in bits')
    for r in range(1,6):check(r,0,Q(r+2),2*r+3,False)
    check(6,0,Q('7.40'),0,False)
    for p in [Q('7.40'),Q('8')]:check(7,p,p,15,True)
    check(7,0,Q('8.52'),0,False)
    for p in [Q('8.52'),Q('9')]:check(8,p,p,17,True)
    check(8,0,Q('9.16'),1024,False)
    print('All continuous slabs passed. Least lower bound:',min(checks),'bits.')
    # Exact Padé bound is below m^8.79. Everything from m^8.52 to this
    # endpoint lies on the partial r=8 slab, no last full r=8 is necessary.
    for p in [Q('8.52'),Q('8.79')]:check(8,p,p,0,True)
if __name__=='__main__':main()
