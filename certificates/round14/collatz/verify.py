"""Exact Round 14 cycle checks. --sharp adds the near-boundary table rows."""
from fractions import Fraction as F
import sys
import cost,five,sparse

def main():
    sparse.controls();assert min(sparse.budgets())>=1615
    assert 1+F('4.054323765')+F(3,cost.J)<F('5.054325')
    assert cost.rows(F('.43555'),F('5.054325'))>=15595
    extended='--full' in sys.argv
    for l,b in ([(96,'.52865'),(65,'.527')] if extended else []):
        left=five.compute(F(b),L=l,return_prices=True,cpp=False)
        right=five.compute(F(b),L=l,return_prices=True,cpp=True)
        assert left==right
        print('independent exact Python/C++ block prices agree',l,b)
    assert five.compute(F('.52865'),L=3072,exact_join=True,fast=not extended)>=8825
    if '--sharp' in sys.argv or extended:
        cost.L=768
        assert cost.rows(F('.435618'),F('5.054325'),join=True)>=369
        assert five.compute(F('.52885'),L=4096,exact_join=True,fast=not extended)>=143
        if extended:
            assert five.compute(F('.52865'),cap=F('15.65501'),L=3072,exact_join=True,fast=True)==8825
            assert five.compute(F('.52885'),cap=F('15.65501'),L=4096,exact_join=True,fast=True)==143
if __name__=='__main__':main()
