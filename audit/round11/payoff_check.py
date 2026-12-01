# Independent replay of payoff11 (integer span rows) with MY Round 9 tail implementation (pairs9.py is my own
# audit code from Round 9, copied unchanged; nothing is imported from the archive).
import io, contextlib, sys
from fractions import Fraction as Fr
sys.path.insert(0, 'old')
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import pairs9 as P
J = 2**25
P.J = J; P.t25 = (128*J - 1).bit_length(); assert 2**P.t25 >= 128*J and P.t25 == 32
assert (128*J)*4*P.W*2**30 < 2**J
ds = P.discounts(); TH = P.TH0; eta = P.eta
def integer(beta, cap, show=False):
    A = P.prices(Fr(beta), P.hceil, ds)
    rows = [(1, 0, Fr('2.5'), 0, False), (2, Fr('2.5'), Fr('2.5'), 6, True), (2, 3, 3, 6, True), (2, 3, Fr('3.8'), 6, True),
            (3, Fr('3.8'), Fr('3.8'), 8, True), (3, 4, 4, 8, True), (3, 4, Fr('4.25'), 8, True),
            (4, Fr('4.9'), Fr('4.9'), 10, True), (4, 5, 5, 10, True), (4, 5, cap, 10, True)]
    out = [P.gap(r, Fr(p), Fr(u), c, part, A, ds) for r, p, u, c, part in rows]
    for p in (Fr('4.25'), Fr('4.9')):
        ell = (p*(J + 1) + 7)/TH + 1
        rank = (2*p + 2)*J/3 - 50000 - 4*(J.bit_length() + 7)
        out.append(rank - ell*Fr('2.898')*Fr(beta)/eta)
    return [v.__floor__() for v in out]
theirs = {('.4285', '5.11450'): 195087, ('.4290', '5.11450'): 52333, ('.4291', '5.11450'): 23782, ('.42917', '5.11450'): 3797, ('.42918', '5.11450'): 942,
          ('.42919', '5.11436'): 1761, ('.429195', '5.11436'): 333, ('.4292', '5.114181'): 3603, ('.42921', '5.114181'): 748, ('.429212', '5.114181'): 178}
full = {('.4292', '5.114181'): [10838455, 9186363, 17734543, 4568084, 9533090, 11800864, 6246973, 2269012, 3000109, 3603, 5478043, 2902293]}
for (b, cap), want in theirs.items():
    m = integer(b, Fr(cap))
    print('beta %-8s cap %-9s min margin %7d (theirs %7d) at row %2d %s' % (b, cap, min(m), want, m.index(min(m)), 'all 12 rows equal' if full.get((b, cap)) == m else ''))
    assert min(m) == want
# how far can beta go at each cap (1e-7 grid)?
for cap in ('5.11450', '5.11436', '5.114181'):
    lo, hi = 4290000, 4300000
    while hi - lo > 1:
        mid = (lo + hi)//2
        try: ok = min(integer(Fr(mid, 10**7), Fr(cap))) > 0
        except AssertionError: ok = False
        if ok: lo = mid
        else: hi = mid
    print('cap %s: largest beta on a 1e-7 grid with all rows positive: %.7f' % (cap, lo/10**7))
# height cap arithmetic
assert 1 + Fr('4.11418') + Fr(5, J) < Fr('5.114181') and 1 + Fr('4.114251') + Fr(8265, J) < Fr('5.11450') and 1 + Fr('4.114077271') + Fr(9466, J) < Fr('5.11436')
print('caps: 1+4.11418+5/J = %.9f ; 1+4.114251+8265/J = %.9f ; 1+4.114077271+9466/J = %.9f' % (float(1 + Fr('4.11418') + Fr(5, J)), float(1 + Fr('4.114251') + Fr(8265, J)), float(1 + Fr('4.114077271') + Fr(9466, J))))
# one unit of 1e-6 in beta or cap on the last row:
a = integer('.4292', Fr('5.114181'))[9]; b = integer('.429201', Fr('5.114181'))[9]; c = integer('.4292', Fr('5.114182'))[9]
print('last ordinary row: 1e-6 in beta costs %d bits; 1e-6 in the height cap costs %d bits' % (a - b, a - c))
# what if the pair discounts were not available (no two-time compression)?
A0 = P.prices(Fr('.4292'), P.hceil, ds, pairs=False)
g0 = P.gap(4, Fr(5), Fr('5.114181'), 10, True, A0, ds, pairs=False)
print('same last row at beta .4292 without pair compression: %d bits' % g0.__floor__())
print('mine  :', integer('.4292', Fr('5.114181')))
print('theirs:', full[('.4292', '5.114181')])
