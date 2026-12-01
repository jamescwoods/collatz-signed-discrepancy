from fractions import Fraction as Fr
import mpmath as mp
exec(open('margins.py').read().split("# ---- 5/4 with Rhin")[0])
D, J, j0 = 32768, 16384, 262144
rows1310 = [(r, mp.mpf(r + 2), 2*r + 3, '', None) for r in range(1, 9)] + [(9, mp.mpf(1047)/100, 0, '', None)]
for u in range(1047, 1100):
    rows1310.append((10, mp.mpf(u + 1)/100, 125 if u == 1099 else 0, 't', mp.mpf(u)/100))
lo, hi = Fr(12), Fr(13)
for _ in range(40):
    mid = (lo + hi)/2
    o, wst, _, _ = table("", mp.mpf(3)/10, rows1310, D, J, 4*D, j0, mid)
    if wst[0] > 0: lo = mid
    else: hi = mid
print("13/10 survives while the conditional order-six cost stays below about %.3f (archive proves %.4f; numerically the true value is about %.4f)" % (float(lo), 12*(D + 11)/(D - 6), 12*D/(D - 6)))
# asymptotic thresholds: how large may the height exponent P be before the top row binds?
theta = mp.log(3, 2); h4 = mp.mpf('2.897193197')
print("asymptotic 0.42685 needs the height exponent P <= %s, i.e. a linear-form exponent <= %s (the paper uses 4.116201)" % (mp.nstr(4*theta/(h4*mp.mpf('0.42685')), 7), mp.nstr(4*theta/(h4*mp.mpf('0.42685')) - 1, 7)))
print("gamma 1.2768 needs P <= %s" % mp.nstr(12*theta/h4 - mp.mpf('1.2768'), 7))
