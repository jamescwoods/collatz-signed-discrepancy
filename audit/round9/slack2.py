import io, contextlib
from fractions import Fraction as Fr
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import cubic as C
for B in ('0.4250', '0.4274', '0.4290'):
    per = [(float(C.minimax(lo, hi, Fr(B), Fr(0), True)[0]), str(lo), str(hi)) for lo, hi in zip(C.strips, C.strips[1:])]
    print("asymptotic integer, B=%s: smallest strip surplus %.6f on [%s,%s]" % ((B,) + min(per)))
for g in ('1.3500', '1.3550', '1.3595'):
    per = [(float(C.minimax(lo, hi, Fr(1, 3), Fr(g), False)[0]), str(lo), str(hi)) for lo, hi in zip(C.strips, C.strips[1:])]
    print("rational, gamma=%s: smallest strip surplus %.6f on [%s,%s]" % ((g,) + min(per)))
# how much does each bound move if the BLS exponent 4.116201 were replaced by the effective 4.131375 (i.e. P = 5.131375)?
C.PM = Fr('5.131375'); C.strips = [Fr(1), Fr(2), Fr(3), Fr(4), Fr(17, 4), Fr(5), C.PM]
print("with P = 5.131375 (the explicit exponent, ignoring onset): largest B %s, largest gamma %s" % (float(C.sup_B()), float(C.sup_gamma())))
