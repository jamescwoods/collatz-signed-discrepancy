# Slack at a round headline (uses my own tail implementation in pairs.py; nothing from the archive).
import io, contextlib
from fractions import Fraction as Fr
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import pairs as P
cap0 = Fr('5.132')
def mm(beta, cap, pairs=True):
    rows, _ = P.table(Fr(beta), cap, pairs=pairs)
    w = min(rows, key=lambda z: z[3]); return w[3].__floor__(), (w[0], w[1], round(float(w[2]), 5))
for b in ('0.4250', '0.4260', '0.4270', '0.4274'):
    print("beta %s: with pairs %s | without pairs %s" % (b, mm(b, cap0), mm(b, cap0, False)))
def maxcap(beta, pairs=True):
    lo, hi = 5000000, 5400000
    while hi - lo > 1:
        mid = (lo+hi)//2
        try: ok = min(g for *_, g in P.table(Fr(beta), Fr(mid, 10**6), pairs=pairs)[0]) > 0
        except AssertionError: ok = False
        if ok: lo = mid
        else: hi = mid
    return lo/10**6
for b in ('0.4250', '0.4274'):
    for pr in (True, False):
        try: c = maxcap(b, pr)
        except Exception as ex: c = None
        print("beta %s pairs=%s: largest height cap the ten rows tolerate: %s  (proved cap 5.131657; so the linear-form exponent could be as large as %s instead of 4.131375)" % (b, pr, c, None if c is None else round(c - 1 - 74/262144, 6)))
print("largest beta: with pairs %s, without %s" % (float(P.maxbeta(cap0)), float(P.maxbeta(cap0, pairs=False))))
# with exact (unrounded) Gibbs ceilings and exact discounts, to see how much the published rounding costs
print("largest beta with unrounded ceilings/discounts:", float(P.maxbeta(cap0, h=P.hh, ds=P.discounts(True))))
