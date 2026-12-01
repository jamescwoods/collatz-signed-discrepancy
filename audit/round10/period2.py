# Follow-up on the universal bound M <= 15601 for b <= 1201: what the survivors look like, and what is used.
import io, contextlib, sys
from fractions import Fraction as Fr
buf = io.StringIO()
sys.argv = ['period.py', sys.argv[1]]
with contextlib.redirect_stdout(buf):
    import period as P
surv = P.survivors
print("survivors:", len(surv), "| largest cap value over survivors:", max(s[3] for s in surv), "at m =", max(surv, key=lambda s: s[3])[0])
top = sorted(surv, key=lambda s: -s[0])[:6]
print("largest surviving m and their caps (m, k, cap):", [(s[0], s[1], s[3]) for s in top])
big = sorted(surv, key=lambda s: -(s[0]*min(1201, s[3]//s[0])))[:6]
print("largest m*min(1201, cap//m):", [(s[0], s[3], s[0]*min(1201, s[3]//s[0])) for s in big])
# distribution of survivors
import collections
print("survivors by size: m<=100: %d, 100<m<=1000: %d, 1000<m<=10000: %d, m>10000: %d" % (
    sum(1 for s in surv if s[0] <= 100), sum(1 for s in surv if 100 < s[0] <= 1000), sum(1 for s in surv if 1000 < s[0] <= 10**4), sum(1 for s in surv if s[0] > 10**4)))
print("survivors above 1000:", [s[0] for s in surv if s[0] > 1000])
# the m = 15601 survivor: window, cap
s = [x for x in surv if x[0] == 15601][0]
print("m = 15601: k = %d, cap = %d (so g = 1 only), k - m*theta >= %.3e" % (s[1], s[3], s[2]/P.SC))
