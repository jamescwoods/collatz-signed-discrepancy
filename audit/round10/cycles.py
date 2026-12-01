# Independent exhaustive search for 3n+b cycles (my own code). No period cap; starts far beyond the proved numerator caps.
import sys, time
from fractions import Fraction as Fr
from math import gcd
def cycle_from(x, b, hard=10**6):
    """return (odd elements, valuations) if x is the minimum of a cycle of n -> (3n+b)/2^v, else None"""
    v = x; els = []; vals = []; seen = set()
    for _ in range(hard):
        els.append(v); seen.add(v)
        w = 3*v + b
        d = (w & -w).bit_length() - 1
        w >>= d; vals.append(d)
        if w < x: return None
        if w == x: return els, vals
        if w in seen: return None          # fell into a cycle that does not contain x
        v = w
    raise RuntimeError("no decision for start %d (b=%d)" % (x, b))
def span_of(vals):
    M = len(vals); K = sum(vals); pre = [0]
    for d in vals: pre.append(pre[-1] + d)
    h = [M*pre[j] - j*K for j in range(M)]
    return Fr(max(h) - min(h), M)
def marks_alpha(vals):
    M = len(vals); K = sum(vals); g = gcd(M, K); m = M//g; k = K//g; pre = [0]
    for d in vals: pre.append(pre[-1] + d)
    h = [m*pre[j] - j*k for j in range(M)]; lo = min(h)
    e = [(x - lo)//m for x in h]
    return e, Fr(sum(1 for x in e if x > 0), M), g
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 4_000_000
found = {}
t0 = time.time()
for b in (5, 7, 11, 13, 59, 295, 1201):
    cyc = []; longest = 0
    for x in range(1, NMAX+1, 2):
        if gcd(x, b) != 1: continue
        r = cycle_from(x, b)
        if r is not None:
            els, vals = r
            cyc.append((x, len(vals), sum(vals), span_of(vals), marks_alpha(vals)))
    found[b] = cyc
    print("b = %4d, all coprime odd starts <= %d: %d cycles  [%.0f s]" % (b, NMAX, len(cyc), time.time()-t0))
    for x, M, K, sp, (e, al, g) in cyc:
        print("     min %7d  M %3d  K %4d  g %d  span %-7s %s" % (x, M, K, g, sp, "<= 4/3" if sp <= Fr(4, 3) else ""))
table = {5: [1, 5, 19, 23], 7: [5, 7], 11: [11], 13: [1, 13, 283, 319], 295: [59, 295, 977, 1085, 1105, 1121, 1213, 1229, 1357], 1201: [1201, 1339]}
periods = {5: [1, 1, 3, 3], 7: [2, 1], 11: [1], 13: [1, 1, 5, 5], 295: [1, 1, 6, 6, 6, 3, 6, 6, 3], 1201: [1, 7]}
for d in table:
    mine = [(d, 1)]                                   # b = 1: the scaled fixed point d (integer case: only the cycle at 1)
    for b in found:
        if d % b: continue
        mine += [(x*(d//b), M) for x, M, K, sp, _ in found[b] if sp <= Fr(4, 3)]
    mine.sort()
    ok = [m for m, _ in mine] == table[d] and [p for _, p in mine] == periods[d]
    print("d = %4d: my complete list at span <= 4/3 (minima up to %d per reduced b): %s  -> matches page 1: %s" % (d, NMAX, mine, ok))
# direct check on the unreduced map as well (all odd starts, including those sharing a factor with d)
for d in (5, 7, 11, 13, 295, 1201):
    lst = []
    for x in range(1, 400001, 2):
        r = cycle_from(x, d)
        if r is not None and span_of(r[1]) <= Fr(4, 3): lst.append((x, len(r[1])))
    print("d = %4d direct 3x+d search, all odd starts <= 400001: %s" % (d, lst))
# Holden's 3x+5 cycle through 187
for x0 in (187, 347):
    r = cycle_from(x0, 5)
    print("3x+5 cycle through %d: M = %d, K = %d, span = %s, min = %d" % (x0, len(r[1]), sum(r[1]), span_of(r[1]), min(r[0])))
