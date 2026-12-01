# Track 11A: countermodel, total variation, denominators, squared excess.  My own code throughout.
import numpy as np, math, random
from fractions import Fraction as Fr
from math import gcd
import mpmath as mp
th = math.log2(3); c = 2 - th; lam = 2.5
# ---------- 1. countermodel in the continuum ----------
def model(scale=73/72, lam=2.5, n=400000):
    x = (np.arange(n) + .5)/n
    z = scale*np.exp2(-lam*np.exp2(x))                      # odds of a mark at phase x
    sing = (x >= c) & (x < 1 - c); src = x >= 1 - c
    p = z/(1 + z)
    def H(*ps): return -sum(q*np.log2(q) for q in ps)
    cost = np.sum((p*np.exp2(x))[sing]); ent = np.sum(H(p, 1 - p)[sing])
    xs = x[src]; y = xs + c - 1; zs = z[src]; v = scale*np.exp2(-lam*np.exp2(y)); Z = 1 + v + v*zs
    P00, P01, P11 = 1/Z, v/Z, v*zs/Z
    cost += np.sum(P11*np.exp2(xs) + (P01 + P11)*np.exp2(y)); ent += np.sum(H(P00, P01, P11))
    return cost/n, ent/n
cst, ent = model()
print('countermodel (singletons + pairs 00/01/11 on clock-one edges), continuum: mean cost %.6f (claimed < .083947), entropy rate %.6f (claimed > .310070)' % (cst, ent))
for sc in (1.0, 73/72, 1.03):
    print('   odds scale %.4f: cost %.6f entropy %.6f' % ((sc,) + model(sc)))
# ---------- 2. actual rational necklaces ----------
def necklace(m, k, rng, scale=73/72):
    assert gcd(m, k) == 1 and 2**k > 3**m
    pos = [(-k*j) % m for j in range(m)]                    # rank at step j, starting at rank 0
    e = [0]*m; info = 0.0; kp = k - m                       # x -> x + c_m ; clock one iff rank >= k' = k - m
    byrank = {r: j for j, r in enumerate(pos)}
    for r in range(m):
        x = r/m; j = byrank[r]
        if r == 0 or (r >= kp and (r - kp) == 0) : continue
        z = scale*2**(-lam*2**x)
        if kp <= r:                                        # source of a clock-one edge; target rank r - kp in [0, c_m)
            t = r - kp
            if t == 0: continue
            y = t/m; v = scale*2**(-lam*2**y); Z = 1 + v + v*z; u = rng.random()
            if u < 1/Z: info += -math.log2(1/Z)
            elif u < (1 + v)/Z: e[byrank[t]] = 1; info += -math.log2(v/Z)
            else: e[byrank[t]] = 1; e[j] = 1; info += -math.log2(v*z/Z)
        elif r >= m - kp:                                  # singleton arc [c_m, 1 - c_m)
            p = z/(1 + z)
            if rng.random() < p: e[j] = 1; info += -math.log2(p)
            else: info += -math.log2(1 - p)
    d = [(k + pos[(j + 1) % m] - pos[j])//m for j in range(m)]
    delta = [d[j] + e[(j + 1) % m] - e[j] for j in range(m)]
    return pos, e, d, delta, info
rng = random.Random(11)
m, k = 15601, 24727
stats = []
for trial in range(40):
    pos, e, d, delta, info = necklace(m, k, rng)
    assert min(delta) >= 1 and sum(delta) == k and set(d) <= {1, 2}
    Dh = sum(2**(pos[j]/m)*(2**e[j] - 1) for j in range(m))/m
    stats.append((Dh, info/m))
print('40 sampled legal words at (m,k)=(15601,24727): Delta_h in [%.5f, %.5f], information per site in [%.5f, %.5f]' % (min(s[0] for s in stats), max(s[0] for s in stats), min(s[1] for s in stats), max(s[1] for s in stats)))
# exact rational cycle for small upper convergents: valuations reproduce, heights = i + m e, positivity, odd/odd
def exact_cycle(m, k, rng):
    pos, e, d, delta, _ = necklace(m, k, rng)
    K = C = 0
    for u in delta: C = 3*C + (1 << K); K += u
    x0 = Fr(C, (1 << k) - 3**m); x = x0; h = 0
    assert x0 > 0 and x0.numerator % 2 == 1 and x0.denominator % 2 == 1
    for j, u in enumerate(delta):
        n = 3*x.numerator + x.denominator; v = (n & -n).bit_length() - 1
        assert v == u and h == pos[j] + m*e[j]
        x = (3*x + 1)/(1 << v); h += m*v - k
    assert x == x0 and h == 0
    return x0.denominator
bs = [exact_cycle(306, 485, rng) for _ in range(20)] + [exact_cycle(41, 65, rng) for _ in range(20)]
print('exact rational cycles rebuilt from 40 sampled words at (306,485) and (41,65): valuations, heights and positivity all verified; reduced denominators have %d..%d bits' % (min(b.bit_length() for b in bs), max(b.bit_length() for b in bs)))
# ---------- 3. total variation ----------
B = 1/math.log(2); I = 2*(B*math.log2(B) - B*(B - 1))
print('I = 2[B log2 B - B(B-1)] = %.10f (claimed .2483493678)' % I)
mp.mp.dps = 40
u = max(abs(mp.mpf(24727)/15601 - mp.log(3, 2)), abs(mp.mpf(24727)/15601 - mp.log(3, 2) - 1/(3*mp.mpf(285820186)*mp.log(2))))
L = 15601; eps = L*u
err = 3/mp.mpf(L) + mp.mpf('3.4')*eps + 2*mp.mpf(L)/(3*285820186) + mp.mpf(1)/16384
print('|k/m - 24727/15601| <= u = %s ; total error 3/L + 3.4 L u + 2L/(3 xmin) + 1/16384 = %s (claimed < .00047) ; upper constant I + err = %s (claimed .24882)' % (mp.nstr(u, 5), mp.nstr(err, 6), mp.nstr(I + err, 7)))
t = mp.mpf(1)/9; w = mp.log(4/(3 - t), 2); Jt = 1 + t - 2*w
quot = (Jt - 1/(4*mp.mpf(L)) - (L - 1)*u/2)/(1 + (1 + t)*(L - 1)/(3*mp.mpf(285820186))/2)
print('J_t = %s (claimed > .17214054) ; certified lower quotient %s (claimed > .172096)' % (mp.nstr(Jt, 10), mp.nstr(quot, 8)))
# numerical quadrature of U_t and the shift formula
xs = (np.arange(10**6) + .5)/10**6; tt = 1/9
Ut = np.minimum((1 - tt)*(np.exp2(xs) - 1), (1 + tt)*(1 - np.exp2(xs - 1)))
print('   quadrature of U_t over [0,1): %.8f' % Ut.mean())
mm = 997; h0 = 1/(mm*(2**(1/mm) - 1)); v = 2**(np.arange(mm)/mm); bad = 0
for r in range(mm):
    lhs = np.mean(np.abs(v - np.roll(v, -r))); rhs = 2*h0*(3 - 2**(r/mm) - 2**(1 - r/mm))
    bad += abs(lhs - rhs) > 1e-12
print('   shift identity mean|v_j - v_(j-s)| = 2 h0 [3 - 2^(r/m) - 2^(1-r/m)] verified for all %d shifts at m=%d: %s ; sup = %.6f <= 2 h0 (3-2 sqrt2) = %.6f' % (mm, mm, bad == 0, max(2*h0*(3 - 2**(r/mm) - 2**(1 - r/mm)) for r in range(mm)), 2*h0*(3 - 2*math.sqrt(2))))
# empirical R on a sampled necklace (m = 15601): solve the periodic recurrence z' = a(z + h/3) in high precision
pos, e, d, delta, _ = necklace(m, k, rng)
mp.mp.dps = 50
a = 3*mp.mpf(2)**(-mp.mpf(k)/m)
hs = [mp.mpf(2)**(mp.mpf(pos[j])/m + e[j]) for j in range(m)]
# z_0 from one lap: z_m = a^m z_0 + sum_j a^(m-j) h_j/3
acc = mp.mpf(0)
for j in range(m): acc = a*(acc + hs[j]/3)
z0 = acc/(1 - a**m); z = z0; TV = mp.mpf(0); zs = []
for j in range(m):
    zn = a*(z + hs[j]/3); TV += abs(zn - z); zs.append(z); z = zn
assert abs(z - z0) < mp.mpf(10)**-20*abs(z0)
hbar = sum(hs)/m; h0m = 1/(m*(mp.mpf(2)**(mp.mpf(1)/m) - 1)); Dh = hbar - h0m
R = 3*TV/(a*m)
print('sampled necklace: hbar=%s Delta_h=%s R = 3 TV/(aM) = %s ; I - 2 Delta = %s <= R <= I + 2 Delta = %s ; .17209 hbar = %s ; zbar*(2^(k/m)-3)/hbar = %s' % (mp.nstr(hbar, 7), mp.nstr(Dh, 6), mp.nstr(R, 7), mp.nstr(I - 2*Dh, 6), mp.nstr(I + 2*Dh, 6), mp.nstr(mp.mpf('.17209')*hbar, 6), mp.nstr(sum(zs)/m*(mp.mpf(2)**(mp.mpf(k)/m) - 3)/hbar, 12)))
# ---------- 4. denominators ----------
def Zu(u): return 1 + u + u**3/(1 - u**4)
def Dpair(u, v): return Zu(v) + u*(Zu(v) - 1) + (Zu(u) - 1 - u)*(Zu(v) - 1 - v)
def site_partition(lam, n=400000, cc=c):
    x = (np.arange(n) + .5)/n; A = np.exp2(-lam*np.exp2(x))
    sing = (x >= cc) & (x < 1 - cc); src = x >= 1 - cc
    tot = np.sum(np.log2(Zu(A[sing])))
    xs = x[src]; As = A[src]; At = np.exp2(-lam*np.exp2(xs + cc - 1))
    return (tot + np.sum(np.log2(Dpair(As, At))))/n
for lam_, name, claim in ((3.0, 'coarse (lambda=3, 1024 bins)', .067654), (95/32, 'refined (lambda=95/32, 32768 bins)', None)):
    P = site_partition(lam_); rho = P + lam_*(1.5 - 1/math.log(2))
    print('%s: continuum per-site log partition %.6f%s ; mark cost at hbar=3/2: %.6f' % (name, P, '' if claim is None else ' (certified < %.6f)' % claim, rho))
rho_c = .239570 + 1/4096
print('coarse, old height 5.132: exponent theta/rho - 5.132 = %.6f (claimed > 1.477122) ; loss 73 + theta(27+rho)/rho = %.1f (claimed < 254)' % (th/rho_c - 5.132, 73 + th*(27 + rho_c)/rho_c))
rho_r = .238987050
print('refined, new height 5.11418: exponent theta/rho - 5.11418 = %.6f (claimed > 1.517821) ; loss 1 + theta(39+rho)/rho = %.1f (claimed < 262)' % (th/rho_r - 5.11418, 1 + th*(39 + rho_r)/rho_r))
rho_s = math.log2(Zu(1/32)) + 5/32 + 1/4096
print('Delta_h <= 1/32: rho = log2 Z(1/32) + 5/32 + 1/4096 = %.6f ; exponent theta/rho - 5.11418 = %.6f (claimed > 2.773915) ; with 5.132: %.6f (claimed > 2.756082)' % (rho_s, th/rho_s - 5.11418, th/rho_s - 5.132))
# loss for the scalar case: log2 M <= 2 + log2(2(l+1)) + rho_raw*l with log2(l+1) <= 13 + l/4096 and l <= (log2 b + 1 + 5.11418 log2 m)/theta + 2
print('   scalar loss: (2+1+13) theta/rho + 1 + 2 theta = %.1f (claimed < 129)' % (16*th/rho_s + 1 + 2*th))
print('small/other ranges: charge .94 gives theta/.94 = %.4f > 1.65 ; m=1: exponent 2/1.22 = %.4f > 1.63' % (th/.94, 2/1.22))
print('   log2 Z(1/4) + 2(1.5 - h0(2)) = %.5f (claimed < .94 - 1/4096 = %.5f)' % (math.log2(Zu(.25)) + 2*(1.5 - (1 + math.sqrt(2))/2), .94 - 1/4096))
# ---------- 5. squared excess ----------
t = .1112; z = 1 + t + t**9/(1 - t**40); z2 = 1 + t*t + t**18/(1 - t**80)
for cm in (c, c - 2e-9):
    cost = (1 - 2*cm)*math.log2(z) + cm*math.log2((z*z + z2)/2) + .067*math.log2(1/t)
print('Q: per-site cost (1-2c) log2 z + c log2[(z^2+z(t^2))/2] + .067 log2(1/t) = %.6f (claimed < .307918) < .3086' % cost)
best = min(((1 - 2*c)*math.log2(1 + s + s**9) + c*math.log2(((1 + s + s**9)**2 + 1 + s*s + s**18)/2) + .067*math.log2(1/s), s) for s in np.arange(.05, .25, .0001))
print('   optimum over t: %.6f at t=%.4f ; largest Q excluded at rate .3086: %.5f' % (best[0], best[1], max(q for q in np.arange(.06, .08, .00001) if min((1 - 2*c)*math.log2(1 + s + s**9) + c*math.log2(((1 + s + s**9)**2 + 1 + s*s + s**18)/2) + q*math.log2(1/s) for s in (.1112, .111, .112, .113, .11)) < .3086)))
