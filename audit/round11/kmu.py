# (K, mu) tables for the eleven-factor profile from MY constants (prof_11.pkl), nothing from the archive.
import mpmath as mp, pickle
mp.mp.dps = 60
d = pickle.load(open('prof_11.pkl', 'rb'))
Uhi, logB, crate, Ecoef = d['U'], d['logB'], d['c'], d['E'] + mp.mpf(10)**-50
ulo = (mp.mpf('-3.980970905507') - mp.mpf(10)**-11, mp.mpf('-3.980970925928') - mp.mpf(10)**-11)   # my two lower intervals
L2E_hi = mp.mpf('1.442695041'); LN2_hi = mp.mpf('.69314718057')
def row(delta, A, inh, E, EU=389, F0=40, off=84, u=None):
    u = min(ulo) if u is None else u
    lim = (1 + delta)*L2E_hi; a0 = A + off*(1 + delta)
    C0 = 7 + a0*(L2E_hi if a0 >= 0 else 1/LN2_hi)
    h = -Uhi - crate - lim; j = logB + crate + lim; s = logB - u
    add = 4 if inh else 1
    return int(mp.ceil(max(1 + C0 + E + j*(C0 + EU + add)/h + j, 3 + F0 + E + s*(C0 + EU + add)/h + s))), max(j/h, s/h - 1), h, C0
print('E (coefficient rounding) =', mp.nstr(Ecoef, 9), ' EU (mine) 366.21 <= 389 used')
print('rows: d, A | K_hom, K_inhom with E=%.5f | same with E=658 and their u=-3.9809709287 | mu' % float(Ecoef))
rows = [(mp.mpf(1)/dd, mp.mpf(A), 'finite d=%d A=%d' % (dd, A)) for dd, A in ((500, 63), (1000, 114), (2000, 229), (4000, 396), (6000, 683), (8000, 827), (6700, -427))]
for dd in (1000, 5000, 20000, 100000, 1000000):
    delta = mp.mpf(1)/dd; rows.append((delta, mp.mpf('1.42620')**2/(4*(delta - mp.mpf('1.93378e-8'))), 'standalone d=%d' % dd))
for delta, A, name in rows:
    k1 = row(delta, A, False, Ecoef, u=ulo[0]); k2 = row(delta, A, True, Ecoef)
    k3 = row(delta, A, False, 658, u=mp.mpf('-3.9809709287')); k4 = row(delta, A, True, 658, u=mp.mpf('-3.9809709287'))
    print('  %-24s %8d %8d | %8d %8d | %s' % (name, k1[0], k2[0], k3[0], k4[0], mp.nstr(k1[1], 11)))
# sensitivity of the headline exponent to each constant (per 1e-9 change)
delta = mp.mpf(10)**-6; A = mp.mpf('1.42620')**2/(4*(delta - mp.mpf('1.93378e-8')))
K, mu, h, C0 = row(delta, A, True, Ecoef)
print('headline inhomogeneous pair: K=%d mu=%s (claimed 3828852, 4.113632); margin of mu below 4.113632: %s' % (K, mp.nstr(mu, 12), mp.nstr(mp.mpf('4.113632') - mu, 4)))
K, mu, h, C0 = row(mp.mpf(10)**-5, mp.mpf('1.42620')**2/(4*(mp.mpf(10)**-5 - mp.mpf('1.93378e-8'))), True, Ecoef)
print('second pair: K=%d mu=%s (claimed 379256, 4.113665); margin %s' % (K, mp.nstr(mu, 12), mp.nstr(mp.mpf('4.113665') - mu, 4)))
print('BLS published exponent 4.116201; improvement %.6f' % (4.116201 - float(mu)))
