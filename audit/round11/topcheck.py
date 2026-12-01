# Recheck of the top slab certificate with CPython integers only (no GMP, MPFR or FLINT arithmetic).
import sys, time
sys.set_int_max_str_digits(0)
t = time.time()
p, q, pp, qq, a = [int(line, 16) for line in open('top_cert.hex')]
u = 33554432; j = 22674816; b = 2*u + 680
print('loaded; bits p,q,a:', p.bit_length(), q.bit_length(), a.bit_length(), '%.0f s' % (time.time() - t), flush=True)
det = p*qq - pp*q
print('p*q_prev - p_prev*q =', det, '%.0f s' % (time.time() - t), flush=True)
assert abs(det) == 1
assert q > 1 << u and q.bit_length() <= u + 600 and q.bit_length() <= 4*j
lo = q*a - (p << b); hi = lo + q
print('|q*a - p*2^b| bits', abs(lo).bit_length(), '|q*(a+1) - p*2^b| bits', abs(hi).bit_length(), 'allowed <', b - u, '%.0f s' % (time.time() - t), flush=True)
assert abs(lo) << (u + 1) < 1 << b and abs(hi) << (u + 1) < 1 << b
print('top slab certificate holds in pure CPython integer arithmetic')
