# My own subquadratic continued-fraction engine (independent of GMP's private hgcd).
# Every matrix it returns is a product of Euclidean steps [[q,1],[1,0]], q>=1, and is
# validated on the full numbers by the test  c > d >= 0  (which certifies a true CF prefix).
from flint import fmpz
BASE = 700
G = 32
SMALLN = 2*BASE + 2*G + 64
STAT = {'steps': 0, 'maxq': 0, 'undo': 0, 'single': 0}
BIG = {}
BIGMIN = 1 << 20

def base(a, b, s):
    a = int(a); b = int(b)
    m00, m01, m10, m11 = 1, 0, 0, 1; det = 1; tail = []
    lim = 1 << s; steps = 0; mq = STAT['maxq']
    while b >= lim:
        q, r = divmod(a, b)
        a, b = b, r
        m00, m01 = m00*q + m01, m00
        m10, m11 = m10*q + m11, m10
        det = -det; tail.append(q); steps += 1
        if q > mq: mq = q
        if q > BIGMIN: BIG[q] = BIG.get(q, 0) + 1
    STAT['steps'] += steps; STAT['maxq'] = mq
    return [fmpz(m00), fmpz(m01), fmpz(m10), fmpz(m11)], det, tail[-6:], fmpz(a), fmpz(b)

def inv_apply(M, det, a, b):
    m00, m01, m10, m11 = M
    c = m11*a - m01*b; d = m00*b - m10*a
    if det < 0: c, d = -c, -d
    return c, d

def mmul(A, Bm):
    a00, a01, a10, a11 = A; b00, b01, b10, b11 = Bm
    return [a00*b00 + a01*b10, a00*b01 + a01*b11, a10*b00 + a11*b10, a10*b01 + a11*b11]

def step(M, det, tail, a, b):
    q = a // b; r = a - q*b
    m00, m01, m10, m11 = M
    STAT['single'] += 1; STAT['steps'] += 1
    qi = int(q)
    if qi > STAT['maxq']: STAT['maxq'] = qi
    if qi > BIGMIN: BIG[qi] = BIG.get(qi, 0) + 1
    return [m00*q + m01, m00, m10*q + m11, m10], -det, (tail + [qi])[-6:], b, r

def hgcd(a, b, s):
    """a >= b >= 0.  Returns M, det, tail, a', b' with (a,b)^T = M (a',b')^T, det M = det = +-1,
    a' > b' >= 0 and b' < 2^s <= a' (unless b < 2^s already, then the identity)."""
    if b.bit_length() <= s:
        return [fmpz(1), fmpz(0), fmpz(0), fmpz(1)], 1, [], a, b
    if a.bit_length() <= SMALLN:
        return base(a, b, s)
    M = [fmpz(1), fmpz(0), fmpz(0), fmpz(1)]; det = 1; tail = []
    first = True
    while b.bit_length() > s:
        n = a.bit_length(); r = n - s
        r1 = (r + 1)//2 if (first and r > BASE) else r
        first = False
        k = n - (2*r1 + G)
        done = False
        if k > 0:
            a1 = a >> k; b1 = b >> k
            M1, det1, tail1, _, _ = hgcd(a1, b1, a1.bit_length() - r1)
            if tail1:
                c, d = inv_apply(M1, det1, a, b)
                while not (c > d and d >= 0 and c.bit_length() > s):
                    if not tail1: break
                    q = tail1.pop(); STAT['undo'] += 1
                    if q > BIGMIN: BIG[int(q)] = BIG.get(int(q), 0) - 1
                    m00, m01, m10, m11 = M1
                    M1 = [m01, m00 - q*m01, m11, m10 - q*m11]; det1 = -det1
                    c, d = q*c + d, c
                if c > d and d >= 0 and c.bit_length() > s and (M1[1] != 0 or M1[0] != 1 or M1[2] != 0):
                    M = mmul(M, M1); det *= det1; tail = (tail + tail1)[-6:]
                    a, b = c, d; done = True
        if not done:
            M, det, tail, a, b = step(M, det, tail, a, b)
    return M, det, tail, a, b

if __name__ == '__main__':
    # self-test against plain Euclid on random and structured inputs
    import random
    random.seed(11)
    def plain(a, b, s):
        m = [1, 0, 0, 1]; lim = 1 << s
        while b >= lim:
            q, r = divmod(a, b); a, b = b, r
            m = [m[0]*q + m[1], m[0], m[2]*q + m[3], m[2]]
        return m, a, b
    for trial in range(300):
        n = random.choice([200, 1500, 3000, 9000, 40000, 120000])
        a = random.getrandbits(n) | (1 << (n-1)); b = random.getrandbits(n - random.choice([0, 0, 1, 5, 70]))
        if b > a: a, b = b, a
        s = random.randrange(n//8, n)
        M, det, tail, c, d = hgcd(fmpz(a), fmpz(b), s)
        m, c0, d0 = plain(a, b, s)
        assert [int(x) for x in M] == m and int(c) == c0 and int(d) == d0, (trial, n, s)
        assert int(M[0]*M[3] - M[1]*M[2]) == det
    print('hgcd self-test passed', STAT)
