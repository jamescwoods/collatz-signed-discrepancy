# Reproduce floor(2^B log2 3) with MPFR through ctypes (no headers needed). My own driver, their library call.
import ctypes, sys, time, hashlib
from ctypes import byref, c_long, c_ulong, c_int, c_void_p, c_size_t
mpfr = ctypes.CDLL('/lib/x86_64-linux-gnu/libmpfr.so.6')
gmp = ctypes.CDLL('/lib/x86_64-linux-gnu/libgmp.so.10')
class mpfr_t(ctypes.Structure):
    _fields_=[('prec',c_long),('sign',c_int),('exp',c_long),('d',c_void_p)]
class mpz_t(ctypes.Structure):
    _fields_=[('alloc',c_int),('size',c_int),('d',c_void_p)]
mpfr.mpfr_get_version.restype = ctypes.c_char_p
print('MPFR', mpfr.mpfr_get_version().decode(), 'GMP', ctypes.c_char_p.in_dll(gmp,'__gmp_version').value.decode())
def lower(top, extra=1024):
    B = 2*top + extra
    x = mpfr_t(); y = mpfr_t()
    mpfr.mpfr_init2(byref(x), c_long(B+1)); mpfr.mpfr_init2(byref(y), c_long(64))
    mpfr.mpfr_set_ui(byref(y), c_ulong(3), 3)
    mpfr.mpfr_log2.restype = c_int
    inex = mpfr.mpfr_log2(byref(x), byref(y), 3)      # MPFR_RNDD = 3
    z = mpz_t(); gmp.__gmpz_init(byref(z))
    mpfr.mpfr_get_z_2exp.restype = c_long
    e = mpfr.mpfr_get_z_2exp(byref(z), byref(x))
    gmp.__gmpz_sizeinbase.restype = c_size_t
    nb = (gmp.__gmpz_sizeinbase(byref(z), 2) + 7)//8
    buf = ctypes.create_string_buffer(nb); cnt = c_size_t()
    gmp.__gmpz_export(buf, byref(cnt), 1, 1, 1, c_size_t(0), byref(z))
    v = int.from_bytes(buf.raw[:cnt.value], 'big')
    assert e == -B and inex < 0, (e, inex)
    return B, v
if __name__ == '__main__':
    top = int(sys.argv[1]); t = time.time()
    B, v = lower(top)
    print('top', top, 'B', B, 'bits', v.bit_length(), 'seconds %.1f' % (time.time()-t))
    raw = v.to_bytes((v.bit_length()+7)//8, 'big')
    print('sha256', hashlib.sha256(raw).hexdigest())
    if len(sys.argv) > 2:
        open(sys.argv[2], 'wb').write(raw)
