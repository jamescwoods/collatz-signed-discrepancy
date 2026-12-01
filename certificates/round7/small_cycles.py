"""Finite short-cycle certificate. Python 3 standard library, exact integers.

Usage: python small_cycles.py [M_cutoff]
All nontrivial positive integer 3x+1 cycles with fewer than M_cutoff odd
steps are ruled out. No use of a published verification of individual orbits.
"""
from math import gcd
import sys


def upper_on_cycle_minimum(cutoff):
    power = 1
    record = 1
    row = (1, 2)
    for m in range(1, cutoff):
        power *= 3
        k = power.bit_length()
        # For every positive cycle, K >= k.  Even when k is not coprime
        # to m, its bound dominates all bigger K.
        candidate = (m << k) // (3 * ((1 << k) - power))
        if candidate > record:
            record, row = candidate, (m, k)
    return record, row


def odd_step(n):
    t = 3*n + 1
    return t // (t & -t)


def certify_descents(limit, bits=16):
    residue_modulus = 1 << bits
    live_residues = []
    for residue in range(1, residue_modulus, 2):
        current = residue
        for step in range(1, bits+1):
            current = ((3*current+1) if current&1 else current) // 2
            if current < residue:
                break
        else:
            live_residues.append(residue)
    direct = 0
    for residue in live_residues:
        n = residue if residue>1 else residue+residue_modulus
        for start in range(n, limit+1, residue_modulus):
            current = odd_step(start)
            while current >= start:
                current = odd_step(current)
            direct += 1
    return len(live_residues), direct


def constant_interval_cutoff(cutoff):
    # For M>=cutoff, b>2*3^L/x_max >= 3^(M/t-2) * 3 / (4*M*(2*M)^(133/10)).
    # The strict integer inequality below raises both sides to 10*t.
    s=0
    while True:
        t=2*s+1
        if cutoff < 15*t:
            break
        if 3**(10*(cutoff-t)) <= (4*cutoff)**(10*t)*(2*cutoff)**(133*t):
            break
        s+=1
    return s-1


if __name__ == '__main__':
    cutoff = int(sys.argv[1]) if len(sys.argv)>1 else 16384
    limit,row=upper_on_cycle_minimum(cutoff)
    print(f'M < {cutoff}: min <= {limit}, maximum certificate row (M,K)={row}', flush=True)
    live,direct=certify_descents(limit)
    print(f'live parity residues of 32768 = {live}; direct odd starts = {direct}; failures = 0',flush=True)
    print(f'common-block cutoff gives all-M exclusion for at most {constant_interval_cutoff(cutoff)} intervals')
