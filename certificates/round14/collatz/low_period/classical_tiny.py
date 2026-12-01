"""Minimum bound and classical descent replay extracted from R7 small_cycles.py."""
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


