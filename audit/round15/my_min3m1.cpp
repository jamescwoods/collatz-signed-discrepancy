// My own brute-force minimum test for the odd-to-odd map x -> (3x-1)/2^v: every odd start up to H, no residue sieve.
#include <cstdio>
#include <cstdint>
#include <cstdlib>
typedef unsigned long long u64; typedef unsigned __int128 u128;
int main(int argc, char** argv) {
    u64 H = strtoull(argv[1], 0, 10); int maxsteps = 0; u64 argsteps = 0; u128 maxval = 0; u64 argval = 0; u64 minima = 0, total = 0, big = 0;
    for (u64 n = 1; n <= H; n += 2) {
        u128 x = n; int steps = 0; bool isMin = false;
        while (true) {
            x = 3*x - 1; x >>= __builtin_ctzll((u64) x); steps++;          // low 64 bits are nonzero for these sizes
            if (x > maxval) { maxval = x; argval = n; }
            if (x < n) break;
            if (x == n) { isMin = true; break; }
            if (steps > 100000) { printf("NO DESCENT for %llu\n", n); return 1; }
        }
        if (x >> 63) big++;
        if (isMin) { printf("cycle minimum %llu (returns after %d odd steps)\n", n, steps); minima++; }
        if (steps > maxsteps && !isMin) { maxsteps = steps; argsteps = n; }
        total++;
    }
    printf("odd starts tested %llu up to %llu; cycle minima found %llu; longest descent %d odd steps at start %llu; largest odd value reached %llu%018llu at start %llu\n",
           total, H, minima, maxsteps, argsteps, (u64)(maxval / 1000000000000000000ULL), (u64)(maxval % 1000000000000000000ULL), argval);
}
