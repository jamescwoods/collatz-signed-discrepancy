// My own dynamic programme for grouped 5x+1 time blocks on the rational rotation (independent of the archive's groups.cpp).
// stdin: L b h_2 ... h_15  (prices in 1/1024 bit).  stdout: sum over phase cells of (cell length) * (block cost), levels 2..15.
#include <gmpxx.h>
#include <cstdio>
#include <cstdint>
#include <vector>
#include <map>
#include <algorithm>
#include <iostream>
typedef unsigned long long u64; typedef __int128 i128;
static const u64 DEN = 1000000000000000000ULL, C = 321928094887362347ULL;
static const int MAXU = 63, NL = 14;
static long ceil1024log2(const mpz_class& n) {            // smallest k with 2^k >= n^1024
    mpz_class p; mpz_pow_ui(p.get_mpz_t(), n.get_mpz_t(), 1024);
    if (p == 1) return 0;
    p -= 1; return (long) mpz_sizeinbase(p.get_mpz_t(), 2);
}
int main() {
    long L; u64 b; std::cin >> L >> b; long hh[NL]; for (int r = 0; r < NL; r++) std::cin >> hh[r];
    std::vector<u64> cuts; cuts.push_back(DEN);
    { u64 s = 0; for (long t = 0; t <= L; t++) { cuts.push_back(s); cuts.push_back((s + b) % DEN); s = (s + C) % DEN; } }
    std::sort(cuts.begin(), cuts.end()); cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    std::vector<mpz_class> p5(MAXU + 1); p5[0] = 1; for (int u = 1; u <= MAXU; u++) p5[u] = p5[u - 1]*5;
    std::map<std::pair<u64, u64>, std::vector<std::pair<int, long> > > cache;   // (eligible mask, clock-3 mask) -> options (u, cost)
    std::vector<char> el(L), hi3(L);
    std::vector<std::vector<long> > dp(L + 1, std::vector<long>(NL, 0));
    i128 acc[NL]; for (int r = 0; r < NL; r++) acc[r] = 0;
    long ncell = 0; size_t maxopts = 0;
    for (size_t c = 1; c < cuts.size(); c++) {
        u64 len = cuts[c] - cuts[c - 1], p = cuts[c] + cuts[c - 1]; ncell++;
        for (long t = 0; t < L; t++) { el[t] = p < 2*b; hi3[t] = p < 2*C; p = (p + 2*DEN - 2*C) % (2*DEN); }
        u64 me = 0, mh = 0;                                                     // bit (u-1): step j-u
        for (long j = 0; j < L; j++) {
            if (!el[j]) dp[j + 1] = dp[j];
            else {
                auto key = std::make_pair(me, mh); auto it = cache.find(key);
                if (it == cache.end()) {
                    std::vector<std::pair<int, long> > o; mpz_class n = 1;
                    for (int u = 1; u <= MAXU; u++) {
                        bool e = (me >> (u - 1)) & 1, h = (mh >> (u - 1)) & 1;
                        n <<= (h ? 3 : 2);
                        if (e) { n += p5[u]; o.push_back(std::make_pair(u, ceil1024log2(n))); }
                    }
                    it = cache.insert(std::make_pair(key, o)).first; maxopts = std::max(maxopts, o.size());
                }
                for (int r = 0; r < NL; r++) {
                    long best = dp[j][r];
                    for (auto& o : it->second) { if (o.first > j) break; long v = dp[j - o.first][r] + o.second; if (v < best) best = v; }
                    dp[j + 1][r] = best + hh[r];
                }
            }
            me = ((me << 1) | (u64) el[j]) & ((1ULL << MAXU) - 1); mh = ((mh << 1) | (u64) hi3[j]) & ((1ULL << MAXU) - 1);
        }
        for (int r = 0; r < NL; r++) acc[r] += (i128) len * dp[L][r];
    }
    for (int r = 0; r < NL; r++) { mpz_class v = (unsigned long) (u64) (acc[r] >> 64); v <<= 64; v += (unsigned long) (u64) acc[r]; std::cout << v << " "; }
    std::cout << "\n"; fprintf(stderr, "cells %ld, distinct windows %zu, most options %zu\n", ncell, cache.size(), maxopts);
}
