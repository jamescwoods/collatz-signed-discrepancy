// My own dynamic programme for grouped 7x+1 time blocks on the rational rotation, with an optional two-active-term price table.
// stdin: L b NL h_1 ... h_NL (prices in 1/1024 bit), then NP and NP lines "u d r price" (two-active extra price above one singleton, level r = 1..NL).
// stdout: sum over phase cells of (cell length)*(block cost) per level.
#include <gmpxx.h>
#include <cstdio>
#include <cstdint>
#include <vector>
#include <map>
#include <algorithm>
#include <iostream>
typedef unsigned long long u64; typedef __int128 i128;
static const u64 DEN = 1000000000000000000ULL;
static const u64 C = 807354922057604107ULL;                    // frac(log2 7), truncated
static const int MAXU = 63, LAG = 10;
static long ceil1024log2(const mpz_class& n) {
    mpz_class p; mpz_pow_ui(p.get_mpz_t(), n.get_mpz_t(), 1024);
    if (p == 1) return 0;
    p -= 1; return (long) mpz_sizeinbase(p.get_mpz_t(), 2);
}
struct Cand { int u; long cost; int occ; int clocks; };
int main() {
    long L, NL; u64 b; std::cin >> L >> b >> NL; std::vector<long> hh(NL); for (auto& h : hh) std::cin >> h;
    long NP; std::cin >> NP;
    std::vector<long> pc((LAG + 1)*(3*LAG + 1)*NL, -1);
    for (long i = 0; i < NP; i++) { long u, d, r, p; std::cin >> u >> d >> r >> p; if (u < 1 || u > LAG || d < 2*u || d > 3*u || r < 1 || r > NL || p < 0) { fprintf(stderr, "bad pair row\n"); return 1; } pc[(u*(3*LAG + 1) + d)*NL + (r - 1)] = p; }
    long hmax = *std::max_element(hh.begin(), hh.end());
    std::vector<u64> cuts; cuts.push_back(DEN);
    { u64 s = 0; for (long t = 0; t <= L; t++) { cuts.push_back(s); cuts.push_back((s + b) % DEN); s = (s + C) % DEN; } }
    std::sort(cuts.begin(), cuts.end()); cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    std::vector<mpz_class> pw(MAXU + 1); pw[0] = 1; for (int u = 1; u <= MAXU; u++) pw[u] = pw[u - 1]*7;
    std::map<std::pair<u64, u64>, std::vector<Cand> > cache;
    std::vector<char> el(L), hi3(L);
    std::vector<long> dp((L + 1)*NL, 0);
    std::vector<i128> acc(NL, 0);
    for (size_t c = 1; c < cuts.size(); c++) {
        u64 len = cuts[c] - cuts[c - 1], p = cuts[c] + cuts[c - 1];
        for (long t = 0; t < L; t++) { el[t] = p < 2*b; hi3[t] = p < 2*C; p = (p + 2*DEN - 2*C) % (2*DEN); }
        u64 me = 0, mh = 0;
        for (long j = 0; j < L; j++) {
            long* cur = &dp[(j + 1)*NL]; long* prev = &dp[j*NL];
            if (!el[j]) { for (long r = 0; r < NL; r++) cur[r] = prev[r]; }
            else {
                auto key = std::make_pair(me, mh); auto it = cache.find(key);
                if (it == cache.end()) {
                    std::vector<Cand> o; mpz_class n = 1; int occ = 0, clocks = 0;
                    for (int u = 1; u <= MAXU; u++) {
                        bool e = (me >> (u - 1)) & 1, h = (mh >> (u - 1)) & 1;
                        n <<= (h ? 3 : 2); clocks += (h ? 3 : 2);
                        if (e) { n += pw[u]; occ++; long w = ceil1024log2(n);
                                 // a merged group can only help if its extra price is below occ singletons, or if a two-active price exists
                                 if (w < occ*hmax || (occ == 1 && u <= LAG)) o.push_back(Cand{u, w, occ, clocks}); }
                    }
                    it = cache.insert(std::make_pair(key, o)).first;
                }
                for (long r = 0; r < NL; r++) cur[r] = prev[r];
                for (auto& o : it->second) {
                    if (o.u > j) break;
                    long* old = &dp[(j - o.u)*NL];
                    const long* pr = (o.occ == 1 && o.u <= LAG) ? &pc[(o.u*(3*LAG + 1) + o.clocks)*NL] : nullptr;
                    for (long r = 0; r < NL; r++) {
                        long z = o.cost; if (pr && pr[r] >= 0 && pr[r] < z) z = pr[r];
                        long v = old[r] + z; if (v < cur[r]) cur[r] = v;
                    }
                }
                for (long r = 0; r < NL; r++) cur[r] += hh[r];
            }
            me = ((me << 1) | (u64) el[j]) & ((1ULL << MAXU) - 1); mh = ((mh << 1) | (u64) hi3[j]) & ((1ULL << MAXU) - 1);
        }
        for (long r = 0; r < NL; r++) acc[r] += (i128) len * dp[L*NL + r];
    }
    for (long r = 0; r < NL; r++) { mpz_class v = (unsigned long) (u64) (acc[r] >> 64); v <<= 64; v += (unsigned long) (u64) acc[r]; std::cout << v << " "; }
    std::cout << "\n"; fprintf(stderr, "cells %zu, distinct windows %zu\n", cuts.size() - 1, cache.size());
}
