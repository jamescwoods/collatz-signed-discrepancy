// Independent replay of the Round 19 census of rational cycles of the 3x+1 map (auditor's own program).
//
// For every pair (K, M) with gcd(K, M) = 1, M < K <= 2M and K <= KMAX, every composition
// (a_0, ..., a_{M-1}) of K into M positive parts is enumerated: ALL of them, not one representative of each
// rotation class, so that each class is met exactly M times (the words are primitive because gcd(K, M) = 1).
// For each composition the program computes C(w) = sum_k 3^(M-1-k) 2^(d_k) modulo |D|, D = 2^K - 3^M, the
// reduced denominator b = |D| / gcd(C, |D|) of the rational cycle point C/D, and the height range
// max_k H_k - min_k H_k, H_k = M d_k - K k, which is M times the discrepancy span of the class.
//
// Output (one record per line):
//   KM K M sign |D| compositions  n(b<=1) n(b<=10) n(b<=100) n(b<=1000) n(b<=10^4) n(b<=10^5)
//   INT K M a_0 ... a_{M-1}                 a composition with b = 1 (an integer cycle point)
//   ALL K M range:count ...                 histogram of the height range over all compositions
//   SMALL K M range:count ...               the same over the compositions with b <= 1000
// The counts are numbers of compositions; divide by M for numbers of rotation classes.
//
// Build: g++ -O2 -std=c++17 census.cpp -o census        Run: ./census 30
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
typedef unsigned long long u64;
typedef unsigned __int128 u128;
static int K, M;
static u64 absD;
static std::vector<u64> pow3, pow2;      // 3^j mod |D|, 2^d mod |D|
static int a[64];
static u64 total, cnt[6];
static std::vector<u64> histAll, histSmall;
static const u64 BS[6] = {1ULL, 10ULL, 100ULL, 1000ULL, 10000ULL, 100000ULL};

static void leaf(u64 C, long hmin, long hmax) {
    total++;
    u64 g = std::gcd(C, absD);            // gcd(0, |D|) = |D|
    u64 b = absD / g;
    long range = hmax - hmin;
    histAll[range]++;
    if (b <= 100000ULL) {
        for (int i = 0; i < 6; i++) if (b <= BS[i]) cnt[i]++;
        if (b <= 1000ULL) histSmall[range]++;
        if (b == 1) {
            std::printf("INT %d %d", K, M);
            for (int k = 0; k < M; k++) std::printf(" %d", a[k]);
            std::printf("\n");
        }
    }
}

// position k (0-based), d = a_0 + ... + a_{k-1}, C = partial sum modulo |D|, running extremes of H
static void rec(int k, int d, u64 C, long hmin, long hmax) {
    long H = (long)M * d - (long)K * k;
    if (H < hmin) hmin = H;
    if (H > hmax) hmax = H;
    C = (u64)(((u128)pow3[M - 1 - k] * pow2[d] + C) % absD);
    if (k == M - 1) { a[k] = K - d; leaf(C, hmin, hmax); return; }
    int amax = K - d - (M - 1 - k);       // leave at least 1 for each later part
    for (int x = 1; x <= amax; x++) { a[k] = x; rec(k + 1, d + x, C, hmin, hmax); }
}

int main(int argc, char **argv) {
    int KMAX = argc > 1 ? std::atoi(argv[1]) : 30;
    if (KMAX > 40) { std::fprintf(stderr, "KMAX <= 40 (64-bit moduli)\n"); return 2; }
    for (K = 2; K <= KMAX; K++) for (M = (K + 1) / 2; M < K; M++) {
        if (std::gcd(K, M) != 1) continue;
        u128 p2 = (u128)1 << K, p3 = 1;
        for (int i = 0; i < M; i++) p3 *= 3;
        int sign = p2 > p3 ? 1 : -1;
        u128 dd = p2 > p3 ? p2 - p3 : p3 - p2;
        absD = (u64)dd;
        pow3.assign(M + 1, 0); pow2.assign(K + 1, 0);
        pow3[0] = 1 % absD; for (int i = 1; i <= M; i++) pow3[i] = (u64)((u128)pow3[i - 1] * 3 % absD);
        pow2[0] = 1 % absD; for (int i = 1; i <= K; i++) pow2[i] = (u64)((u128)pow2[i - 1] * 2 % absD);
        total = 0; for (int i = 0; i < 6; i++) cnt[i] = 0;
        histAll.assign((size_t)K * M + 1, 0); histSmall.assign((size_t)K * M + 1, 0);
        rec(0, 0, 0, 0, 0);
        std::printf("KM %d %d %d %llu %llu", K, M, sign, absD, total);
        for (int i = 0; i < 6; i++) std::printf(" %llu", cnt[i]);
        std::printf("\nALL %d %d", K, M);
        for (size_t h = 0; h < histAll.size(); h++) if (histAll[h]) std::printf(" %zu:%llu", h, histAll[h]);
        std::printf("\nSMALL %d %d", K, M);
        for (size_t h = 0; h < histSmall.size(); h++) if (histSmall[h]) std::printf(" %zu:%llu", h, histSmall[h]);
        std::printf("\n");
        std::fflush(stdout);
    }
    return 0;
}
