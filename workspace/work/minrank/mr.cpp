// MinRank annealer for alternating GF(2) matrices (n <= 64), coset M0 + span(kernel).
//   mr INSTANCE MODE SECONDS SEED [opts]
// MODE funnel : restart from random coset points, record first time each rank is reached.
// MODE improve: start at M0, try to go below rank0. Prints any rank < rank0 found (rows).
// opts: T_LO T_HI WALK  (temperatures, plateau walk length before reset to best)
//       MOVE  0 = kernel basis vectors (public), 1 = also low-rank kernel pool
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;
typedef uint64_t u64;
static int n, d, r0;
static vector<u64> M0;
static vector<vector<u64>> K;

static inline int rk(const u64* a0) {
    u64 a[64];
    memcpy(a, a0, n * 8);
    int r = 0;
    for (int i = 0; i < n; i++) {
        u64 x = a[i];
        if (!x) continue;
        // pivot = lowest bit of x; eliminate from later rows
        u64 p = x & -x;
        r++;
        for (int j = i + 1; j < n; j++)
            if (a[j] & p) a[j] ^= x;
    }
    return r;
}

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage\n"); return 2; }
    ifstream f(argv[1]);
    string mode = argv[2];
    double secs = atof(argv[3]);
    u64 seed = strtoull(argv[4], 0, 10);
    double tlo = argc > 5 ? atof(argv[5]) : 0.18, thi = argc > 6 ? atof(argv[6]) : 0.65;
    int walk = argc > 7 ? atoi(argv[7]) : 1200;
    int movemode = argc > 8 ? atoi(argv[8]) : 0;
    f >> n >> d >> r0;
    M0.resize(n);
    for (auto& x : M0) f >> x;
    K.assign(d, vector<u64>(n));
    for (auto& row : K) for (auto& x : row) f >> x;
    mt19937_64 rng(seed);
    // optional low-rank pool: random sums of 2 kernel vectors with small rank
    vector<vector<u64>> pool = K;
    if (movemode == 1) {
        vector<pair<int, vector<u64>>> cand;
        vector<u64> t(n);
        for (int it = 0; it < 200000; it++) {
            int a = rng() % d, b = rng() % d, c = rng() % d;
            for (int i = 0; i < n; i++) t[i] = K[a][i] ^ K[b][i] ^ ((it & 1) ? K[c][i] : 0);
            int r = rk(t.data());
            cand.push_back({r, t});
        }
        sort(cand.begin(), cand.end(), [](auto& x, auto& y) { return x.first < y.first; });
        for (int i = 0; i < 2000 && i < (int)cand.size(); i++) pool.push_back(cand[i].second);
        fprintf(stderr, "pool: min rank %d, 2000th %d\n", cand[0].first, cand[min(1999, (int)cand.size() - 1)].first);
    }
    int P = pool.size();
    auto t0 = chrono::steady_clock::now();
    auto el = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    vector<u64> cur(n), nxt(n), best(n);
    u64 attempts = 0;
    if (mode == "funnel") {
        int run = 0;
        while (el() < secs) {
            run++;
            for (int i = 0; i < n; i++) cur[i] = M0[i];
            for (int k = 0; k < d; k++) if (rng() & 1) for (int i = 0; i < n; i++) cur[i] ^= K[k][i];
            int rank = rk(cur.data()), br = rank;
            best = cur;
            double tstart = el();
            vector<double> reach(n + 2, -1);
            reach[br] = 0;
            int step = 0;
            double last_improve = el();
            while (el() < secs && el() - last_improve < secs / 4) {
                if (step == walk) { step = 0; cur = best; rank = br; }
                nxt = cur;
                int m = 1;
                u64 z = rng();
                if ((z & 15) == 0) m = 2;
                if (((z >> 8) & 255) == 0) m = 4;
                for (int q = 0; q < m; q++) { auto& k = pool[rng() % P]; for (int i = 0; i < n; i++) nxt[i] ^= k[i]; }
                int nr = rk(nxt.data());
                attempts++;
                double temp = (step % 300) < 220 ? tlo : thi;
                if (nr <= rank || (double)(rng() >> 11) * 0x1.0p-53 < exp((rank - nr) / temp)) { cur = nxt; rank = nr; }
                if (nr < br) {
                    br = nr; best = nxt; last_improve = el();
                    for (int q = nr; q < (int)reach.size(); q++) if (reach[q] < 0) reach[q] = el() - tstart;
                }
                step++;
            }
            printf("run %d best %d attempts %llu times:", run, br, (unsigned long long)attempts);
            for (int q = 6; q <= 20; q += 2) printf(" r%d=%.2f", q, reach[q]);
            printf("\n");
            fflush(stdout);
        }
    } else {
        cur = M0; best = M0;
        int rank = rk(cur.data()), br = rank;
        int step = 0;
        while (el() < secs) {
            if (step == walk) { step = 0; cur = best; rank = br; }
            nxt = cur;
            int m = 1;
            u64 z = rng();
            if ((z & 15) == 0) m = 2;
            if (((z >> 8) & 255) == 0) m = 4;
            for (int q = 0; q < m; q++) { auto& k = pool[rng() % P]; for (int i = 0; i < n; i++) nxt[i] ^= k[i]; }
            int nr = rk(nxt.data());
            attempts++;
            double temp = (step % 300) < 220 ? tlo : thi;
            if (nr <= rank || (double)(rng() >> 11) * 0x1.0p-53 < exp((rank - nr) / temp)) { cur = nxt; rank = nr; }
            if (nr < br) {
                br = nr; best = nxt;
                printf("FOUND rank %d at %.1fs attempts %llu\n", nr, el(), (unsigned long long)attempts);
                for (int i = 0; i < n; i++) printf("%llu ", (unsigned long long)best[i]);
                printf("\n");
                fflush(stdout);
            }
            step++;
        }
        printf("done best %d attempts %llu (%.2f M/s)\n", br, (unsigned long long)attempts, attempts / el() / 1e6);
    }
    return 0;
}
