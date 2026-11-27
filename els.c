/* els.c - search for counterexamples to the conjecture of Erdos, Lacampagne and Selfridge (1993):
 *
 *     for N >= 2k, the least prime factor of C(N, k) is at most max(N/k, 29).
 *
 * By Kummer's theorem a prime p does not divide C(N, k) iff adding k and m = N - k in base p produces
 * no carry, i.e. every base-p digit of k plus the corresponding digit of m is at most p - 1.
 *
 * A counterexample is a pair (N, k), N >= 2k, such that no prime p <= max(N/k, 29) divides C(N, k).
 *
 * Mode 1 (N < R*k, default R = 31): for every k in [K0, K1) enumerate the m in [k, (R-1)k) that have no
 * binary carry with k (m & k == 0), and test the odd primes up to max(29, floor(N/k)) in increasing
 * order.  The program counts how many pairs survive the first j primes (j = 1..), prints the pairs that
 * survive at least NEAR primes, and prints every pair that survives all of them (COUNTEREXAMPLE).
 *
 * Usage: ./els K0 K1 [R] [NEAR] [threads] [BOUND]      (BOUND replaces 29; default 29; R <= 200;
 *                                                       threads = 0 uses all threads)
 * The list of the note (least prime factor > max(N/k, 13)) is the output of
 *     ./els 2 1048576 200 99 0 13
 * Build: gcc -O2 -march=native -fopenmp -o els els.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>

typedef uint64_t u64;

#define NPR 46
static const int PR[NPR] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
                            101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199};

/* no carry when adding k and m in base p ? */
static inline int nocarry(u64 k, u64 m, int p) {
    while (k) {
        if ((int)(k % p) + (int)(m % p) >= p) return 0;
        k /= p; m /= p;
    }
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s K0 K1 [R] [NEAR] [threads] [BOUND]\n", argv[0]); return 2; }
    u64 K0 = strtoull(argv[1], NULL, 10), K1 = strtoull(argv[2], NULL, 10);
    int R = argc > 3 ? atoi(argv[3]) : 31;
    int NEAR = argc > 4 ? atoi(argv[4]) : 9;
    int threads = argc > 5 ? atoi(argv[5]) : omp_get_max_threads();
    int BOUND = argc > 6 ? atoi(argv[6]) : 29;
    if (K0 < 2) K0 = 2;
    if (R > 200) R = 200;
    if (threads < 1) threads = omp_get_max_threads();   /* 0 = all threads */
    u64 hist[NPR + 1]; memset(hist, 0, sizeof hist);
    u64 pairs = 0, found = 0;
    double t0 = omp_get_wtime();
    #pragma omp parallel for schedule(dynamic, 256) num_threads(threads) reduction(+:pairs, found)
    for (u64 k = K0; k < K1; k++) {
        u64 lh[NPR + 1]; memset(lh, 0, sizeof lh);
        u64 mhi = (u64)(R - 1) * k;                 /* m < (R-1) k  <=>  N < R k */
        u64 m = k;                                  /* N >= 2k */
        while (m & k) { u64 b = (m & k) & (0 - (m & k)); m = (m | (b - 1)) + 1; }
        for (; m < mhi; m = ((m | k) + 1) & ~k) {
            pairs++;
            u64 N = m + k;
            int q = (int)(N / k);                   /* primes up to max(29, q) must not divide */
            int lim = q > BOUND ? q : BOUND;
            int j = 1, ok = 1;                      /* the prime 2 is passed */
            for (; j < NPR && PR[j] <= lim; j++) if (!nocarry(k, m, PR[j])) { ok = 0; break; }
            lh[j < NPR ? j : NPR]++;
            if (ok) {
                found++;
                #pragma omp critical
                { printf("COUNTEREXAMPLE N=%llu k=%llu N/k=%.3f\n", (unsigned long long)N, (unsigned long long)k, (double)N / (double)k); fflush(stdout); }
            } else if (j >= NEAR) {
                #pragma omp critical
                { printf("NEAR N=%llu k=%llu passes %d primes, fails at %d (N/k=%.2f)\n", (unsigned long long)N, (unsigned long long)k, j, PR[j], (double)N / (double)k); }
            }
        }
        #pragma omp critical
        for (int i = 0; i <= NPR; i++) hist[i] += lh[i];
    }
    printf("DONE bound max(N/k, %d): k in [%llu, %llu), N in [2k, %dk): %llu pairs without a binary carry, %llu counterexamples, %.1fs\n",
           BOUND, (unsigned long long)K0, (unsigned long long)K1, R, (unsigned long long)pairs, (unsigned long long)found, omp_get_wtime() - t0);
    printf("pairs by the number of leading primes (2, 3, 5, ...) that do not divide C(N,k):");
    for (int i = 1; i <= NPR; i++) if (hist[i]) printf(" %d:%llu", i, (unsigned long long)hist[i]);
    printf("\n");
    return 0;
}
