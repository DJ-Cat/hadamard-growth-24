#define main gecp_main
#include "../had20/gecp4_v2_slow_eval.c"  /* old eval_mat, for comparison */
#undef main
#include "evalfast.h"
static uint64_t rng = 88172645463325252ULL;
static inline uint64_t xr(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r"); n = 0; int col = 0, ch;
    while ((ch = fgetc(f)) != EOF) { if (ch == '+' || ch == '-') H[n][col++] = ch == '+' ? 1 : -1; else if (ch == '\n' && col) { n++; col = 0; } }
    fclose(f);
    int N = argc > 2 ? atoi(argv[2]) : 200000;
    for (int m = 6; m <= 20; m++) {
        int8_t *Ds = malloc((size_t)N * 32 * 32);
        for (int s = 0; s < N; s++) {
            int rows[32], cols[32]; for (int i = 0; i < n; i++) rows[i] = cols[i] = i;
            for (int i = 0; i < m; i++) { int a = i + xr() % (n - i), t = rows[i]; rows[i] = rows[a]; rows[a] = t; a = i + xr() % (n - i); t = cols[i]; cols[i] = cols[a]; cols[a] = t; }
            for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) Ds[(size_t)s * 1024 + i * 32 + j] = H[rows[i]][cols[j]];
        }
        static uint64_t am1[32][32], am2[32][32]; uint64_t d1, d2; long bad = 0, sing = 0;
        for (int s = 0; s < N; s++) {  /* correctness */
            int a = eval_mat(Ds + (size_t)s * 1024, m, &d1, am1), b = eval_fast(Ds + (size_t)s * 1024, m, &d2, am2);
            if (a != b) { bad++; continue; } if (!a) { sing++; continue; }
            if (d1 != d2 || memcmp(am1, am2, sizeof am1)) bad++;
        }
        double t0 = now_s(); uint64_t acc = 0;
        for (int s = 0; s < N; s++) { eval_mat(Ds + (size_t)s * 1024, m, &d1, am1); acc += d1 + am1[0][0]; }
        double t1 = now_s();
        for (int s = 0; s < N; s++) { eval_fast(Ds + (size_t)s * 1024, m, &d2, am2); acc += d2 + am2[0][0]; }
        double t2 = now_s();
        printf("m=%2d  old %.2f us  new %.2f us  speedup %.2fx   mismatches=%ld singular=%ld (acc %llu)\n", m, 1e6 * (t1 - t0) / N, 1e6 * (t2 - t1) / N, (t1 - t0) / (t2 - t1), bad, sing, (unsigned long long)(acc & 1));
        free(Ds);
    }
}
