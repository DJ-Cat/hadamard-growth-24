/*
 * equiv: exact equivalence test for Hadamard matrices (signed row and column permutations).
 *
 *   ./equiv A.txt B.txt [tA] [tB]      tA / tB = 1 transposes A / B first
 *
 * Prints EQUIVALENT (with the explicit map re-verified entry by entry against the input) or NOT_EQUIVALENT
 * (exhaustive search finished). Method: normalize B's row 0 to all +1. For each choice of the A row a0 mapped to
 * B row 0 (with row sign +1 w.l.o.g.), the column signs of A are forced. Then B rows 1, 2, ... are mapped to unused
 * A rows with a sign, by depth-first search. A branch survives only if
 *   - the 4-profile row invariant of the A row equals that of the B row, and
 *   - the multiset of column signatures (column invariant, then the entries in the rows mapped so far) is the same
 *     on both sides.
 * When all rows are mapped, the column signatures give the column bijection, and the map is checked in full.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int n;
static int A[32][32], B[32][32];

static int readmat(const char *fn, int M[32][32]) {
    FILE *f = fopen(fn, "r"); if (!f) { perror(fn); exit(1); }
    int r = 0, c = 0, ch;
    while ((ch = fgetc(f)) != EOF) {
        if (ch == '+' || ch == '-') M[r][c++] = ch == '+' ? 1 : -1;
        else if (ch == '\n' && c) { r++; c = 0; }
    }
    if (c) r++;
    fclose(f);
    return r;
}
static void transpose(int M[32][32]) { for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) { int t = M[i][j]; M[i][j] = M[j][i]; M[j][i] = t; } }

/* 4-profile invariant of row r: histogram of |sum_c M[r][c] M[i][c] M[j][c] M[k][c]| over other rows i<j<k */
static void row_inv(int M[32][32], int r, uint32_t *h) {
    memset(h, 0, 33 * sizeof(uint32_t));
    int prod[32][32];
    for (int i = 0; i < n; i++) for (int c = 0; c < n; c++) prod[i][c] = M[r][c] * M[i][c];
    for (int i = 0; i < n; i++) { if (i == r) continue;
        for (int j = i + 1; j < n; j++) { if (j == r) continue;
            for (int k = j + 1; k < n; k++) { if (k == r) continue;
                int s = 0; for (int c = 0; c < n; c++) s += prod[i][c] * M[j][c] * M[k][c];
                h[abs(s)]++; } } }
}
static uint64_t hashinv(const uint32_t *h) { uint64_t x = 1469598103934665603ULL; for (int i = 0; i <= 32; i++) { x ^= h[i]; x *= 1099511628211ULL; } return x; }

static uint64_t rinvA[32], rinvB[32], cinvA[32], cinvB[32];
static int An[32][32], Bn[32][32];   /* normalized: B row 0 all +1; An = A with forced column signs */
static int tA[32];                    /* column signs applied to A for the current a0 */
static int mapA[32], sgn[32], used[32];
static uint64_t sigA[32][32], sigB[32][32]; /* per depth: column signatures */
static long nodes;

static int cmpu(const void *a, const void *b) { uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b; return x < y ? -1 : x > y; }
static int same_multiset(const uint64_t *x, const uint64_t *y) {
    uint64_t a[32], b[32]; memcpy(a, x, n * 8); memcpy(b, y, n * 8);
    qsort(a, n, 8, cmpu); qsort(b, n, 8, cmpu);
    return memcmp(a, b, n * 8) == 0;
}
static inline uint64_t mix(uint64_t s, int bit) { s = (s ^ (uint64_t)(bit + 2)) * 0x9E3779B97F4A7C15ULL; return s ^ (s >> 29); }

static int dfs(int d) {  /* map B row d */
    nodes++;
    if (d == n) return 1;
    for (int r = 0; r < n; r++) {
        if (used[r] || rinvA[r] != rinvB[d]) continue;
        for (int s = -1; s <= 1; s += 2) {
            for (int c = 0; c < n; c++) { sigA[d + 1][c] = mix(sigA[d][c], s * An[r][c] > 0); sigB[d + 1][c] = mix(sigB[d][c], Bn[d][c] > 0); }
            if (!same_multiset(sigA[d + 1], sigB[d + 1])) continue;
            used[r] = 1; mapA[d] = r; sgn[d] = s;
            if (dfs(d + 1)) return 1;
            used[r] = 0;
        }
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s A.txt B.txt [transposeA] [transposeB]\n", argv[0]); return 2; }
    n = readmat(argv[1], A);
    if (readmat(argv[2], B) != n) { printf("NOT_EQUIVALENT (different orders)\n"); return 0; }
    if (argc > 3 && atoi(argv[3])) transpose(A);
    if (argc > 4 && atoi(argv[4])) transpose(B);
    uint32_t h[33];
    for (int r = 0; r < n; r++) { row_inv(A, r, h); rinvA[r] = hashinv(h); row_inv(B, r, h); rinvB[r] = hashinv(h); }
    transpose(A); transpose(B);
    for (int c = 0; c < n; c++) { row_inv(A, c, h); cinvA[c] = hashinv(h); row_inv(B, c, h); cinvB[c] = hashinv(h); }
    transpose(A); transpose(B);
    /* normalize B's row 0 to +1 via column signs */
    int tB[32]; for (int c = 0; c < n; c++) { tB[c] = B[0][c]; for (int r = 0; r < n; r++) Bn[r][c] = B[r][c] * tB[c]; }
    for (int a0 = 0; a0 < n; a0++) {
        if (rinvA[a0] != rinvB[0]) continue;
        for (int c = 0; c < n; c++) { tA[c] = A[a0][c]; for (int r = 0; r < n; r++) An[r][c] = A[r][c] * tA[c]; }
        for (int c = 0; c < n; c++) { sigA[1][c] = mix(cinvA[c], 1); sigB[1][c] = mix(cinvB[c], 1); }
        if (!same_multiset(sigA[1], sigB[1])) { printf("NOT_EQUIVALENT (column invariants differ)\n"); return 0; }
        memset(used, 0, sizeof used); used[a0] = 1; mapA[0] = a0; sgn[0] = 1;
        if (dfs(1)) {
            /* column bijection from the full signatures, then verify every entry against the inputs */
            int sigma[32], taken[32] = {0};
            for (int c = 0; c < n; c++) {
                sigma[c] = -1;
                for (int c2 = 0; c2 < n; c2++) if (!taken[c2] && sigA[n][c] == sigB[n][c2]) { sigma[c] = c2; taken[c2] = 1; break; }
                if (sigma[c] < 0) { printf("ERROR: no column match\n"); return 3; }
            }
            for (int d = 0; d < n; d++) for (int c = 0; c < n; c++)
                if (sgn[d] * tA[c] * A[mapA[d]][c] != tB[sigma[c]] * B[d][sigma[c]]) { printf("ERROR: verification failed\n"); return 3; }
            printf("EQUIVALENT (verified; %ld search nodes)\n", nodes);
            return 0;
        }
    }
    printf("NOT_EQUIVALENT (exhaustive; %ld search nodes)\n", nodes);
    return 0;
}
