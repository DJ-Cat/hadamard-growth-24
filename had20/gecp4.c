/*
 * gecp2: memory-optimized exhaustive GECP tie-tree search for a Hadamard matrix H (n <= 32).
 *
 * Math (same as gecp_tree.c): after eliminating rows R / cols C, the Schur complement is
 * S = n * D^{-T} with D = H[R^c, C^c]. So |S_ij| = n |minor_ij(D)| / |det D|; complete pivoting
 * picks (i,j) maximizing |minor_ij(D)|. The entire future depends only on D, and only on D's
 * class under row/col permutations and row/col sign changes.
 *
 * Memory optimizations vs gecp_tree.c:
 *  1. No edge storage: children are deduplicated on insertion into range-partitioned open-addressing
 *     hash sets holding 32-bit offsets (key - partition base).
 *  2. States are keyed by colex rank: key = rank(R) * C(n,k) + rank(C) (universe C(n,k)^2).
 *  3. Finished levels are stored as sorted, delta + varint compressed blocks (~1-3 bytes/state).
 *  4. Late levels (remaining block order m <= M0, M0 <= 7): states are merged by an exact canonical
 *     form of D under signed row/col permutations (sign-normalize against each pivot pair (r,c) with
 *     minimal core weight, minimize over column permutations of the core with rows sorted).
 *     Correctness: canonical D' is equivalent to D, and equivalent blocks have identical subtrees.
 *
 * Exact arithmetic: det/adj modulo p = 2^61-1 with symmetric lift; valid while the Hadamard bound
 * n^(n/2) < p/2, i.e. n <= 24 (checked at startup).
 *
 * usage: gecp2 matrix.txt [M0=6] [maxlevel=n] [rss_limit_GB=12]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include <time.h>
#include <sys/resource.h>
#include <mach/mach.h>
#include <dispatch/dispatch.h>
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>

typedef unsigned __int128 u128;
static const uint64_t P61 = (1ULL << 61) - 1;
static inline uint64_t mulmod(uint64_t a, uint64_t b) {
    u128 z = (u128)a * b;
    uint64_t r = (uint64_t)(z & P61) + (uint64_t)(z >> 61);
    r = (r & P61) + (r >> 61);
    if (r >= P61) r -= P61;
    return r;
}
static inline uint64_t submod(uint64_t a, uint64_t b) { return a >= b ? a - b : a + P61 - b; }
static uint64_t powmod(uint64_t a, uint64_t e) { uint64_t r = 1; while (e) { if (e & 1) r = mulmod(r, a); a = mulmod(a, a); e >>= 1; } return r; }
static inline uint64_t tomod(int64_t x) { return x >= 0 ? (uint64_t)x : P61 - (uint64_t)(-x); }
static inline int64_t lift(uint64_t r) { return r > P61 / 2 ? -(int64_t)(P61 - r) : (int64_t)r; }
static uint64_t gcd64(uint64_t a, uint64_t b) { while (b) { uint64_t t = a % b; a = b; b = t; } return a; }

static int n, M0 = 6;
static int8_t H[32][32];
static uint64_t BIN[34][34];

/* ---------------- determinant / adjugate of an m x m +-1 matrix (row stride 32) ---------------- */
static int eval_mat(const int8_t *D, int m, uint64_t *absdet, uint64_t absminor[32][32]) {
    uint64_t A[32][64];
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) A[i][j] = tomod(D[i * 32 + j]);
        for (int j = 0; j < m; j++) A[i][m + j] = (i == j);
    }
    uint64_t det = 1; int sign = 1;
    for (int c = 0; c < m; c++) {
        int piv = -1;
        for (int r = c; r < m; r++) if (A[r][c]) { piv = r; break; }
        if (piv < 0) return 0;
        if (piv != c) { for (int j = 0; j < 2 * m; j++) { uint64_t t = A[c][j]; A[c][j] = A[piv][j]; A[piv][j] = t; } sign = -sign; }
        uint64_t pv = A[c][c];
        det = mulmod(det, pv);
        uint64_t ipv = powmod(pv, P61 - 2);
        for (int j = c; j < 2 * m; j++) A[c][j] = mulmod(A[c][j], ipv);
        for (int r = 0; r < m; r++) {
            if (r == c || !A[r][c]) continue;
            uint64_t f = A[r][c];
            for (int j = c; j < 2 * m; j++) A[r][j] = submod(A[r][j], mulmod(f, A[c][j]));
        }
    }
    if (sign < 0) det = submod(0, det);
    int64_t sd = lift(det);
    *absdet = (uint64_t)(sd < 0 ? -sd : sd);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) { int64_t a = lift(mulmod(det, A[j][m + i])); absminor[i][j] = (uint64_t)(a < 0 ? -a : a); }
    return 1;
}

/* Faster exact det/adjugate mod 2^61-1: in-place Gauss-Jordan inversion (m^3 instead of 1.5 m^3 mulmods),
 * extended-Euclid inverse instead of Fermat powmod, trivial inverse for pivots +-1. Same outputs as eval_mat. */
static inline uint64_t invmod_euclid(uint64_t a) {
    int64_t t = 0, nt = 1; int64_t r = (int64_t)P61, nr = (int64_t)a;
    while (nr) { int64_t q = r / nr, tmp;
        tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp; }
    return t < 0 ? (uint64_t)(t + (int64_t)P61) : (uint64_t)t;
}
static int eval_fast(const int8_t *D, int m, uint64_t *absdet, uint64_t absminor[32][32]) {
    uint64_t A[32][32]; int sw[32];
    for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) A[i][j] = tomod(D[i * 32 + j]);
    uint64_t det = 1; int sign = 1;
    for (int k = 0; k < m; k++) {
        int piv = -1;
        for (int r = k; r < m; r++) if (A[r][k]) { piv = r; break; }
        if (piv < 0) return 0;
        sw[k] = piv;
        if (piv != k) { for (int j = 0; j < m; j++) { uint64_t t = A[k][j]; A[k][j] = A[piv][j]; A[piv][j] = t; } sign = -sign; }
        uint64_t pv = A[k][k];
        det = mulmod(det, pv);
        uint64_t ipv = pv == 1 ? 1 : (pv == P61 - 1 ? P61 - 1 : invmod_euclid(pv));
        A[k][k] = 1;
        if (ipv != 1) for (int j = 0; j < m; j++) A[k][j] = mulmod(A[k][j], ipv);
        for (int r = 0; r < m; r++) {
            if (r == k) continue;
            uint64_t f = A[r][k];
            if (!f) continue;
            A[r][k] = 0;
            for (int j = 0; j < m; j++) A[r][j] = submod(A[r][j], mulmod(f, A[k][j]));
        }
    }
    /* A = (P D)^{-1} = D^{-1} P^T: undo the row swaps as column swaps, in reverse order */
    for (int k = m - 1; k >= 0; k--) if (sw[k] != k) for (int i = 0; i < m; i++) { uint64_t t = A[i][k]; A[i][k] = A[i][sw[k]]; A[i][sw[k]] = t; }
    if (sign < 0) det = submod(0, det);
    int64_t sd = lift(det);
    *absdet = (uint64_t)(sd < 0 ? -sd : sd);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) { int64_t a = lift(mulmod(det, A[j][i])); absminor[i][j] = (uint64_t)(a < 0 ? -a : a); }
    return 1;
}

/* ---------------- colex ranking of k-subsets (bitmasks) ---------------- */
static inline uint64_t rank_mask(uint32_t mask) {
    uint64_t r = 0; int i = 0;
    while (mask) { int b = __builtin_ctz(mask); r += BIN[b][i + 1]; i++; mask &= mask - 1; }
    return r;
}
static inline uint32_t unrank_mask(uint64_t r, int k) {
    uint32_t mask = 0; int b = n - 1;
    for (int i = k; i >= 1; i--) { while (BIN[b][i] > r) b--; mask |= 1u << b; r -= BIN[b][i]; b--; }
    return mask;
}

/* ---------------- exact canonical form for m <= 7 (core order c = m-1 <= 6) ---------------- */
static int NPERM[8];
static uint8_t *PERMTAB[8]; /* PERMTAB[c][p*64 + v] = v with columns permuted by perm p */
static void init_perms(void) {
    for (int c = 1; c <= 6; c++) {
        int f = 1; for (int i = 2; i <= c; i++) f *= i;
        NPERM[c] = f;
        PERMTAB[c] = malloc((size_t)f * 64);
        int perm[6]; for (int i = 0; i < c; i++) perm[i] = i;
        /* enumerate permutations in lexicographic order */
        for (int p = 0; p < f; p++) {
            for (int v = 0; v < (1 << c); v++) {
                int w = 0; for (int t = 0; t < c; t++) if ((v >> perm[t]) & 1) w |= 1 << t;
                PERMTAB[c][p * 64 + v] = (uint8_t)w;
            }
            /* next permutation */
            int i = c - 2; while (i >= 0 && perm[i] > perm[i + 1]) i--;
            if (i < 0) break;
            int j = c - 1; while (perm[j] < perm[i]) j--;
            int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
            for (int a = i + 1, b = c - 1; a < b; a++, b--) { t = perm[a]; perm[a] = perm[b]; perm[b] = t; }
        }
    }
}
static uint8_t *PERMS[8]; /* PERMS[c][p*6 + t] = old column placed at new position t */
static void init_perm_lists(void) {
    for (int c = 1; c <= 6; c++) {
        PERMS[c] = malloc((size_t)NPERM[c] * 6);
        int perm[6]; for (int i = 0; i < c; i++) perm[i] = i;
        for (int p = 0; p < NPERM[c]; p++) {
            for (int t = 0; t < c; t++) PERMS[c][p * 6 + t] = (uint8_t)perm[t];
            int i = c - 2; while (i >= 0 && perm[i] > perm[i + 1]) i--;
            if (i < 0) break;
            int j = c - 1; while (perm[j] < perm[i]) j--;
            int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
            for (int a = i + 1, b = c - 1; a < b; a++, b--) { t = perm[a]; perm[a] = perm[b]; perm[b] = t; }
        }
    }
}
static inline void sort_small(uint8_t *x, int c) { for (int i = 1; i < c; i++) { uint8_t v = x[i]; int k = i; while (k > 0 && x[k - 1] > v) { x[k] = x[k - 1]; k--; } x[k] = v; } }
/* Exact canonical form under signed row/col permutations, m <= 7.
 * For each pivot pair (r,q): sign-normalize so row r and column q are all +1; the remaining (m-1)x(m-1)
 * core (bit = -1 entry) is then determined up to row/col permutations. Candidate pairs are restricted to
 * those minimizing an equivalence-invariant signature (core weight, sorted row weights, sorted column
 * weights); column orders are restricted to those with nondecreasing column weight (an invariant rule);
 * rows are sorted. The minimum packed key over all remaining choices is a class invariant. */
static uint64_t canon(const int8_t *D, int m) {
    if (m <= 1) return 0;
    int c = m - 1;
    uint8_t core[8][8][6]; uint64_t sig[8][8]; uint64_t minsig = UINT64_MAX;
    for (int r = 0; r < m; r++) for (int q = 0; q < m; q++) {
        int a = 0, s = D[r * 32 + q], tot = 0;
        uint8_t rw[6], cw[6] = {0, 0, 0, 0, 0, 0};
        for (int i = 0; i < m; i++) { if (i == r) continue; int si = D[i * 32 + q] * s, v = 0, t = 0;
            for (int j = 0; j < m; j++) { if (j == q) continue; if (D[i * 32 + j] * D[r * 32 + j] * si < 0) { v |= 1 << t; cw[t]++; } t++; }
            core[r][q][a] = (uint8_t)v; rw[a] = (uint8_t)__builtin_popcount(v); tot += rw[a]; a++; }
        sort_small(rw, c); sort_small(cw, c);
        uint64_t sg = (uint64_t)tot;
        for (int i = 0; i < c; i++) sg = (sg << 3) | rw[i];
        for (int i = 0; i < c; i++) sg = (sg << 3) | cw[i];
        sig[r][q] = sg; if (sg < minsig) minsig = sg;
    }
    uint64_t best = UINT64_MAX;
    const uint8_t *PT = PERMTAB[c], *PL = PERMS[c];
    int np = NPERM[c];
    for (int r = 0; r < m; r++) for (int q = 0; q < m; q++) {
        if (sig[r][q] != minsig) continue;
        const uint8_t *rowv = core[r][q];
        uint8_t cw[6] = {0, 0, 0, 0, 0, 0};
        for (int i = 0; i < c; i++) for (int t = 0; t < c; t++) cw[t] += (rowv[i] >> t) & 1;
        for (int p = 0; p < np; p++) {
            const uint8_t *pl = PL + p * 6;
            int ok = 1; for (int t = 1; t < c; t++) if (cw[pl[t - 1]] > cw[pl[t]]) { ok = 0; break; }
            if (!ok) continue;
            const uint8_t *T = PT + p * 64;
            uint8_t sv[6];
            for (int i = 0; i < c; i++) { uint8_t x = T[rowv[i]]; int k = i; while (k > 0 && sv[k - 1] > x) { sv[k] = sv[k - 1]; k--; } sv[k] = x; }
            uint64_t key = 0; for (int i = 0; i < c; i++) key = (key << c) | sv[i];
            if (key < best) best = key;
        }
    }
    return best;
}

/* Memoized canon for m <= 6: sign-normalize D so its first row and column are +1 (a signed equivalence, so the
 * canonical form is unchanged), index a lazily filled table by the (m-1)^2-bit core, store canon key + 1 (0 = empty). */
static uint32_t *CTAB[7];
static uint64_t canon_fast(const int8_t *D, int m) {
    if (m <= 1 || m > 6) return canon(D, m);
    int8_t N[32 * 32]; uint32_t idx = 0; int d00 = D[0];
    for (int i = 0; i < m; i++) { int si = D[i * 32] * d00;
        for (int j = 0; j < m; j++) { int v = D[i * 32 + j] * si * D[j]; N[i * 32 + j] = (int8_t)v; if (i && j) idx = (idx << 1) | (v < 0); } }
    uint32_t *T = CTAB[m];
    uint32_t r = __atomic_load_n(&T[idx], __ATOMIC_RELAXED);
    if (r) return r - 1;
    uint64_t key = canon(N, m);
    __atomic_store_n(&T[idx], (uint32_t)(key + 1), __ATOMIC_RELAXED);
    return key;
}
static void decode_canon(uint64_t key, int m, int8_t *D) {
    int c = m - 1;
    for (int j = 0; j < m; j++) D[j] = 1;
    for (int a = 0; a < c; a++) {
        int v = (int)((key >> (c * (c - 1 - a))) & ((1u << c) - 1));
        D[(a + 1) * 32] = 1;
        for (int t = 0; t < c; t++) D[(a + 1) * 32 + t + 1] = ((v >> t) & 1) ? -1 : 1;
    }
}

/* ---------------- compressed sorted key list ---------------- */
#define BLK 4096
typedef struct {
    uint8_t *bytes; size_t nbytes, capbytes;
    uint64_t *bfirst; size_t *boff; uint32_t *bcnt; size_t nblocks, capblocks;
    uint64_t total, last;
    int mapped; size_t mapsize;
} clist;
static void cl_append(clist *L, uint64_t key) {
    if (L->nblocks == 0 || L->bcnt[L->nblocks - 1] == BLK) {
        if (L->nblocks == L->capblocks) {
            L->capblocks = L->capblocks ? 2 * L->capblocks : 256;
            L->bfirst = realloc(L->bfirst, L->capblocks * sizeof(uint64_t));
            L->boff = realloc(L->boff, L->capblocks * sizeof(size_t));
            L->bcnt = realloc(L->bcnt, L->capblocks * sizeof(uint32_t));
        }
        L->bfirst[L->nblocks] = key; L->boff[L->nblocks] = L->nbytes; L->bcnt[L->nblocks] = 1; L->nblocks++;
    } else {
        if (key <= L->last) { fprintf(stderr, "clist: keys not increasing\n"); exit(3); }
        uint64_t d = key - L->last;
        if (L->nbytes + 10 > L->capbytes) { L->capbytes = L->capbytes ? L->capbytes + L->capbytes / 2 + 64 : 1 << 16; L->bytes = realloc(L->bytes, L->capbytes); }
        while (d >= 0x80) { L->bytes[L->nbytes++] = (uint8_t)(d | 0x80); d >>= 7; }
        L->bytes[L->nbytes++] = (uint8_t)d;
        L->bcnt[L->nblocks - 1]++;
    }
    L->last = key; L->total++;
}
static void cl_free(clist *L) {
    if (L->mapped) { if (L->mapsize) munmap(L->bytes, L->mapsize); } else free(L->bytes);
    free(L->bfirst); free(L->boff); free(L->bcnt); memset(L, 0, sizeof *L);
}
/* ---- spill a finished level to disk (checkpoint) and mmap its bytes so they are evictable ---- */
static void lvl_path(char *buf, size_t sz, const char *dir, int k, const char *ext) { snprintf(buf, sz, "%s/states_k%02d.%s", dir, k, ext); }
static void cl_spill(clist *L, const char *dir, int nn, int k, int canon_flag) {
    char pb[1024], pi[1024], tmp[1100];
    lvl_path(pb, sizeof pb, dir, k, "bytes"); lvl_path(pi, sizeof pi, dir, k, "idx");
    snprintf(tmp, sizeof tmp, "%s.tmp", pb);
    FILE *f = fopen(tmp, "wb"); if (!f) { perror("spill bytes"); exit(9); }
    if (L->nbytes && fwrite(L->bytes, 1, L->nbytes, f) != L->nbytes) { perror("write bytes"); exit(9); }
    fclose(f); rename(tmp, pb);
    snprintf(tmp, sizeof tmp, "%s.tmp", pi);
    f = fopen(tmp, "wb"); if (!f) { perror("spill idx"); exit(9); }
    uint64_t hdr[7] = {0x47454350ULL /* 'GECP' */, (uint64_t)nn, (uint64_t)k, (uint64_t)canon_flag, L->total, L->nblocks, L->nbytes};
    fwrite(hdr, 8, 7, f);
    fwrite(L->bfirst, 8, L->nblocks, f); fwrite(L->boff, sizeof(size_t), L->nblocks, f); fwrite(L->bcnt, 4, L->nblocks, f);
    fclose(f); rename(tmp, pi);
    free(L->bytes); L->bytes = NULL; L->mapped = 1; L->mapsize = L->nbytes; L->capbytes = 0;
    if (L->nbytes) {
        int fd = open(pb, O_RDONLY); if (fd < 0) { perror("open spill"); exit(9); }
        void *mp = mmap(NULL, L->nbytes, PROT_READ, MAP_SHARED, fd, 0); close(fd);
        if (mp == MAP_FAILED) { perror("mmap"); exit(9); }
        L->bytes = mp;
    }
}
static int cl_load(const char *dir, int nn, int k, clist *L, int *canon_flag) {
    char pb[1024], pi[1024]; lvl_path(pb, sizeof pb, dir, k, "bytes"); lvl_path(pi, sizeof pi, dir, k, "idx");
    FILE *f = fopen(pi, "rb"); if (!f) return 0;
    uint64_t hdr[7]; if (fread(hdr, 8, 7, f) != 7 || hdr[0] != 0x47454350ULL || hdr[1] != (uint64_t)nn || hdr[2] != (uint64_t)k) { fclose(f); return 0; }
    memset(L, 0, sizeof *L);
    *canon_flag = (int)hdr[3]; L->total = hdr[4]; L->nblocks = L->capblocks = hdr[5]; L->nbytes = hdr[6];
    L->bfirst = malloc(L->nblocks * 8 + 8); L->boff = malloc(L->nblocks * sizeof(size_t) + 8); L->bcnt = malloc(L->nblocks * 4 + 4);
    if (fread(L->bfirst, 8, L->nblocks, f) != L->nblocks || fread(L->boff, sizeof(size_t), L->nblocks, f) != L->nblocks || fread(L->bcnt, 4, L->nblocks, f) != L->nblocks) { fclose(f); return 0; }
    fclose(f);
    L->mapped = 1; L->mapsize = L->nbytes;
    if (L->nbytes) {
        int fd = open(pb, O_RDONLY); if (fd < 0) return 0;
        void *mp = mmap(NULL, L->nbytes, PROT_READ, MAP_SHARED, fd, 0); close(fd);
        if (mp == MAP_FAILED) return 0;
        L->bytes = mp;
    }
    return 1;
}
static size_t cl_bytes(const clist *L) { return L->nbytes + L->nblocks * (sizeof(uint64_t) + sizeof(size_t) + sizeof(uint32_t)); }
static int cl_decode_block(const clist *L, size_t b, uint64_t *out) {
    uint64_t k = L->bfirst[b]; out[0] = k;
    const uint8_t *p = L->bytes + L->boff[b];
    for (uint32_t i = 1; i < L->bcnt[b]; i++) {
        uint64_t d = 0; int sh = 0; uint8_t x;
        do { x = *p++; d |= (uint64_t)(x & 0x7F) << sh; sh += 7; } while (x & 0x80);
        k += d; out[i] = k;
    }
    return (int)L->bcnt[b];
}

/* ---------------- range-partitioned dedup set with 32-bit offsets ---------------- */
#define EMPTY32 0xFFFFFFFFu
typedef struct { uint32_t *t; uint32_t cap, cnt; } pset;
typedef struct { pset *parts; uint64_t U, W; uint32_t P; } dset;
static inline uint32_t mix32(uint32_t x) { x ^= x >> 16; x *= 0x7feb352dU; x ^= x >> 15; x *= 0x846ca68bU; x ^= x >> 16; return x; }
static void pset_grow(pset *s) {
    uint32_t nc = s->cap ? s->cap * 2 : 1024;
    uint32_t *nt = malloc((size_t)nc * 4);
    if (!nt) { fprintf(stderr, "oom in pset_grow\n"); exit(4); }
    memset(nt, 0xFF, (size_t)nc * 4);
    for (uint32_t i = 0; i < s->cap; i++) if (s->t[i] != EMPTY32) {
        uint32_t v = s->t[i], h = mix32(v) & (nc - 1);
        while (nt[h] != EMPTY32) h = (h + 1) & (nc - 1);
        nt[h] = v;
    }
    free(s->t); s->t = nt; s->cap = nc;
}
static inline void pset_insert(pset *s, uint32_t v) {
    if ((uint64_t)(s->cnt + 1) * 5 > (uint64_t)s->cap * 4) pset_grow(s); /* load <= 0.8 */
    uint32_t mask = s->cap - 1, h = mix32(v) & mask;
    while (s->t[h] != EMPTY32) { if (s->t[h] == v) return; h = (h + 1) & mask; }
    s->t[h] = v; s->cnt++;
}
static void dset_init(dset *d, uint64_t U) {
    uint32_t P = 256;
    while ((U + P - 1) / P >= 0xFFFFFFFEull) P *= 2;
    d->P = P; d->U = U; d->W = (U + P - 1) / P;
    d->parts = calloc(P, sizeof(pset));
}
static size_t dset_bytes_range(const dset *d, uint32_t pa, uint32_t pb) { size_t s = 0; for (uint32_t p = pa; p < pb; p++) s += (size_t)d->parts[p].cap * 4; return s; }
static void dset_drop_range(dset *d, uint32_t pa, uint32_t pb) { for (uint32_t p = pa; p < pb; p++) { free(d->parts[p].t); d->parts[p].t = NULL; d->parts[p].cap = d->parts[p].cnt = 0; } }
static int cmpu32(const void *a, const void *b) { uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b; return x < y ? -1 : x > y; }
/* move keys of partitions [pa,pb) (sorted) into a compressed list, freeing tables as we go */
static void dset_finalize_range(dset *d, clist *out, uint32_t pa, uint32_t pb) {
    const uint32_t BATCH = 64;
    for (uint32_t p0 = pa; p0 < pb; p0 += BATCH) {
        uint32_t p1 = p0 + BATCH < pb ? p0 + BATCH : pb;
        uint32_t **arr = calloc(p1 - p0, sizeof(uint32_t *));
        dispatch_apply(p1 - p0, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), ^(size_t i) {
            pset *s = &d->parts[p0 + i];
            if (!s->cnt) { free(s->t); s->t = NULL; return; }
            uint32_t *a = malloc((size_t)s->cnt * 4); uint32_t k = 0;
            for (uint32_t j = 0; j < s->cap; j++) if (s->t[j] != EMPTY32) a[k++] = s->t[j];
            free(s->t); s->t = NULL;
            qsort(a, k, 4, cmpu32);
            arr[i] = a;
        });
        for (uint32_t i = 0; i < p1 - p0; i++) {
            pset *s = &d->parts[p0 + i];
            if (!arr[i]) continue;
            uint64_t base = (uint64_t)(p0 + i) * d->W;
            for (uint32_t j = 0; j < s->cnt; j++) cl_append(out, base + arr[i][j]);
            free(arr[i]);
            s->cnt = s->cap = 0;
        }
        free(arr);
    }
}

/* ---------------- growable u64 vector ---------------- */
typedef struct { uint64_t *v; size_t len, cap; } vec64;
static inline void vpush(vec64 *x, uint64_t a) {
    if (x->len == x->cap) { x->cap = x->cap ? 2 * x->cap : 256; x->v = realloc(x->v, x->cap * 8); if (!x->v) { fprintf(stderr, "oom vpush\n"); exit(4); } }
    x->v[x->len++] = a;
}
static int cmpu64(const void *a, const void *b) { uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b; return x < y ? -1 : x > y; }

/* ---------------- pivot value bookkeeping ---------------- */
typedef struct { uint64_t num, den; } frac;
/* growable open-addressing hash set of reduced fractions (den == 0 marks an empty slot) */
typedef struct { frac *t; uint32_t cap, nv; } fset;
typedef struct { fset vs; uint64_t edges, states; frac maxp; } tstat;
static int fraccmp(frac a, frac b) { u128 l = (u128)a.num * b.den, r = (u128)b.num * a.den; return l < r ? -1 : (l > r ? 1 : 0); }
static inline uint64_t fhash(frac f) {
    uint64_t h = f.num * 0x9E3779B97F4A7C15ULL ^ (f.den + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL;
    return h ^ (h >> 31);
}
static void fset_put(fset *s, frac f) {  /* assumes capacity is available */
    uint32_t i = (uint32_t)fhash(f) & (s->cap - 1);
    while (s->t[i].den) { if (s->t[i].num == f.num && s->t[i].den == f.den) return; i = (i + 1) & (s->cap - 1); }
    s->t[i] = f; s->nv++;
}
static void addval(tstat *o, frac f) {
    fset *s = &o->vs;
    if (2 * (s->nv + 1) > s->cap) {
        uint32_t oc = s->cap; frac *ot = s->t;
        s->cap = oc ? 2 * oc : 64; s->t = calloc(s->cap, sizeof(frac)); s->nv = 0;
        if (!s->t) { fprintf(stderr, "oom fset\n"); exit(4); }
        for (uint32_t i = 0; i < oc; i++) if (ot[i].den) fset_put(s, ot[i]);
        free(ot);
    }
    fset_put(s, f);
}
static int cmpfrac(const void *a, const void *b) { return fraccmp(*(const frac *)a, *(const frac *)b); }


/* insert all keys from kids[0..nt) into d (all partitions), freeing the vectors */
static void insert_all(dset *d, vec64 *kids, size_t nt) {
    uint32_t P = d->P; uint64_t W = d->W;
    uint64_t *cntp = calloc((size_t)P + 1, 8);
    size_t tot = 0;
    for (size_t i = 0; i < nt; i++) for (size_t x = 0; x < kids[i].len; x++) {
        if (kids[i].v[x] >= d->U) { fprintf(stderr, "key out of range (convert)\n"); exit(6); }
        cntp[kids[i].v[x] / W + 1]++; tot++;
    }
    if (tot) {
        for (uint32_t p = 0; p < P; p++) cntp[p + 1] += cntp[p];
        uint32_t *buf = malloc(tot * 4);
        uint64_t *pos = malloc((size_t)P * 8); memcpy(pos, cntp, (size_t)P * 8);
        for (size_t i = 0; i < nt; i++) for (size_t x = 0; x < kids[i].len; x++) { uint64_t kk = kids[i].v[x], p = kk / W; buf[pos[p]++] = (uint32_t)(kk - p * W); }
        free(pos);
        dispatch_apply(P, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), ^(size_t p) {
            for (uint64_t x = cntp[p]; x < cntp[p + 1]; x++) pset_insert(&d->parts[p], buf[x]);
        });
        free(buf);
    }
    free(cntp);
    for (size_t i = 0; i < nt; i++) { free(kids[i].v); kids[i].v = NULL; kids[i].len = kids[i].cap = 0; }
}

static size_t rss_now(void) {
    struct mach_task_basic_info info; mach_msg_type_number_t cnt = MACH_TASK_BASIC_INFO_COUNT;
    if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO, (task_info_t)&info, &cnt) != KERN_SUCCESS) return 0;
    return info.resident_size;
}
static size_t rss_peak(void) { struct rusage ru; getrusage(RUSAGE_SELF, &ru); return (size_t)ru.ru_maxrss; }
static double now_s(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s matrix.txt [M0=6] [maxlevel=n] [rss_limit_GB=12] [set_budget_GB=4]\n", argv[0]); return 1; }
    FILE *f = fopen(argv[1], "r"); if (!f) { perror("open"); return 1; }
    n = 0; int col = 0, ch;
    while ((ch = fgetc(f)) != EOF) {
        if (ch == '+' || ch == '-') H[n][col++] = (ch == '+') ? 1 : -1;
        else if (ch == '\n' && col > 0) { n++; col = 0; }
    }
    if (col > 0) n++;
    fclose(f);
    if (argc > 2) M0 = atoi(argv[2]);
    int maxlevel = argc > 3 ? atoi(argv[3]) : n;
    double rss_limit = (argc > 4 ? atof(argv[4]) : 12.0) * 1073741824.0;
    size_t set_budget = (size_t)((argc > 5 ? atof(argv[5]) : 4.0) * 1073741824.0);
    if (M0 < 1 || M0 > 7) { fprintf(stderr, "M0 must be in 1..7\n"); return 1; }
    if (n > 24 || n < 2) { fprintf(stderr, "n must be 2..24 for single-prime exactness (n^(n/2) < 2^60)\n"); return 1; }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        int s = 0; for (int k = 0; k < n; k++) s += H[i][k] * H[j][k];
        if (s != (i == j ? n : 0)) { fprintf(stderr, "not Hadamard\n"); return 1; }
    }
    if (pow((double)n, n / 2.0) * 4 > (double)(P61 / 2)) { fprintf(stderr, "Hadamard bound too large for p\n"); return 1; }
    for (int a = 0; a <= 33; a++) { BIN[a][0] = 1; for (int b = 1; b <= a; b++) BIN[a][b] = BIN[a - 1][b - 1] + (b <= a - 1 ? BIN[a - 1][b] : 0); }
    init_perms(); init_perm_lists();
    for (int mm = 2; mm <= 6; mm++) { CTAB[mm] = calloc((size_t)1 << ((mm - 1) * (mm - 1)), 4); if (!CTAB[mm]) { fprintf(stderr, "oom ctab\n"); return 4; } }
    printf("n=%d M0=%d (levels with remaining order m<=%d use canonical block keys)\n", n, M0, M0);

    clist cur = {0};
    int cur_canon = 0;
    const char *spill = getenv("GECP_SPILL_DIR");
    int kstart = 0;
    if (getenv("GECP_RESUME") && spill) {
        kstart = atoi(getenv("GECP_RESUME"));
        if (!cl_load(spill, n, kstart, &cur, &cur_canon)) { fprintf(stderr, "cannot load checkpoint k=%d from %s\n", kstart, spill); return 1; }
        printf("resumed from checkpoint: %llu states with %d eliminated (%s)\n", (unsigned long long)cur.total, kstart, cur_canon ? "canon" : "RC");
    } else cl_append(&cur, 0); /* level 0: R=C=empty -> key 0 */
    frac gmax = {0, 1};
    uint64_t tot_states = 0;
    double t0 = now_s();
    for (int k = kstart; k < n && k < maxlevel; k++) {
        double tl = now_s();
        int m = n - k;
        int nm = m - 1;                     /* order of child blocks */
        if (!cur_canon && m <= M0) {
            /* convert this (fully deduplicated) RC level into canonical block classes, one canon() per state */
            double tc = now_s();
            uint64_t Uc = m <= 1 ? 1 : (1ULL << (uint64_t)((m - 1) * (m - 1)));
            dset cs; dset_init(&cs, Uc);
            uint64_t Ckc = BIN[n][k];
            size_t nbc = cur.nblocks;
            for (size_t b0 = 0, b1 = 0; b0 < nbc; b0 = b1) {
                b1 = b0 + 256 < nbc ? b0 + 256 : nbc;
                size_t nt = b1 - b0;
                vec64 *kv = calloc(nt, sizeof(vec64));
                dispatch_apply(nt, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), ^(size_t ti) {
                    uint64_t keys[BLK];
                    int cnt = cl_decode_block(&cur, b0 + ti, keys);
                    int8_t E[32 * 32];
                    for (int s2 = 0; s2 < cnt; s2++) {
                        uint32_t R2 = unrank_mask(keys[s2] / Ckc, k), C2 = unrank_mask(keys[s2] % Ckc, k);
                        int a = 0, b = 0, rr[32], cc[32];
                        for (int i = 0; i < n; i++) { if (!((R2 >> i) & 1)) rr[a++] = i; if (!((C2 >> i) & 1)) cc[b++] = i; }
                        for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) E[i * 32 + j] = H[rr[i]][cc[j]];
                        vpush(&kv[ti], canon_fast(E, m));
                    }
                });
                insert_all(&cs, kv, nt);
                free(kv);
            }
            clist cl = {0};
            dset_finalize_range(&cs, &cl, 0, cs.P);
            free(cs.parts);
            printf("convert level %2d (m=%d): %llu RC states -> %llu canonical classes  t=%.1fs rss=%.2fGB\n", k + 1, m,
                   (unsigned long long)cur.total, (unsigned long long)cl.total, now_s() - tc, rss_now() / 1073741824.0);
            fflush(stdout);
            cl_free(&cur); cur = cl; cur_canon = 1;
        }
        int next_canon = cur_canon;
        uint64_t Ck = BIN[n][k], Ck1 = BIN[n][k + 1];
        uint64_t Unext = next_canon ? (nm <= 1 ? 1 : (1ULL << (uint64_t)((nm - 1) * (nm - 1)))) : Ck1 * Ck1;
        dset nxt; dset_init(&nxt, Unext);
        tstat agg; memset(&agg, 0, sizeof agg); agg.maxp.den = 1;
        size_t nb = cur.nblocks;
        size_t chunk_blocks = 16;
        clist nl = {0};
        size_t set_bytes = 0;
        int pass = 0;
        for (uint32_t pa = 0, pb = 0; pa < nxt.P; pa = pb, pass++) {
        pb = nxt.P; /* optimistic: build the whole remaining key range in this pass; shrink if over budget */
        for (size_t b0 = 0, b1 = 0; b0 < nb; b0 = b1) {
            b1 = b0 + chunk_blocks < nb ? b0 + chunk_blocks : nb;
            size_t nt = b1 - b0;
            vec64 *kids = calloc(nt, sizeof(vec64));
            tstat *ts = calloc(nt, sizeof(tstat));
            dispatch_apply(nt, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), ^(size_t ti) {
                uint64_t keys[BLK];
                int cnt = cl_decode_block(&cur, b0 + ti, keys);
                tstat *o = &ts[ti]; o->maxp.den = 1;
                vec64 *kv = &kids[ti];
                int8_t D[32 * 32], E[32 * 32];
                int rows[32], cols[32];
                uint64_t absminor[32][32], absdet;
                for (int s = 0; s < cnt; s++) {
                    uint64_t key = keys[s];
                    uint32_t Rm = 0, Cm = 0;
                    if (cur_canon) {
                        decode_canon(key, m, D);
                    } else {
                        Rm = unrank_mask(key / Ck, k); Cm = unrank_mask(key % Ck, k);
                        int a = 0, b = 0;
                        for (int i = 0; i < n; i++) { if (!((Rm >> i) & 1)) rows[a++] = i; if (!((Cm >> i) & 1)) cols[b++] = i; }
                        for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) D[i * 32 + j] = H[rows[i]][cols[j]];
                    }
                    if (!eval_fast(D, m, &absdet, absminor)) { fprintf(stderr, "singular block reached?!\n"); exit(2); }
                    uint64_t mx = 1;
                    if (m > 1) { mx = 0; for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) if (absminor[i][j] > mx) mx = absminor[i][j]; }
                    frac pv = { (uint64_t)n * mx, absdet };
                    uint64_t g = gcd64(pv.num, pv.den); pv.num /= g; pv.den /= g;
                    addval(o, pv);
                    if (fraccmp(pv, o->maxp) > 0) o->maxp = pv;
                    o->states++;
                    if (m == 1) continue;
                    for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) {
                        if (absminor[i][j] != mx) continue;
                        o->edges++;
                        if (!next_canon) {
                            uint32_t R2 = Rm | (1u << rows[i]), C2 = Cm | (1u << cols[j]);
                            vpush(kv, rank_mask(R2) * Ck1 + rank_mask(C2));
                        } else if (!cur_canon) {
                            /* transition: collect (R,C) child keys, dedupe locally, canonicalize below */
                            uint32_t R2 = Rm | (1u << rows[i]), C2 = Cm | (1u << cols[j]);
                            vpush(kv, rank_mask(R2) * Ck1 + rank_mask(C2));
                        } else {
                            int a = 0;
                            for (int r = 0; r < m; r++) { if (r == i) continue; int bb = 0;
                                for (int c2 = 0; c2 < m; c2++) { if (c2 == j) continue; E[a * 32 + bb] = D[r * 32 + c2]; bb++; } a++; }
                            vpush(kv, canon_fast(E, nm));
                        }
                    }
                }
                if (next_canon && !cur_canon && kv->len) {
                    /* local dedupe of (R,C) children, then canonicalize each unique child */
                    qsort(kv->v, kv->len, 8, cmpu64);
                    size_t u = 1; for (size_t x = 1; x < kv->len; x++) if (kv->v[x] != kv->v[u - 1]) kv->v[u++] = kv->v[x];
                    for (size_t x = 0; x < u; x++) {
                        uint64_t ck = kv->v[x];
                        uint32_t R2 = unrank_mask(ck / Ck1, k + 1), C2 = unrank_mask(ck % Ck1, k + 1);
                        int a = 0, b = 0, rr[32], cc[32];
                        for (int i = 0; i < n; i++) { if (!((R2 >> i) & 1)) rr[a++] = i; if (!((C2 >> i) & 1)) cc[b++] = i; }
                        for (int i = 0; i < nm; i++) for (int j = 0; j < nm; j++) E[i * 32 + j] = H[rr[i]][cc[j]];
                        kv->v[x] = canon_fast(E, nm);
                    }
                    kv->len = u;
                }
            });
            /* insert children into the partitioned set: scatter by partition, then parallel insert */
            size_t tot = 0; for (size_t i = 0; i < nt; i++) tot += kids[i].len;
            {
                uint64_t W = nxt.W;
                uint32_t np = pb - pa;
                uint64_t *cntp = calloc((size_t)np + 1, 8);
                size_t tin = 0;
                for (size_t i = 0; i < nt; i++) for (size_t x = 0; x < kids[i].len; x++) {
                    if (kids[i].v[x] >= Unext) { fprintf(stderr, "key out of range\n"); exit(6); }
                    uint64_t p = kids[i].v[x] / W;
                    if (p >= pa && p < pb) { cntp[p - pa + 1]++; tin++; }
                }
                if (tin) {
                    for (uint32_t p = 0; p < np; p++) cntp[p + 1] += cntp[p];
                    uint32_t *buf = malloc(tin * 4);
                    uint64_t *pos = malloc((size_t)np * 8); memcpy(pos, cntp, (size_t)np * 8);
                    for (size_t i = 0; i < nt; i++) for (size_t x = 0; x < kids[i].len; x++) {
                        uint64_t kk = kids[i].v[x], p = kk / W;
                        if (p >= pa && p < pb) buf[pos[p - pa]++] = (uint32_t)(kk - p * W);
                    }
                    free(pos);
                    uint32_t pa_c = pa;
                    dispatch_apply(np, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), ^(size_t i) {
                        for (uint64_t x = cntp[i]; x < cntp[i + 1]; x++) pset_insert(&nxt.parts[pa_c + i], buf[x]);
                    });
                    free(buf);
                }
                free(cntp);
                for (size_t i = 0; i < nt; i++) free(kids[i].v);
            }
            if (pass == 0) for (size_t i = 0; i < nt; i++) {
                for (uint32_t v = 0; v < ts[i].vs.cap; v++) if (ts[i].vs.t[v].den) addval(&agg, ts[i].vs.t[v]);
                agg.edges += ts[i].edges; agg.states += ts[i].states;
                if (fraccmp(ts[i].maxp, agg.maxp) > 0) agg.maxp = ts[i].maxp;
            }
            for (size_t i = 0; i < nt; i++) free(ts[i].vs.t);
            free(kids); free(ts);
            /* adapt chunk size to keep the transient child buffers ~<= 32M keys */
            if (tot > (32u << 20) && chunk_blocks > 1) chunk_blocks /= 2;
            else if (tot < (8u << 20) && chunk_blocks < 1024) chunk_blocks *= 2;
            /* keep the next-level set under budget: drop the upper half of the active key range (redo later) */
            size_t sb = dset_bytes_range(&nxt, pa, pb);
            while (sb > set_budget && pb - pa > 1) {
                uint32_t mid = pa + (pb - pa) / 2;
                dset_drop_range(&nxt, mid, pb);
                pb = mid;
                sb = dset_bytes_range(&nxt, pa, pb);
            }
            if ((double)rss_now() > rss_limit) {
                fprintf(stderr, "RSS limit exceeded at level %d (rss=%.2f GB); aborting\n", k + 1, rss_now() / 1073741824.0);
                printf("ABORTED: rss limit at level %d\n", k + 1); fflush(stdout); return 7;
            }
        }
        if (pass == 0 && agg.states != cur.total) {
            fprintf(stderr, "BUG: processed %llu states but level holds %llu\n", (unsigned long long)agg.states, (unsigned long long)cur.total);
            return 8;
        }
        size_t sbr = dset_bytes_range(&nxt, pa, pb);
        if (sbr > set_bytes) set_bytes = sbr;
        dset_finalize_range(&nxt, &nl, pa, pb);
        } /* end passes */
        free(nxt.parts);
        size_t cur_bytes = cl_bytes(&cur);
        tot_states += agg.states;
        if (fraccmp(agg.maxp, gmax) > 0) gmax = agg.maxp;
        uint32_t anv = agg.vs.nv; frac *avals = malloc((anv ? anv : 1) * sizeof(frac));
        { uint32_t a = 0; for (uint32_t v = 0; v < agg.vs.cap; v++) if (agg.vs.t[v].den) avals[a++] = agg.vs.t[v]; }
        free(agg.vs.t);
        qsort(avals, anv, sizeof(frac), cmpfrac);
        printf("level %2d (pivot p_%d, m=%d, %s): states=%llu edges=%llu nvalues=%d max=%llu/%llu | next=%llu passes=%d cur_list=%.1fMB set=%.1fMB rss=%.2fGB peak=%.2fGB t=%.1fs values:",
               k + 1, k + 1, m, cur_canon ? "canon" : "RC", (unsigned long long)agg.states, (unsigned long long)agg.edges, (int)anv,
               (unsigned long long)agg.maxp.num, (unsigned long long)agg.maxp.den, (unsigned long long)nl.total, pass,
               cur_bytes / 1048576.0, set_bytes / 1048576.0, rss_now() / 1073741824.0, rss_peak() / 1073741824.0, now_s() - tl);
        for (uint32_t i = 0; i < anv; i++) {
            if (avals[i].den == 1) printf(" %llu", (unsigned long long)avals[i].num);
            else printf(" %llu/%llu", (unsigned long long)avals[i].num, (unsigned long long)avals[i].den);
        }
        free(avals);
        printf("\n"); fflush(stdout);
        if (spill) {
            cl_spill(&nl, spill, n, k + 1, next_canon);
            char pb[1024]; /* keep only the newest checkpoint */
            lvl_path(pb, sizeof pb, spill, k, "bytes"); unlink(pb);
            lvl_path(pb, sizeof pb, spill, k, "idx"); unlink(pb);
        }
        cl_free(&cur);
        cur = nl; cur_canon = next_canon;
    }
    printf("TOTAL states=%llu GLOBAL MAX PIVOT = %llu/%llu  time=%.1fs peak_rss=%.2fGB\n", (unsigned long long)tot_states,
           (unsigned long long)gmax.num, (unsigned long long)gmax.den, now_s() - t0, rss_peak() / 1073741824.0);
    return 0;
}
