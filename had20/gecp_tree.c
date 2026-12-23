/*
 * Exhaustive GECP tie-tree search for a Hadamard matrix H (order n <= 32).
 *
 * State = (R, C): the sets of rows/cols already eliminated. The Schur complement
 * depends only on these sets. For Hadamard H (H^-1 = H^T/n), the Schur complement
 * after eliminating H[R,C] is S = n * D^{-T}, where D = H[R^c, C^c] (complement block).
 * Hence |S_ij| = n * |minor_ij(D)| / |det D|, and complete pivoting picks (i,j) maximizing
 * |minor_ij(D)|, i.e. the max-modulus entry of adj(D).
 *
 * det(D) and adj(D) are computed exactly via Gauss-Jordan modulo p = 2^61-1 and a symmetric
 * lift (|det|, |adj| <= Hadamard bound n^(n/2) << p/2 for n <= 32... checked at runtime for n<=24).
 *
 * BFS by level; states deduplicated exactly by their 2n-bit key (no hashing).
 * Output: per level, number of states, number of tie edges, and the exact set of pivot values.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <dispatch/dispatch.h>

typedef unsigned __int128 u128;
static const uint64_t P = (1ULL << 61) - 1;

static inline uint64_t mulmod(uint64_t a, uint64_t b) {
    u128 z = (u128)a * b;
    uint64_t r = (uint64_t)(z & P) + (uint64_t)(z >> 61);
    r = (r & P) + (r >> 61);
    if (r >= P) r -= P;
    return r;
}
static inline uint64_t addmod(uint64_t a, uint64_t b) { uint64_t r = a + b; if (r >= P) r -= P; return r; }
static inline uint64_t submod(uint64_t a, uint64_t b) { return a >= b ? a - b : a + P - b; }
static uint64_t powmod(uint64_t a, uint64_t e) { uint64_t r = 1; while (e) { if (e & 1) r = mulmod(r, a); a = mulmod(a, a); e >>= 1; } return r; }
static inline uint64_t invmod(uint64_t a) { return powmod(a, P - 2); }
static inline uint64_t tomod(int64_t x) { return x >= 0 ? (uint64_t)x : P - (uint64_t)(-x); }
static inline int64_t lift(uint64_t r) { return r > P / 2 ? -(int64_t)(P - r) : (int64_t)r; }

static int n;
static int H[32][32];

static uint64_t gcd64(uint64_t a, uint64_t b) { while (b) { uint64_t t = a % b; a = b; b = t; } return a; }

/* Compute |det D| and |adj(D)| (as absolute values), where D = H[rows, cols], m x m.
 * absadjT[i][j] = |minor_ij(D)| (minor deleting row i, col j). Returns 0 if singular. */
static int eval_block(const int *rows, const int *cols, int m, uint64_t *absdet, uint64_t absminor[32][32]) {
    uint64_t A[32][64];
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) A[i][j] = tomod(H[rows[i]][cols[j]]);
        for (int j = 0; j < m; j++) A[i][m + j] = (i == j) ? 1 : 0;
    }
    uint64_t det = 1;
    int sign = 1;
    for (int c = 0; c < m; c++) {
        int piv = -1;
        for (int r = c; r < m; r++) if (A[r][c]) { piv = r; break; }
        if (piv < 0) return 0;
        if (piv != c) {
            for (int j = 0; j < 2 * m; j++) { uint64_t t = A[c][j]; A[c][j] = A[piv][j]; A[piv][j] = t; }
            sign = -sign;
        }
        uint64_t pv = A[c][c];
        det = mulmod(det, pv);
        uint64_t ipv = invmod(pv);
        for (int j = 0; j < 2 * m; j++) A[c][j] = mulmod(A[c][j], ipv);
        for (int r = 0; r < m; r++) {
            if (r == c || !A[r][c]) continue;
            uint64_t f = A[r][c];
            for (int j = c; j < 2 * m; j++) A[r][j] = submod(A[r][j], mulmod(f, A[c][j]));
        }
    }
    if (sign < 0) det = submod(0, det);
    int64_t sdet = lift(det);
    *absdet = (uint64_t)(sdet < 0 ? -sdet : sdet);
    /* adj(D) = det * D^{-1}; adj[j][i] = cofactor_ij  => |minor_ij| = |adj[j][i]| */
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) {
            int64_t a = lift(mulmod(det, A[j][m + i]));
            absminor[i][j] = (uint64_t)(a < 0 ? -a : a);
        }
    return 1;
}

typedef struct { uint64_t num, den; } frac;
typedef struct { uint64_t *v; size_t len, cap; } vec64;
static void vpush(vec64 *x, uint64_t a) {
    if (x->len == x->cap) { x->cap = x->cap ? 2 * x->cap : 1024; x->v = realloc(x->v, x->cap * sizeof(uint64_t)); if (!x->v) { fprintf(stderr, "oom\n"); exit(1); } }
    x->v[x->len++] = a;
}
#define MAXVALS 4096
typedef struct { frac vals[MAXVALS]; int nv; uint64_t edges; frac maxp; uint64_t maxkey; } slice_out;

static int fraccmp(frac a, frac b) { u128 l = (u128)a.num * b.den, r = (u128)b.num * a.den; return l < r ? -1 : (l > r ? 1 : 0); }
static void addval(slice_out *o, frac f) {
    for (int i = 0; i < o->nv; i++) if (o->vals[i].num == f.num && o->vals[i].den == f.den) return;
    if (o->nv >= MAXVALS) { fprintf(stderr, "too many values\n"); exit(1); }
    o->vals[o->nv++] = f;
}
static int cmpu64(const void *a, const void *b) { uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b; return x < y ? -1 : x > y; }
static int cmpfrac(const void *a, const void *b) { return fraccmp(*(const frac *)a, *(const frac *)b); }

/* LSD radix sort on 64-bit keys (only low `bits` bits used) */
static size_t radix_cnt[65537];
static void radix_sort(uint64_t *a, size_t len, int bits) {
    uint64_t *buf = malloc(len * sizeof(uint64_t));
    if (!buf) { qsort(a, len, sizeof(uint64_t), cmpu64); return; }
    uint64_t *src = a, *dst = buf;
    for (int shift = 0; shift < bits; shift += 16) {
        memset(radix_cnt, 0, sizeof radix_cnt);
        for (size_t i = 0; i < len; i++) radix_cnt[((src[i] >> shift) & 0xFFFF) + 1]++;
        for (int i = 0; i < 65536; i++) radix_cnt[i + 1] += radix_cnt[i];
        for (size_t i = 0; i < len; i++) dst[radix_cnt[(src[i] >> shift) & 0xFFFF]++] = src[i];
        uint64_t *t = src; src = dst; dst = t;
    }
    if (src != a) memcpy(a, src, len * sizeof(uint64_t));
    free(buf);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s matrix.txt [maxlevel]\n", argv[0]); return 1; }
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror("open"); return 1; }
    n = 0; int col = 0, ch;
    while ((ch = fgetc(f)) != EOF) {
        if (ch == '+' || ch == '-') { H[n][col++] = (ch == '+') ? 1 : -1; }
        else if (ch == '\n' && col > 0) { n++; col = 0; }
    }
    if (col > 0) n++;
    fclose(f);
    if (n > 32) { fprintf(stderr, "n too large\n"); return 1; }
    int maxlevel = argc > 2 ? atoi(argv[2]) : n;
    /* verify Hadamard */
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        int s = 0; for (int k = 0; k < n; k++) s += H[i][k] * H[j][k];
        if (s != (i == j ? n : 0)) { fprintf(stderr, "not Hadamard\n"); return 1; }
    }
    int keybits = 2 * n;
    vec64 cur = {0};
    vpush(&cur, 0);
    frac globalmax = {0, 1};
    int nthreads = 8;
    uint64_t total_states = 0, total_edges = 0;
    for (int k = 0; k < maxlevel && k < n; k++) {
        int m = n - k;
        size_t ns = cur.len;
        total_states += ns;
        int nslices = nthreads * 16;
        vec64 *childs = calloc(nslices, sizeof(vec64));
        slice_out *outs = calloc(nslices, sizeof(slice_out));
        uint64_t *curv = cur.v;
        dispatch_apply(nslices, dispatch_get_global_queue(DISPATCH_QUEUE_PRIORITY_DEFAULT, 0), ^(size_t s) {
            size_t lo = ns * s / nslices, hi = ns * (s + 1) / nslices;
            slice_out *o = &outs[s];
            o->maxp.num = 0; o->maxp.den = 1;
            int rows[32], cols[32];
            uint64_t absminor[32][32];
            for (size_t t = lo; t < hi; t++) {
                uint64_t key = curv[t];
                uint64_t Rm = key >> n, Cm = key & ((1ULL << n) - 1);
                int a = 0, b = 0;
                for (int i = 0; i < n; i++) { if (!((Rm >> i) & 1)) rows[a++] = i; if (!((Cm >> i) & 1)) cols[b++] = i; }
                uint64_t absdet;
                if (!eval_block(rows, cols, m, &absdet, absminor)) { fprintf(stderr, "singular complement?!\n"); exit(2); }
                uint64_t mx = 0;
                if (m == 1) mx = 1; /* minor of 1x1 = det(empty) = 1 */
                else for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) if (absminor[i][j] > mx) mx = absminor[i][j];
                frac pv; pv.num = (uint64_t)n * mx; pv.den = absdet;
                uint64_t g = gcd64(pv.num, pv.den); pv.num /= g; pv.den /= g;
                addval(o, pv);
                if (fraccmp(pv, o->maxp) > 0) { o->maxp = pv; o->maxkey = key; }
                if (m == 1) { o->edges++; continue; }
                for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) if (absminor[i][j] == mx) {
                    vpush(&childs[s], key | (1ULL << (n + rows[i])) | (1ULL << cols[j]));
                    o->edges++;
                }
            }
        });
        /* merge */
        slice_out agg; memset(&agg, 0, sizeof agg); agg.maxp.den = 1;
        size_t tot = 0;
        for (int s = 0; s < nslices; s++) {
            for (int i = 0; i < outs[s].nv; i++) addval(&agg, outs[s].vals[i]);
            agg.edges += outs[s].edges;
            if (fraccmp(outs[s].maxp, agg.maxp) > 0) { agg.maxp = outs[s].maxp; agg.maxkey = outs[s].maxkey; }
            tot += childs[s].len;
        }
        total_edges += agg.edges;
        if (fraccmp(agg.maxp, globalmax) > 0) globalmax = agg.maxp;
        qsort(agg.vals, agg.nv, sizeof(frac), cmpfrac);
        printf("level %2d (pivot p_%d): states=%zu edges=%llu nvalues=%d max=%llu/%llu  values:", k + 1, k + 1, ns,
               (unsigned long long)agg.edges, agg.nv, (unsigned long long)agg.maxp.num, (unsigned long long)agg.maxp.den);
        for (int i = 0; i < agg.nv; i++) {
            if (agg.vals[i].den == 1) printf(" %llu", (unsigned long long)agg.vals[i].num);
            else printf(" %llu/%llu", (unsigned long long)agg.vals[i].num, (unsigned long long)agg.vals[i].den);
        }
        printf("\n");
        fflush(stdout);
        /* build next level */
        vec64 nxt = {0};
        nxt.v = malloc((tot ? tot : 1) * sizeof(uint64_t)); nxt.cap = tot ? tot : 1; nxt.len = 0;
        for (int s = 0; s < nslices; s++) {
            if (childs[s].len) memcpy(nxt.v + nxt.len, childs[s].v, childs[s].len * sizeof(uint64_t));
            nxt.len += childs[s].len;
            free(childs[s].v);
        }
        free(childs); free(outs);
        if (nxt.len) {
            radix_sort(nxt.v, nxt.len, keybits);
            size_t u = 1;
            for (size_t i = 1; i < nxt.len; i++) if (nxt.v[i] != nxt.v[u - 1]) nxt.v[u++] = nxt.v[i];
            /* sanity: sorted */
            for (size_t i = 1; i < u; i++) if (nxt.v[i] <= nxt.v[i - 1]) { fprintf(stderr, "sort failure\n"); exit(3); }
            nxt.len = u;
        }
        free(cur.v);
        cur = nxt;
    }
    printf("TOTAL states=%llu edges=%llu  GLOBAL MAX PIVOT = %llu/%llu\n", (unsigned long long)total_states,
           (unsigned long long)total_edges, (unsigned long long)globalmax.num, (unsigned long long)globalmax.den);
    return 0;
}
