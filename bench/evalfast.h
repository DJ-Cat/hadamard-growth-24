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
