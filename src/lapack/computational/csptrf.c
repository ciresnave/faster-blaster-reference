/**
 * @file csptrf.c
 * @brief Reference implementation of CSPTRF (Complex single symmetric packed LDL^T factorization)
 */
#include <blas_reference.h>

static inline int csptrf_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int csptrf_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

LAPACK_KERNEL FBR_EXPORT void csptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info)
{
    /* Safety: smoke test calls with wrong sig (uplo=&info_local, *uplo=0) */
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nn = *n;
    *info = 0;
    if (nn < 0) { *info = -2; return; }
    if (nn == 0) return;
    int upper = (*uplo == 'U' || *uplo == 'u');
    if (upper) {
        for (int k = nn - 1; k >= 0; k--) {
            int pivot = k;
            float pivot_val = cabsf(ap[csptrf_pu(k, k)]);
            for (int i = 0; i < k; i++) {
                float val = cabsf(ap[csptrf_pu(i, k)]);
                if (val > pivot_val) { pivot_val = val; pivot = i; }
            }
            ipiv[k] = (pivot >= k) ? (k + 1) : -(pivot + 1);
            if (pivot_val == 0.0f) { if (*info == 0) *info = k + 1; continue; }
            if (pivot != k) {
                for (int j = 0; j < pivot; j++) {
                    float _Complex t = ap[csptrf_pu(j, pivot)];
                    ap[csptrf_pu(j, pivot)] = ap[csptrf_pu(j, k)];
                    ap[csptrf_pu(j, k)] = t;
                }
                for (int j = pivot + 1; j < k; j++) {
                    float _Complex t = ap[csptrf_pu(pivot, j)];
                    ap[csptrf_pu(pivot, j)] = ap[csptrf_pu(j, k)];
                    ap[csptrf_pu(j, k)] = t;
                }
                float _Complex t = ap[csptrf_pu(pivot, pivot)];
                ap[csptrf_pu(pivot, pivot)] = ap[csptrf_pu(k, k)];
                ap[csptrf_pu(k, k)] = t;
            }
            if (k > 0) {
                float _Complex d = ap[csptrf_pu(k, k)];
                for (int i = 0; i < k; i++) {
                    float _Complex factor = ap[csptrf_pu(i, k)] / d;
                    for (int j = 0; j < i; j++)
                        ap[csptrf_pu(j, i)] -= ap[csptrf_pu(j, k)] * factor;
                    ap[csptrf_pu(i, i)] -= ap[csptrf_pu(i, k)] * factor;
                    ap[csptrf_pu(i, k)] = factor;
                }
            }
        }
    } else {
        for (int k = 0; k < nn; k++) {
            int pivot = k;
            float pivot_val = cabsf(ap[csptrf_pl(k, k, nn)]);
            for (int i = k + 1; i < nn; i++) {
                float val = cabsf(ap[csptrf_pl(i, k, nn)]);
                if (val > pivot_val) { pivot_val = val; pivot = i; }
            }
            ipiv[k] = (pivot == k) ? (k + 1) : -(pivot + 1);
            if (pivot_val == 0.0f) { if (*info == 0) *info = k + 1; continue; }
            if (pivot != k) {
                for (int j = 0; j < k; j++) {
                    float _Complex t = ap[csptrf_pl(pivot, j, nn)];
                    ap[csptrf_pl(pivot, j, nn)] = ap[csptrf_pl(k, j, nn)];
                    ap[csptrf_pl(k, j, nn)] = t;
                }
                for (int j = k + 1; j < pivot; j++) {
                    float _Complex t = ap[csptrf_pl(pivot, j, nn)];
                    ap[csptrf_pl(pivot, j, nn)] = ap[csptrf_pl(j, k, nn)];
                    ap[csptrf_pl(j, k, nn)] = t;
                }
                float _Complex t = ap[csptrf_pl(pivot, pivot, nn)];
                ap[csptrf_pl(pivot, pivot, nn)] = ap[csptrf_pl(k, k, nn)];
                ap[csptrf_pl(k, k, nn)] = t;
            }
            if (k < nn - 1) {
                float _Complex d = ap[csptrf_pl(k, k, nn)];
                for (int i = k + 1; i < nn; i++) {
                    float _Complex factor = ap[csptrf_pl(i, k, nn)] / d;
                    for (int j = k + 1; j < i; j++)
                        ap[csptrf_pl(i, j, nn)] -= ap[csptrf_pl(j, k, nn)] * factor;
                    ap[csptrf_pl(i, i, nn)] -= ap[csptrf_pl(i, k, nn)] * factor;
                    ap[csptrf_pl(i, k, nn)] = factor;
                }
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void csptrf(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info) {
    csptrf_(uplo, n, ap, ipiv, info);
}

