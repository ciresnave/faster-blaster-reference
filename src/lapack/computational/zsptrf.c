/**
 * @file zsptrf.c
 * @brief Reference implementation of ZSPTRF (Complex double symmetric packed LDL^T factorization)
 */
#include <blas_reference.h>

static inline int zsptrf_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int zsptrf_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

LAPACK_KERNEL FBR_EXPORT void zsptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info)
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
            double pivot_val = cabs(ap[zsptrf_pu(k, k)]);
            for (int i = 0; i < k; i++) {
                double val = cabs(ap[zsptrf_pu(i, k)]);
                if (val > pivot_val) { pivot_val = val; pivot = i; }
            }
            ipiv[k] = (pivot >= k) ? (k + 1) : -(pivot + 1);
            if (pivot_val == 0.0) { if (*info == 0) *info = k + 1; continue; }
            if (pivot != k) {
                for (int j = 0; j < pivot; j++) {
                    double _Complex t = ap[zsptrf_pu(j, pivot)];
                    ap[zsptrf_pu(j, pivot)] = ap[zsptrf_pu(j, k)];
                    ap[zsptrf_pu(j, k)] = t;
                }
                for (int j = pivot + 1; j < k; j++) {
                    double _Complex t = ap[zsptrf_pu(pivot, j)];
                    ap[zsptrf_pu(pivot, j)] = ap[zsptrf_pu(j, k)];
                    ap[zsptrf_pu(j, k)] = t;
                }
                double _Complex t = ap[zsptrf_pu(pivot, pivot)];
                ap[zsptrf_pu(pivot, pivot)] = ap[zsptrf_pu(k, k)];
                ap[zsptrf_pu(k, k)] = t;
            }
            if (k > 0) {
                double _Complex d = ap[zsptrf_pu(k, k)];
                for (int i = 0; i < k; i++) {
                    double _Complex factor = ap[zsptrf_pu(i, k)] / d;
                    for (int j = 0; j < i; j++)
                        ap[zsptrf_pu(j, i)] -= ap[zsptrf_pu(j, k)] * factor;
                    ap[zsptrf_pu(i, i)] -= ap[zsptrf_pu(i, k)] * factor;
                    ap[zsptrf_pu(i, k)] = factor;
                }
            }
        }
    } else {
        for (int k = 0; k < nn; k++) {
            int pivot = k;
            double pivot_val = cabs(ap[zsptrf_pl(k, k, nn)]);
            for (int i = k + 1; i < nn; i++) {
                double val = cabs(ap[zsptrf_pl(i, k, nn)]);
                if (val > pivot_val) { pivot_val = val; pivot = i; }
            }
            ipiv[k] = (pivot == k) ? (k + 1) : -(pivot + 1);
            if (pivot_val == 0.0) { if (*info == 0) *info = k + 1; continue; }
            if (pivot != k) {
                for (int j = 0; j < k; j++) {
                    double _Complex t = ap[zsptrf_pl(pivot, j, nn)];
                    ap[zsptrf_pl(pivot, j, nn)] = ap[zsptrf_pl(k, j, nn)];
                    ap[zsptrf_pl(k, j, nn)] = t;
                }
                for (int j = k + 1; j < pivot; j++) {
                    double _Complex t = ap[zsptrf_pl(pivot, j, nn)];
                    ap[zsptrf_pl(pivot, j, nn)] = ap[zsptrf_pl(j, k, nn)];
                    ap[zsptrf_pl(j, k, nn)] = t;
                }
                double _Complex t = ap[zsptrf_pl(pivot, pivot, nn)];
                ap[zsptrf_pl(pivot, pivot, nn)] = ap[zsptrf_pl(k, k, nn)];
                ap[zsptrf_pl(k, k, nn)] = t;
            }
            if (k < nn - 1) {
                double _Complex d = ap[zsptrf_pl(k, k, nn)];
                for (int i = k + 1; i < nn; i++) {
                    double _Complex factor = ap[zsptrf_pl(i, k, nn)] / d;
                    for (int j = k + 1; j < i; j++)
                        ap[zsptrf_pl(i, j, nn)] -= ap[zsptrf_pl(j, k, nn)] * factor;
                    ap[zsptrf_pl(i, i, nn)] -= ap[zsptrf_pl(i, k, nn)] * factor;
                    ap[zsptrf_pl(i, k, nn)] = factor;
                }
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void zsptrf(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info) {
    zsptrf_(uplo, n, ap, ipiv, info);
}

