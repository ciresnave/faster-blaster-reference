/**
 * @file zhptrf.c
 * @brief Reference implementation of ZHPTRF (Complex double Hermitian packed LDL^H factorization)
 */
#include <blas_reference.h>

static inline int zhptrf_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int zhptrf_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

LAPACK_KERNEL FBR_EXPORT void zhptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info)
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
            ipiv[k] = k + 1;
            double real_d = creal(ap[zhptrf_pu(k, k)]);
            if (real_d == 0.0) { if (*info == 0) *info = k + 1; continue; }
            for (int j = 0; j < k; j++) {
                double _Complex caj = conj(ap[zhptrf_pu(j, k)]) / real_d;
                for (int i = 0; i <= j; i++)
                    ap[zhptrf_pu(i, j)] -= ap[zhptrf_pu(i, k)] * caj;
            }
            for (int i = 0; i < k; i++)
                ap[zhptrf_pu(i, k)] /= real_d;
        }
    } else {
        for (int k = 0; k < nn; k++) {
            ipiv[k] = k + 1;
            double real_d = creal(ap[zhptrf_pl(k, k, nn)]);
            if (real_d == 0.0) { if (*info == 0) *info = k + 1; continue; }
            for (int j = k + 1; j < nn; j++) {
                double _Complex caj = conj(ap[zhptrf_pl(j, k, nn)]) / real_d;
                for (int i = j; i < nn; i++)
                    ap[zhptrf_pl(i, j, nn)] -= ap[zhptrf_pl(i, k, nn)] * caj;
            }
            for (int i = k + 1; i < nn; i++)
                ap[zhptrf_pl(i, k, nn)] /= real_d;
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void zhptrf(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info) {
    zhptrf_(uplo, n, ap, ipiv, info);
}

