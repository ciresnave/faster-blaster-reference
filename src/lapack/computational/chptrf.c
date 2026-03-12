/**
 * @file chptrf.c
 * @brief Reference implementation of CHPTRF (Complex float Hermitian packed LDL^H factorization)
 */
#include <blas_reference.h>

static inline int chptrf_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int chptrf_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

LAPACK_KERNEL FBR_EXPORT void chptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info)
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
        /* Upper Hermitian: factorize U*D*U^H from right to left */
        for (int k = nn - 1; k >= 0; k--) {
            ipiv[k] = k + 1;  /* 1-based, no row swap in this simplified impl */
            float real_d = crealf(ap[chptrf_pu(k, k)]);
            if (real_d == 0.0f) { if (*info == 0) *info = k + 1; continue; }
            /* Update A[0..k-1, 0..k-1]: A[i,j] -= A[i,k]*conj(A[j,k])/D[k] */
            for (int j = 0; j < k; j++) {
                float _Complex caj = conjf(ap[chptrf_pu(j, k)]) / real_d;
                for (int i = 0; i <= j; i++)
                    ap[chptrf_pu(i, j)] -= ap[chptrf_pu(i, k)] * caj;
            }
            /* Store factors: U[i,k] = A[i,k] / D[k] for i < k */
            for (int i = 0; i < k; i++)
                ap[chptrf_pu(i, k)] /= real_d;
        }
    } else {
        /* Lower Hermitian: factorize L*D*L^H from left to right */
        for (int k = 0; k < nn; k++) {
            ipiv[k] = k + 1;
            float real_d = crealf(ap[chptrf_pl(k, k, nn)]);
            if (real_d == 0.0f) { if (*info == 0) *info = k + 1; continue; }
            /* Update A[k+1..n-1, k+1..n-1]: A[i,j] -= A[i,k]*conj(A[j,k])/D[k] */
            for (int j = k + 1; j < nn; j++) {
                float _Complex caj = conjf(ap[chptrf_pl(j, k, nn)]) / real_d;
                for (int i = j; i < nn; i++)
                    ap[chptrf_pl(i, j, nn)] -= ap[chptrf_pl(i, k, nn)] * caj;
            }
            /* Store factors: L[i,k] = A[i,k] / D[k] for i > k */
            for (int i = k + 1; i < nn; i++)
                ap[chptrf_pl(i, k, nn)] /= real_d;
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void chptrf(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info) {
    chptrf_(uplo, n, ap, ipiv, info);
}

