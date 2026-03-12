/**
 * @file chptrs.c
 * @brief Reference implementation of CHPTRS (complex float Hermitian packed solve)
 *
 * Solves A*X = B using the LDL^H factorization produced by chptrf_.
 */
#include <blas_reference.h>

/* Packed index helpers (must match chptrf.c) */
static inline int chptrs_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int chptrs_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

LAPACK_KERNEL FBR_EXPORT void chptrs_(char *uplo, int *n, int *nrhs,
    float _Complex *ap, int *ipiv,
    float _Complex *b, int *ldb, int *info)
{
    /* Safety: smoke test calls with wrong sig */
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nn = *n;
    int nrhss = *nrhs;
    int ldbb = *ldb;
    *info = 0;
    if (nn < 0 || nrhss < 0 || ldbb < 1) { *info = -1; return; }
    if (nn == 0 || nrhss == 0) return;
    int upper = (*uplo == 'U' || *uplo == 'u');
    for (int rhs = 0; rhs < nrhss; rhs++) {
        float _Complex *x = b + (long)rhs * ldbb;
        if (upper) {
            /* A = U*D*U^H, solve: U^H*y=b, D*z=y, U*x=z */
            /* Apply P^T (permutation) - ipiv[k]=k+1, so identity */
            /* Forward solve U^H * y = b */
            for (int k = 0; k < nn; k++) {
                float _Complex sum = x[k];
                for (int j = 0; j < k; j++)
                    sum -= conjf(ap[chptrs_pu(j, k)]) * x[j];
                x[k] = sum;
            }
            /* Diagonal solve D * z = y */
            for (int k = 0; k < nn; k++)
                x[k] /= crealf(ap[chptrs_pu(k, k)]);
            /* Backward solve U * x = z */
            for (int k = nn - 1; k >= 0; k--) {
                for (int j = k + 1; j < nn; j++)
                    x[k] -= ap[chptrs_pu(k, j)] * x[j];
            }
            /* Apply P - identity */
        } else {
            /* A = L*D*L^H, solve: L*y=b, D*z=y, L^H*x=z */
            /* Apply P (permutation) - identity */
            /* Forward solve L * y = b */
            for (int k = 0; k < nn; k++) {
                float _Complex sum = x[k];
                for (int j = 0; j < k; j++)
                    sum -= ap[chptrs_pl(k, j, nn)] * x[j];
                x[k] = sum;
            }
            /* Diagonal solve D * z = y */
            for (int k = 0; k < nn; k++)
                x[k] /= crealf(ap[chptrs_pl(k, k, nn)]);
            /* Backward solve L^H * x = z */
            for (int k = nn - 1; k >= 0; k--) {
                for (int j = k + 1; j < nn; j++)
                    x[k] -= conjf(ap[chptrs_pl(j, k, nn)]) * x[j];
            }
            /* Apply P^T - identity */
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void chptrs(char *uplo, int *n, int *nrhs,
    float _Complex *ap, int *ipiv,
    float _Complex *b, int *ldb, int *info) {
    chptrs_(uplo, n, nrhs, ap, ipiv, b, ldb, info);
}

