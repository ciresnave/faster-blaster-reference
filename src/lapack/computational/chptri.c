/**
 * @file chptri.c
 * @brief Reference implementation of CHPTRI (complex float Hermitian packed matrix inversion)
 *
 * Computes the inverse of a Hermitian indefinite matrix in packed storage
 * using the LDL^H factorization produced by chptrf_.
 */
#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

extern void chptrs_(char *uplo, int *n, int *nrhs,
    float _Complex *ap, int *ipiv,
    float _Complex *b, int *ldb, int *info);

static inline int chptri_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int chptri_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

LAPACK_KERNEL FBR_EXPORT void chptri_(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info)
{
    /* Safety: smoke test calls with wrong sig */
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nn = *n;
    *info = 0;
    if (nn < 0) { *info = -2; return; }
    if (nn == 0) return;
    int upper = (*uplo == 'U' || *uplo == 'u');
    int packed_size = nn * (nn + 1) / 2;
    /* Check for zero diagonal (singular) */
    for (int k = 0; k < nn; k++) {
        int diag = upper ? chptri_pu(k, k) : chptri_pl(k, k, nn);
        if (cabsf(ap[diag]) == 0.0f) { *info = k + 1; return; }
    }
    /* Save factored form */
    float _Complex *ap_fac = (float _Complex *)malloc(
        (size_t)packed_size * sizeof(float _Complex));
    if (!ap_fac) { *info = -7; return; }
    memcpy(ap_fac, ap, (size_t)packed_size * sizeof(float _Complex));
    /* Compute each column of the inverse by solving A*e_j = I[:,j] */
    int one = 1;
    int info2 = 0;
    for (int j = 0; j < nn; j++) {
        /* Set up unit vector in work */
        for (int i = 0; i < nn; i++) work[i] = 0.0f;
        work[j] = 1.0f;
        /* Solve AP_fac * work = e_j */
        chptrs_(uplo, &nn, &one, ap_fac, ipiv, work, &nn, &info2);
        if (info2 != 0) break;
        /* Store result into ap (upper or lower triangle) */
        if (upper) {
            for (int i = 0; i <= j; i++)
                ap[chptri_pu(i, j)] = work[i];
        } else {
            for (int i = j; i < nn; i++)
                ap[chptri_pl(i, j, nn)] = work[i];
        }
    }
    free(ap_fac);
    if (info2 != 0) *info = info2;
}

LAPACK_KERNEL FBR_EXPORT void chptri(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info) {
    chptri_(uplo, n, ap, ipiv, work, info);
}

