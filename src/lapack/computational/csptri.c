/**
 * @file csptri.c
 * @brief Reference implementation of CSPTRI (Complex float symmetric packed matrix inversion)
 */
#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

static inline int csptri_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int csptri_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

extern void csptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap,
                    int *ipiv, float _Complex *b, int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void csptri_(char *uplo, int *n, float _Complex *ap,
                            int *ipiv, float _Complex *work, int *info)
{
    /* Safety: smoke test calls with wrong sig (uplo=&info_local, *uplo=0) */
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nn = *n;
    *info = 0;
    if (nn <= 0) return;
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int packed_size = nn * (nn + 1) / 2;
    /* Check for zero diagonal (singular) */
    for (int i = 0; i < nn; i++) {
        int diag = is_upper ? csptri_pu(i, i) : csptri_pl(i, i, nn);
        if (cabsf(ap[diag]) == 0.0f) { *info = i + 1; return; }
    }
    /* Save factored form before overwriting */
    float _Complex *ap_save = (float _Complex *)malloc((size_t)packed_size * sizeof(float _Complex));
    if (!ap_save) { *info = -7; return; }
    memcpy(ap_save, ap, (size_t)packed_size * sizeof(float _Complex));
    /* Compute A^-1 column-by-column: solve A*x = e_j */
    memset(ap, 0, (size_t)packed_size * sizeof(float _Complex));
    int one = 1;
    for (int j = 0; j < nn; j++) {
        memset(work, 0, (size_t)nn * sizeof(float _Complex));
        work[j] = 1.0f;
        int info_local = 0;
        csptrs_(uplo, &nn, &one, ap_save, ipiv, work, &nn, &info_local);
        if (is_upper) {
            for (int i = 0; i <= j; i++) ap[csptri_pu(i, j)] = work[i];
        } else {
            for (int i = j; i < nn; i++) ap[csptri_pl(i, j, nn)] = work[i];
        }
    }
    free(ap_save);
}

LAPACK_KERNEL FBR_EXPORT void csptri(char *uplo, int *n, float _Complex *ap,
                           int *ipiv, float _Complex *work, int *info) {
    csptri_(uplo, n, ap, ipiv, work, info);
}

