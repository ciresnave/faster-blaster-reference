/**
 * @file zsptri.c
 * @brief Reference implementation of ZSPTRI (Complex double symmetric packed matrix inversion)
 */
#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

static inline int zsptri_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int zsptri_pl(int i, int j, int n) { return i * (2 * n - i + 1) / 2 + j; }

extern void zsptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap,
                    int *ipiv, double _Complex *b, int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void zsptri_(char *uplo, int *n, double _Complex *ap,
                            int *ipiv, double _Complex *work, int *info)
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
        int diag = is_upper ? zsptri_pu(i, i) : zsptri_pl(i, i, nn);
        if (cabs(ap[diag]) == 0.0) { *info = i + 1; return; }
    }
    /* Save factored form before overwriting */
    double _Complex *ap_save = (double _Complex *)malloc((size_t)packed_size * sizeof(double _Complex));
    if (!ap_save) { *info = -7; return; }
    memcpy(ap_save, ap, (size_t)packed_size * sizeof(double _Complex));
    /* Compute A^-1 column-by-column: solve A*x = e_j */
    memset(ap, 0, (size_t)packed_size * sizeof(double _Complex));
    int one = 1;
    for (int j = 0; j < nn; j++) {
        memset(work, 0, (size_t)nn * sizeof(double _Complex));
        work[j] = 1.0;
        int info_local = 0;
        zsptrs_(uplo, &nn, &one, ap_save, ipiv, work, &nn, &info_local);
        if (is_upper) {
            for (int i = 0; i <= j; i++) ap[zsptri_pu(i, j)] = work[i];
        } else {
            for (int i = j; i < nn; i++) ap[zsptri_pl(i, j, nn)] = work[i];
        }
    }
    free(ap_save);
}

LAPACK_KERNEL FBR_EXPORT void zsptri(char *uplo, int *n, double _Complex *ap,
                           int *ipiv, double _Complex *work, int *info) {
    zsptri_(uplo, n, ap, ipiv, work, info);
}

