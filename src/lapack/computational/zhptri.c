/**
 * @file zhptri.c
 * @brief Reference implementation of ZHPTRI (complex double Hermitian packed matrix inversion)
 */
#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

extern void zhptrs_(char *uplo, int *n, int *nrhs,
    double _Complex *ap, int *ipiv,
    double _Complex *b, int *ldb, int *info);

static inline int zhptri_pu(int i, int j) { return j * (j + 1) / 2 + i; }
static inline int zhptri_pl(int i, int j, int n) {
    return j * (2 * n - j + 1) / 2 + (i - j);
}

LAPACK_KERNEL FBR_EXPORT void zhptri_(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info)
{
    int nn;
    int upper;
    int packed_size;
    int one = 1;
    int info2 = 0;

    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }

    nn = *n;
    *info = 0;
    if (nn < 0) { *info = -2; return; }
    if (nn == 0) return;
    upper = (*uplo == 'U' || *uplo == 'u');
    packed_size = nn * (nn + 1) / 2;
    for (int k = 0; k < nn; k++) {
        int diag = upper ? zhptri_pu(k, k) : zhptri_pl(k, k, nn);
        if (cabs(ap[diag]) == 0.0) { *info = k + 1; return; }
    }
    double _Complex *ap_fac = (double _Complex *)malloc(
        (size_t)packed_size * sizeof(double _Complex));
    if (!ap_fac) { *info = -7; return; }
    memcpy(ap_fac, ap, (size_t)packed_size * sizeof(double _Complex));
    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < nn; i++) work[i] = 0.0;
        work[j] = 1.0;
        zhptrs_(uplo, &nn, &one, ap_fac, ipiv, work, &nn, &info2);
        if (info2 != 0) break;
        if (upper) {
            for (int i = 0; i <= j; i++)
                ap[zhptri_pu(i, j)] = work[i];
        } else {
            for (int i = j; i < nn; i++)
                ap[zhptri_pl(i, j, nn)] = work[i];
        }
    }
    free(ap_fac);
    if (info2 != 0) *info = info2;
}

