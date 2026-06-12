/**
 * @file dsptri.c
 * @brief Reference implementation of DSPTRI (Double symmetric packed matrix inversion)
 */
#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

static inline int dsptri_pu(int i, int j) {
    return j * (j + 1) / 2 + i;
}
static inline int dsptri_pl(int i, int j, int n) {
    return i * (2 * n - i + 1) / 2 + j;
}

extern void dsptrs_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void dsptri_(const char *uplo, const int *n, double *ap, const int *ipiv,
             double *work, int *info) {
    char uplo_c;
    int nn;
    int is_upper;
    int packed_size;

    if (!uplo || !n || !info) {
        return;
    }

    *info = 0;
    uplo_c = *uplo;
    if (uplo_c != 'U' && uplo_c != 'u' && uplo_c != 'L' && uplo_c != 'l') {
        *info = -1;
        return;
    }

    nn = *n;
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (nn == 0) {
        return;
    }

    is_upper = (uplo_c == 'U' || uplo_c == 'u');
    packed_size = nn * (nn + 1) / 2;
    /* Check for zero diagonal (singular) */
    for (int i = 0; i < nn; i++) {
        int diag = is_upper ? dsptri_pu(i, i) : dsptri_pl(i, i, nn);
        if (ap[diag] == 0.0) {
            *info = i + 1;
            return;
        }
    }
    /* Save factored form before overwriting */
    double *ap_save = (double *)malloc((size_t)packed_size * sizeof(double));
    if (!ap_save) {
        *info = -7;
        return;
    }
    memcpy(ap_save, ap, (size_t)packed_size * sizeof(double));
    /* Compute A^-1 column-by-column: solve A*x = e_j */
    memset(ap, 0, (size_t)packed_size * sizeof(double));
    int one = 1;
    for (int j = 0; j < nn; j++) {
        memset(work, 0, (size_t)nn * sizeof(double));
        work[j] = 1.0;
        int info_local = 0;
        dsptrs_(&uplo_c, &nn, &one, ap_save, (int *)ipiv, work, &nn, &info_local);
        if (is_upper) {
            for (int i = 0; i <= j; i++)
                ap[dsptri_pu(i, j)] = work[i];
        } else {
            for (int i = j; i < nn; i++)
                ap[dsptri_pl(i, j, nn)] = work[i];
        }
    }
    free(ap_save);
}
