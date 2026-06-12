/**
 * @file ssptri.c
 * @brief Reference implementation of SSPTRI (Float symmetric packed matrix inversion)
 */
#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

static inline int ssptri_pu(int i, int j) {
    return j * (j + 1) / 2 + i;
}
static inline int ssptri_pl(int i, int j, int n) {
    return i * (2 * n - i + 1) / 2 + j;
}

extern void ssptrs_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void ssptri_(const char *uplo, const int *n, float *ap, const int *ipiv,
             float *work, int *info) {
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
        int diag = is_upper ? ssptri_pu(i, i) : ssptri_pl(i, i, nn);
        if (ap[diag] == 0.0F) {
            *info = i + 1;
            return;
        }
    }
    /* Save factored form before overwriting */
    float *ap_save = (float *)malloc((size_t)packed_size * sizeof(float));
    if (!ap_save) {
        *info = -7;
        return;
    }
    memcpy(ap_save, ap, (size_t)packed_size * sizeof(float));
    /* Compute A^-1 column-by-column: solve A*x = e_j */
    memset(ap, 0, (size_t)packed_size * sizeof(float));
    int one = 1;
    for (int j = 0; j < nn; j++) {
        memset(work, 0, (size_t)nn * sizeof(float));
        work[j] = 1.0F;
        int info_local = 0;
        ssptrs_(&uplo_c, &nn, &one, ap_save, (int *)ipiv, work, &nn, &info_local);
        if (is_upper) {
            for (int i = 0; i <= j; i++)
                ap[ssptri_pu(i, j)] = work[i];
        } else {
            for (int i = j; i < nn; i++)
                ap[ssptri_pl(i, j, nn)] = work[i];
        }
    }
    free(ap_save);
}
