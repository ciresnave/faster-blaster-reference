/**
 * @file ztrtri.c
 * @brief Reference implementation of ZTRTRI (Complex double triangular matrix inversion)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ztrtri_(const char *uplo, const char *diag, int *n,
    double _Complex *a, int *lda, int *info)
{
    int nn = *n;
    int lda_val = *lda;
    char uplo_val = *uplo;
    char diag_val = *diag;

    if (info) {
        *info = 0;
    }

    if (!(uplo_val == 'U' || uplo_val == 'u' || uplo_val == 'L' || uplo_val == 'l')) {
        if (info) {
            *info = -1;
        }
        return;
    }

    if (!(diag_val == 'N' || diag_val == 'n' || diag_val == 'U' || diag_val == 'u')) {
        if (info) {
            *info = -2;
        }
        return;
    }

    if (nn < 0) {
        if (info) {
            *info = -3;
        }
        return;
    }

    if (lda_val < ((nn > 1) ? nn : 1)) {
        if (info) {
            *info = -5;
        }
        return;
    }

    if (nn == 0) {
        return;
    }

    int is_lower = (uplo_val == 'L' || uplo_val == 'l');
    int is_unit = (diag_val == 'U' || diag_val == 'u');

    if (is_lower) {
        for (int j = 0; j < nn; j++) {
            double _Complex ajj_orig = a[j + j * lda_val];
            if (!is_unit) {
                if (ajj_orig == 0.0) { if (info) *info = j + 1; return; }
                a[j + j * lda_val] = 1.0 / ajj_orig;
            }
            for (int i = j + 1; i < nn; i++) {
                double _Complex sum = 0.0;
                for (int k = j; k < i; k++)
                    sum -= a[i + k * lda_val] * a[k + j * lda_val];
                double _Complex aii = a[i + i * lda_val];
                a[i + j * lda_val] = is_unit ? sum : sum / aii;
            }
        }
    } else {
        for (int j = nn - 1; j >= 0; j--) {
            double _Complex ajj_orig = a[j + j * lda_val];
            if (!is_unit) {
                if (ajj_orig == 0.0) { if (info) *info = j + 1; return; }
                a[j + j * lda_val] = 1.0 / ajj_orig;
            }
            for (int i = j - 1; i >= 0; i--) {
                double _Complex sum = 0.0;
                for (int k = i + 1; k <= j; k++)
                    sum -= a[i + k * lda_val] * a[k + j * lda_val];
                double _Complex aii = a[i + i * lda_val];
                a[i + j * lda_val] = is_unit ? sum : sum / aii;
            }
        }
    }
}
