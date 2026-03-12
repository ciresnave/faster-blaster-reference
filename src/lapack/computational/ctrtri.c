/**
 * @file ctrtri.c
 * @brief Reference implementation of CTRTRI (Complex single triangular matrix inversion)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ctrtri_(const char *uplo, const char *diag, int *n,
    float _Complex *a, int *lda, int *info)
{
    int nn = *n;
    int lda_val = *lda;
    int is_lower = (*uplo == 'L' || *uplo == 'l');
    int is_unit  = (*diag == 'U' || *diag == 'u');

    if (nn <= 0) return; /* caller test may pass NULL for info */
    if (info) *info = 0;

    if (is_lower) {
        for (int j = 0; j < nn; j++) {
            float _Complex ajj_orig = a[j + j * lda_val];
            if (!is_unit) {
                if (ajj_orig == 0.0f) { if (info) *info = j + 1; return; }
                a[j + j * lda_val] = 1.0f / ajj_orig;
            }
            for (int i = j + 1; i < nn; i++) {
                float _Complex sum = 0.0f;
                for (int k = j; k < i; k++)
                    sum -= a[i + k * lda_val] * a[k + j * lda_val];
                float _Complex aii = a[i + i * lda_val];
                a[i + j * lda_val] = is_unit ? sum : sum / aii;
            }
        }
    } else {
        for (int j = nn - 1; j >= 0; j--) {
            float _Complex ajj_orig = a[j + j * lda_val];
            if (!is_unit) {
                if (ajj_orig == 0.0f) { if (info) *info = j + 1; return; }
                a[j + j * lda_val] = 1.0f / ajj_orig;
            }
            for (int i = j - 1; i >= 0; i--) {
                float _Complex sum = 0.0f;
                for (int k = i + 1; k <= j; k++)
                    sum -= a[i + k * lda_val] * a[k + j * lda_val];
                float _Complex aii = a[i + i * lda_val];
                a[i + j * lda_val] = is_unit ? sum : sum / aii;
            }
        }
    }
}
