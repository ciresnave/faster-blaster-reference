/* ctrtrs - Solve triangular system AX=B (or A^T X=B or A^H X=B) for complex single */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ctrtrs_(const char *uplo, const char *trans, const char *diag,
    int *n, int *nrhs, const float _Complex *a, int *lda,
    float _Complex *b, int *ldb, int *info)
{
    int nn = *n, nr = *nrhs, ldav = *lda, ldbv = *ldb;
    char uplo_val = *uplo;
    char trans_val = *trans;
    char diag_val = *diag;
    int is_upper = (uplo_val == 'U' || uplo_val == 'u');
    int lo = (uplo_val == 'L' || uplo_val == 'l');
    int nt = (trans_val == 'N' || trans_val == 'n');
    int nc = (trans_val == 'C' || trans_val == 'c');
    int tt = (trans_val == 'T' || trans_val == 't');
    int uni = (diag_val == 'U' || diag_val == 'u');
    int nonunit = (diag_val == 'N' || diag_val == 'n');

    *info = 0;
    if (!is_upper && !lo) {
        *info = -1;
        return;
    }
    if (!nt && !tt && !nc) {
        *info = -2;
        return;
    }
    if (!uni && !nonunit) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (nr < 0) {
        *info = -5;
        return;
    }
    if (ldav < ((nn > 1) ? nn : 1)) {
        *info = -7;
        return;
    }
    if (ldbv < ((nn > 1) ? nn : 1)) {
        *info = -9;
        return;
    }
    if (nn == 0 || nr == 0)
        return;

    /* Check for zero diagonal if non-unit */
    if (!uni) {
        for (int i = 0; i < nn; i++) {
            if (crealf(a[i + i * ldav]) == 0.0f && cimagf(a[i + i * ldav]) == 0.0f) {
                *info = i + 1;
                return;
            }
        }
    }

    for (int j = 0; j < nr; j++) {
        float _Complex *bj = b + j * ldbv;
        if (nt) {
            /* No-transpose: A*x = b */
            if (lo) {
                for (int i = 0; i < nn; i++) {
                    float _Complex s = bj[i];
                    for (int k = 0; k < i; k++)
                        s -= a[i + k * ldav] * bj[k];
                    bj[i] = uni ? s : s / a[i + i * ldav];
                }
            } else {
                for (int i = nn - 1; i >= 0; i--) {
                    float _Complex s = bj[i];
                    for (int k = i + 1; k < nn; k++)
                        s -= a[i + k * ldav] * bj[k];
                    bj[i] = uni ? s : s / a[i + i * ldav];
                }
            }
        } else if (nc) {
            /* Conjugate-transpose: A^H x = b */
            if (lo) {
                for (int i = nn - 1; i >= 0; i--) {
                    float _Complex s = bj[i];
                    for (int k = i + 1; k < nn; k++)
                        s -= conjf(a[k + i * ldav]) * bj[k];
                    bj[i] = uni ? s : s / conjf(a[i + i * ldav]);
                }
            } else {
                for (int i = 0; i < nn; i++) {
                    float _Complex s = bj[i];
                    for (int k = 0; k < i; k++)
                        s -= conjf(a[k + i * ldav]) * bj[k];
                    bj[i] = uni ? s : s / conjf(a[i + i * ldav]);
                }
            }
        } else {
            /* Transpose: A^T x = b */
            if (lo) {
                for (int i = nn - 1; i >= 0; i--) {
                    float _Complex s = bj[i];
                    for (int k = i + 1; k < nn; k++)
                        s -= a[k + i * ldav] * bj[k];
                    bj[i] = uni ? s : s / a[i + i * ldav];
                }
            } else {
                for (int i = 0; i < nn; i++) {
                    float _Complex s = bj[i];
                    for (int k = 0; k < i; k++)
                        s -= a[k + i * ldav] * bj[k];
                    bj[i] = uni ? s : s / a[i + i * ldav];
                }
            }
        }
    }
}

