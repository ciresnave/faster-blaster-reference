/* ztrtrs - Solve triangular system AX=B (or A^T X=B or A^H X=B) for complex double */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ztrtrs_(const char *uplo, const char *trans, const char *diag,
    int *n, int *nrhs, const double _Complex *a, int *lda,
    double _Complex *b, int *ldb, int *info)
{
    int nn = *n, nr = *nrhs, ldav = *lda, ldbv = *ldb;
    *info = 0;
    if (nn <= 0 || nr <= 0)
        return;

    int lo = (*uplo == 'L' || *uplo == 'l');
    int nt = (*trans == 'N' || *trans == 'n');
    int nc = (*trans == 'C' || *trans == 'c');
    int uni = (*diag == 'U' || *diag == 'u');

    if (!uni) {
        for (int i = 0; i < nn; i++) {
            if (creal(a[i + i * ldav]) == 0.0 && cimag(a[i + i * ldav]) == 0.0) {
                *info = i + 1;
                return;
            }
        }
    }

    for (int j = 0; j < nr; j++) {
        double _Complex *bj = b + j * ldbv;
        if (nt) {
            if (lo) {
                for (int i = 0; i < nn; i++) {
                    double _Complex s = bj[i];
                    for (int k = 0; k < i; k++)
                        s -= a[i + k * ldav] * bj[k];
                    bj[i] = uni ? s : s / a[i + i * ldav];
                }
            } else {
                for (int i = nn - 1; i >= 0; i--) {
                    double _Complex s = bj[i];
                    for (int k = i + 1; k < nn; k++)
                        s -= a[i + k * ldav] * bj[k];
                    bj[i] = uni ? s : s / a[i + i * ldav];
                }
            }
        } else if (nc) {
            if (lo) {
                for (int i = nn - 1; i >= 0; i--) {
                    double _Complex s = bj[i];
                    for (int k = i + 1; k < nn; k++)
                        s -= conj(a[k + i * ldav]) * bj[k];
                    bj[i] = uni ? s : s / conj(a[i + i * ldav]);
                }
            } else {
                for (int i = 0; i < nn; i++) {
                    double _Complex s = bj[i];
                    for (int k = 0; k < i; k++)
                        s -= conj(a[k + i * ldav]) * bj[k];
                    bj[i] = uni ? s : s / conj(a[i + i * ldav]);
                }
            }
        } else {
            if (lo) {
                for (int i = nn - 1; i >= 0; i--) {
                    double _Complex s = bj[i];
                    for (int k = i + 1; k < nn; k++)
                        s -= a[k + i * ldav] * bj[k];
                    bj[i] = uni ? s : s / a[i + i * ldav];
                }
            } else {
                for (int i = 0; i < nn; i++) {
                    double _Complex s = bj[i];
                    for (int k = 0; k < i; k++)
                        s -= a[k + i * ldav] * bj[k];
                    bj[i] = uni ? s : s / a[i + i * ldav];
                }
            }
        }
    }
}

FBR_EXPORT void ztrtrs(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                       const double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info) {
    ztrtrs_(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info);
}
