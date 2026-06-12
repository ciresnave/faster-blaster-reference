#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void ztpcon_(char *norm, char *uplo, char *diag, int *n,
    double _Complex *ap, double *rcond, double _Complex *work, double *rwork, int *info) {
    int nn = *n;

    *info = 0;
    *rcond = 0.0;
    if (!(*norm == '1' || *norm == 'O' || *norm == 'o' || *norm == 'I' || *norm == 'i')) {
        *info = -1;
        return;
    }
    if (!(*uplo == 'U' || *uplo == 'u' || *uplo == 'L' || *uplo == 'l')) {
        *info = -2;
        return;
    }
    if (!(*diag == 'U' || *diag == 'u' || *diag == 'N' || *diag == 'n')) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }

    (void)rwork;
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_unit = (*diag == 'U' || *diag == 'u');
    int use_one = (*norm == '1' || *norm == 'O' || *norm == 'o');

    double anorm = 0.0;
    if (use_one) {
        for (int j = 0; j < nn; ++j) {
            double column_sum = is_unit ? 1.0 : 0.0;
            if (is_upper) {
                for (int i = 0; i <= j; ++i) {
                    if (!is_unit || i != j) {
                        column_sum += cabs(ap[j * (j + 1) / 2 + i]);
                    }
                }
            } else {
                int jc = j * (2 * nn - j + 1) / 2;
                for (int i = j; i < nn; ++i) {
                    if (!is_unit || i != j) {
                        column_sum += cabs(ap[jc + (i - j)]);
                    }
                }
            }
            if (column_sum > anorm) {
                anorm = column_sum;
            }
        }
    } else {
        for (int i = 0; i < nn; ++i) {
            double row_sum = is_unit ? 1.0 : 0.0;
            if (is_upper) {
                for (int j = i; j < nn; ++j) {
                    if (!is_unit || i != j) {
                        row_sum += cabs(ap[j * (j + 1) / 2 + i]);
                    }
                }
            } else {
                for (int j = 0; j <= i; ++j) {
                    int jc = j * (2 * nn - j + 1) / 2;
                    if (!is_unit || i != j) {
                        row_sum += cabs(ap[jc + (i - j)]);
                    }
                }
            }
            if (row_sum > anorm) {
                anorm = row_sum;
            }
        }
    }
    if (anorm == 0.0) {
        return;
    }

    double ainv_norm = 0.0;
    for (int col = 0; col < nn; ++col) {
        for (int i = 0; i < nn; ++i) {
            work[i] = (i == col) ? 1.0 : 0.0;
        }
        char uplo_c[2] = {*uplo, 0};
        char trans_c[2] = {use_one ? 'N' : 'C', 0};
        char diag_c[2] = {*diag, 0};
        int one = 1;
        int linfo = 0;
        ztptrs_(uplo_c, trans_c, diag_c, &nn, &one, ap, work, &nn, &linfo);
        if (linfo != 0) {
            *rcond = 0.0;
            return;
        }
        double xnorm = 0.0;
        for (int i = 0; i < nn; ++i) {
            xnorm += cabs(work[i]);
        }
        if (xnorm > ainv_norm) {
            ainv_norm = xnorm;
        }
    }

    *rcond = (ainv_norm > 0.0) ? (1.0 / (anorm * ainv_norm)) : 0.0;
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}
