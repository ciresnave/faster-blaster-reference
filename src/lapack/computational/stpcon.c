/**
 * @file stpcon.c
 * @brief Reference implementation of STPCON (Single packed triangular condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void stpcon_(char *norm_ch, char *uplo, char *diag, int *n, float *ap, float *rcond,
                                      float *work, int *iwork, int *info) {
    int nn = *n;

    *info = 0;
    *rcond = 0.0F;
    if (!(*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o' || *norm_ch == 'I' || *norm_ch == 'i')) {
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
        *rcond = 1.0F;
        return;
    }

    (void)iwork;
    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_unit  = (*diag == 'U' || *diag == 'u');
    int use_one  = (*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o');

    float anorm = 0.0F;
    if (use_one) {
        for (int j = 0; j < nn; j++) {
            float column_sum = is_unit ? 1.0F : 0.0F;
            if (is_upper) {
                for (int i = 0; i <= j; i++) {
                    if (!is_unit || i != j) {
                        column_sum += (float)fabs((double)ap[j * (j + 1) / 2 + i]);
                    }
                }
            } else {
                int jc = j * (2 * nn - j + 1) / 2;
                for (int i = j; i < nn; i++) {
                    if (!is_unit || i != j) {
                        column_sum += (float)fabs((double)ap[jc + (i - j)]);
                    }
                }
            }
            if (column_sum > anorm) {
                anorm = column_sum;
            }
        }
    } else {
        for (int i = 0; i < nn; i++) {
            float row_sum = is_unit ? 1.0F : 0.0F;
            if (is_upper) {
                for (int j = i; j < nn; j++) {
                    if (!is_unit || i != j) {
                        row_sum += (float)fabs((double)ap[j * (j + 1) / 2 + i]);
                    }
                }
            } else {
                for (int j = 0; j <= i; j++) {
                    int jc = j * (2 * nn - j + 1) / 2;
                    if (!is_unit || i != j) {
                        row_sum += (float)fabs((double)ap[jc + (i - j)]);
                    }
                }
            }
            if (row_sum > anorm) {
                anorm = row_sum;
            }
        }
    }
    if (anorm == 0.0F) {
        return;
    }

    float ainv_norm = 0.0F;
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) {
            work[i] = (i == col) ? 1.0F : 0.0F;
        }
        char uplo_c[2] = {*uplo, 0};
        char trans_c[2] = {use_one ? 'N' : 'T', 0};
        char diag_c[2] = {*diag, 0};
        int one = 1, linfo = 0;
        stptrs_(uplo_c, trans_c, diag_c, &nn, &one, ap, work, &nn, &linfo);
        if (linfo != 0) {
            *rcond = 0.0F;
            return;
        }
        float xnorm = 0.0F;
        for (int i = 0; i < nn; i++) {
            xnorm += (float)fabs((double)work[i]);
        }
        if (xnorm > ainv_norm) {
            ainv_norm = xnorm;
        }
    }
    *rcond = (ainv_norm > 0.0F) ? (float)(1.0 / ((double)anorm * (double)ainv_norm)) : 0.0F;
    if (*rcond > 1.0F) {
        *rcond = 1.0F;
    }
}
