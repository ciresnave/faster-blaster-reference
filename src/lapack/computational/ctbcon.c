#include <blas_reference.h>
#include <math.h>

/* CTBCON - Condition number of complex triangular band matrix.
   rcond, rwork are float*. */
LAPACK_KERNEL FBR_EXPORT void ctbcon_(char *norm, char *uplo, char *diag, int *n, int *kd,
    float _Complex *ab, int *ldab, float *rcond, float _Complex *work, float *rwork, int *info) {
    int nn;
    int kd_v;
    int ldab_v;
    int is_upper;
    int is_unit;
    int use_one;
    float anorm;
    float ainv_norm;

    if (!norm || !uplo || !diag || !n || !kd || !ldab || !rcond || !info) {
        return;
    }

    *info = 0;
    *rcond = 0.0F;
    if (*norm != '1' && *norm != 'O' && *norm != 'o' && *norm != 'I' && *norm != 'i') {
        *info = -1;
        return;
    }
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -2;
        return;
    }
    if (*diag != 'N' && *diag != 'n' && *diag != 'U' && *diag != 'u') {
        *info = -3;
        return;
    }

    nn = *n;
    kd_v = *kd;
    ldab_v = *ldab;
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (kd_v < 0) {
        *info = -5;
        return;
    }
    if (ldab_v < kd_v + 1) {
        *info = -7;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0F;
        return;
    }

    is_upper = (*uplo == 'U' || *uplo == 'u');
    is_unit = (*diag == 'U' || *diag == 'u');
    use_one = (*norm == '1' || *norm == 'O' || *norm == 'o');

    anorm = 0.0F;
    if (use_one) {
        int j;

        for (j = 0; j < nn; ++j) {
            int i;
            float column_sum = is_unit ? 1.0F : 0.0F;
            int row_start = (j - kd_v > 0) ? (j - kd_v) : 0;

            for (i = row_start; i <= j; ++i) {
                if (!is_unit || i != j) {
                    column_sum += cabsf(ab[(kd_v + i - j) + (long)j * ldab_v]);
                }
            }
            if (column_sum > anorm) {
                anorm = column_sum;
            }
        }
    } else {
        int i;

        for (i = 0; i < nn; ++i) {
            int j;
            float row_sum = is_unit ? 1.0F : 0.0F;

            if (is_upper) {
                int column_stop = (i + kd_v < nn - 1) ? (i + kd_v) : (nn - 1);

                for (j = i; j <= column_stop; ++j) {
                    if (!is_unit || i != j) {
                        row_sum += cabsf(ab[(kd_v + i - j) + (long)j * ldab_v]);
                    }
                }
            } else {
                int column_start = (i - kd_v > 0) ? (i - kd_v) : 0;

                for (j = column_start; j <= i; ++j) {
                    if (!is_unit || i != j) {
                        row_sum += cabsf(ab[(i - j) + (long)j * ldab_v]);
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

    ainv_norm = 0.0F;
    {
        int col;

        for (col = 0; col < nn; ++col) {
            char uplo_c[2] = {*uplo, 0};
            char trans_c[2] = {'N', 0};
            char diag_c[2] = {*diag, 0};
            int one = 1;
            int linfo = 0;
            int i;
            float xnorm = 0.0F;

            for (i = 0; i < nn; ++i) {
                work[i] = (i == col) ? (1.0F + 0.0F * _Complex_I) : (0.0F + 0.0F * _Complex_I);
            }
            ctbtrs_(uplo_c, trans_c, diag_c, &nn, &kd_v, &one, ab, &ldab_v, work, &nn, &linfo);
            if (linfo != 0) {
                *rcond = 0.0F;
                return;
            }
            for (i = 0; i < nn; ++i) {
                xnorm += cabsf(work[i]);
            }
            if (xnorm > ainv_norm) {
                ainv_norm = xnorm;
            }
        }
    }

    if (rwork) {
        rwork[0] = ainv_norm;
    }
    *rcond = (ainv_norm > 0.0F) ? (float)(1.0 / ((double)anorm * (double)ainv_norm)) : 0.0F;
}
