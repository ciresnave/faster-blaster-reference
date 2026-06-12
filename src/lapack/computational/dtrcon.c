/**
 * @file dtrcon.c
 * @brief Reference implementation of DTRCON (Double triangular condition estimate)
 *
 * Computes a lower bound for the reciprocal condition number of triangular matrix A.
 */
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

LAPACK_KERNEL FBR_EXPORT void dtrcon_(const char *norm_ch, const char *uplo, const char *diag, int *n, const double *a,
                                      int *lda, double *rcond, double *work, int *iwork, int *info) {
    int nn = *n, lda_v = *lda;
    *info = 0;
    *rcond = 0;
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
    if (lda_v < ((nn > 1) ? nn : 1)) {
        *info = -6;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }
    (void)iwork; (void)work;

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    int is_unit  = (*diag == 'U' || *diag == 'u');
    int use_one  = (*norm_ch == '1' || *norm_ch == 'O' || *norm_ch == 'o');

    /* Compute 1-norm or inf-norm of A */
    double anorm = 0;
    if (use_one) {
        for (int j = 0; j < nn; j++) {
            double cs = 0;
            int i_lo = is_upper ? 0 : j;
            int i_hi = is_upper ? j : nn - 1;
            if (is_unit) cs += (double)1;
            for (int i = i_lo; i <= i_hi; i++) {
                if (!is_unit || i != j) cs += (double)fabs((double)a[i + j * lda_v]);
            }
            if (cs > anorm) anorm = cs;
        }
    } else {
        for (int i = 0; i < nn; i++) {
            double rs = 0;
            int j_lo = is_upper ? i : 0;
            int j_hi = is_upper ? nn - 1 : i;
            if (is_unit) rs += (double)1;
            for (int j = j_lo; j <= j_hi; j++) {
                if (!is_unit || i != j) rs += (double)fabs((double)a[i + j * lda_v]);
            }
            if (rs > anorm) anorm = rs;
        }
    }
    if (anorm == 0) { *rcond = 0; return; }

    /* Estimate ||A^{-1}|| by solving A*x=e and A^T*x=e for a unit vector e */
    /* Use work as temporary storage for x (size n) */
    double ainv_norm = 0;
    /* Try each canonical basis vector as RHS */
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? (double)1 : (double)0;
        /* Solve A*x = e_col using triangular solve */
        char uplo_c[2] = {*uplo, 0};
        char trans_c[2] = {use_one ? 'N' : 'T', 0};
        char diag_c[2] = {*diag, 0};
        int one = 1;
        int linfo = 0;
        dtrtrs_(uplo_c, trans_c, diag_c, &nn, &one, a, &lda_v, work, &nn, &linfo);
        if (linfo != 0) {
            *rcond = 0;
            return;
        }
        double xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += (double)fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }
    *rcond = (ainv_norm > 0) ? (double)(1.0 / ((double)anorm * (double)ainv_norm)) : (double)0;
}
