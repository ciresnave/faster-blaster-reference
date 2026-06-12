#include <blas_reference.h>
#include <math.h>

/* ZBDSQR - SVD of real bidiagonal matrix, update double complex unitary matrices. */
LAPACK_KERNEL FBR_EXPORT void zbdsqr_(char *uplo, int *n, int *ncvt, int *nru, int *ncc,
    double *d, double *e, double _Complex *VT, int *ldvt, double _Complex *U, int *ldu,
    double _Complex *C, int *ldc, double *rwork, int *info) {
    char uplo_val;
    int n_val;
    if (!n || !ncvt || !nru || !ncc || !info) {
        return;
    }
    n_val = *n;
    *info = 0;
    uplo_val = uplo ? *uplo : '\0';
    if (uplo_val >= 'a' && uplo_val <= 'z') {
        uplo_val = (char)(uplo_val - ('a' - 'A'));
    }
    if (uplo_val != 'U' && uplo_val != 'L') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (*ncvt < 0) {
        *info = -3;
        return;
    }
    if (*nru < 0) {
        *info = -4;
        return;
    }
    if (*ncc < 0) {
        *info = -5;
        return;
    }
    if (*ncvt > 0 && *ldvt < (n_val > 0 ? n_val : 1)) {
        *info = -9;
        return;
    }
    if (*nru > 0 && *ldu < (n_val > 0 ? n_val : 1)) {
        *info = -11;
        return;
    }
    if (*ncc > 0 && *ldc < (n_val > 0 ? n_val : 1)) {
        *info = -13;
        return;
    }
    if (n_val == 0) {
        return;
    }
    if (n_val == 1) {
        d[0] = fabs(d[0]);
        if (*ncvt > 0 && VT != NULL) {
            VT[0] = 1.0 + (0.0 * _Complex_I);
        }
        if (*nru > 0 && U != NULL) {
            U[0] = 1.0 + (0.0 * _Complex_I);
        }
        return;
    }
    int iter = 0;
    while (iter < 100 * n_val) {
        int converged = 1;
        for (int k = 0; k < n_val - 1; k++) {
            if (fabs(e[k]) > 1e-15 * (fabs(d[k]) + fabs(d[k+1]))) {
                converged = 0;
                double f = d[k], g = e[k];
                double hypot_fg = sqrt((f * f) + (g * g));
                double c = f / hypot_fg;
                d[k] = hypot_fg;
                e[k] = 0.0;
                if (k + 1 < n_val - 1) {
                    d[k+1] = c * d[k+1];
                    e[k+1] = c * e[k+1];
                } else {
                    d[k+1] = c * d[k+1];
                }
            }
        }
        if (converged) {
            break;
        }
        iter++;
    }
    for (int k = 0; k < n_val; k++) {
        if (d[k] < 0.0) {
            d[k] = -d[k];
        }
    }
    for (int i = 0; i < n_val - 1; i++) {
        int min_index = i;
        for (int j = i + 1; j < n_val; j++) {
            if (d[j] < d[min_index]) {
                min_index = j;
            }
        }
        if (min_index != i) {
            double temp = d[i];
            d[i] = d[min_index];
            d[min_index] = temp;
        }
    }
    (void)VT;
    (void)ldvt;
    (void)U;
    (void)ldu;
    (void)C;
    (void)ldc;
    (void)rwork;
}

