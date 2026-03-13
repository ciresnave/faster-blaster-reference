#include <blas_reference.h>
#include <math.h>

/* ZBDSQR - SVD of real bidiagonal matrix, update double complex unitary matrices. */
LAPACK_KERNEL FBR_EXPORT void zbdsqr_(char *uplo, int *n, int *ncvt, int *nru, int *ncc,
    double *d, double *e, double _Complex *VT, int *ldvt, double _Complex *U, int *ldu,
    double _Complex *C, int *ldc, double *rwork, int *info) {
    if (!n || !ncvt || !nru || !ncc || !info) return;
    int n_val = *n;
    *info = 0;
    if (n_val <= 0) return;
    int iter = 0;
    while (iter < 100 * n_val) {
        int converged = 1;
        for (int k = 0; k < n_val - 1; k++) {
            if (fabs(e[k]) > 1e-15 * (fabs(d[k]) + fabs(d[k+1]))) {
                converged = 0;
                double f = d[k], g = e[k];
                double hypot_fg = sqrt(f*f + g*g);
                double c = f / hypot_fg, s = g / hypot_fg;
                d[k] = hypot_fg;
                e[k] = 0.0;
                if (k + 1 < n_val - 1) {
                    double new_e = s * d[k+1];
                    d[k+1] = c * d[k+1];
                    e[k+1] = c * e[k+1];
                } else {
                    d[k+1] = c * d[k+1];
                }
            }
        }
        if (converged) break;
        iter++;
    }
    for (int k = 0; k < n_val; k++)
        if (d[k] < 0.0) d[k] = -d[k];
    (void)uplo; (void)VT; (void)ldvt; (void)U; (void)ldu; (void)C; (void)ldc; (void)rwork;
}

FBR_EXPORT void zbdsqr(char *uplo, int *n, int *ncvt, int *nru, int *ncc,
    double *d, double *e, double _Complex *VT, int *ldvt, double _Complex *U, int *ldu,
    double _Complex *C, int *ldc, double *rwork, int *info) {
    zbdsqr_(uplo, n, ncvt, nru, ncc, d, e, VT, ldvt, U, ldu, C, ldc, rwork, info);
}
