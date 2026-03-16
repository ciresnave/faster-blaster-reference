/* dgbmvx - Extended band matrix-vector multiply (double precision) */
#include <blas_reference.h>

FBR_EXPORT void dgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, double *alpha, double *ab, int *ldab, double *x,
                        int *incx, double *beta, double *y, int *incy) {
    int mm = *m, nn = *n, kll = *kl, kuu = *ku, ldabb = *ldab;
    int incxx = *incx, incyy = *incy;
    char tr = *trans;
    double a = *alpha, b = *beta;
    if (!ab || !x || !y)
        return;
    if (mm <= 0 || nn <= 0)
        return;

    int ny = (tr == 'N' || tr == 'n') ? mm : nn;
    int nx = (tr == 'N' || tr == 'n') ? nn : mm;
    (void)nx;

    /* Scale y by beta */
    for (int i = 0; i < ny; i++)
        y[i * incyy] *= b;

    if (tr == 'N' || tr == 'n') {
        for (int j = 0; j < nn; j++) {
            double xj = a * x[j * incxx];
            int i_start = (j - kuu > 0) ? j - kuu : 0;
            int i_end = (j + kll < mm - 1) ? j + kll : mm - 1;
            for (int i = i_start; i <= i_end; i++) {
                int k = kuu + i - j;
                y[i * incyy] += ab[k + j * ldabb] * xj;
            }
        }
    } else {
        for (int i = 0; i < mm; i++) {
            double xi = a * x[i * incxx];
            int j_start = (i - kll > 0) ? i - kll : 0;
            int j_end = (i + kuu < nn - 1) ? i + kuu : nn - 1;
            for (int j = j_start; j <= j_end; j++) {
                int k = kuu + i - j;
                y[j * incyy] += ab[k + j * ldabb] * xi;
            }
        }
    }
}
