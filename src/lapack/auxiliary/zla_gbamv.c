/*
 * ZLA_GBAMV - Extended precision band matrix-vector multiply (absolute values)
 * Complex double precision version.
 * Computes: y := alpha * |op(A)| * |x| + beta * |y|
 * where y is REAL (double), A and x are double complex.
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void zla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, double *alpha, double _Complex *ab, int *ldab,
                           double _Complex *x, int *incx, double *beta, double *y, int *incy) {
    int mm = *m, nn = *n, kll = *kl, kuu = *ku;
    int lda = *ldab;
    double al = *alpha, be = *beta;
    int ix = *incx, iy = *incy;
    int tr = *trans;

    if (mm <= 0 || nn <= 0)
        return;
    if (al == 0.0 && be == 1.0)
        return;

    if (be == 0.0) {
        int ky = (iy > 0) ? 0 : (1 - mm) * iy;
        for (int i = 0; i < mm; i++) {
            y[ky] = 0.0;
            ky += iy;
        }
    } else if (be != 1.0) {
        int ky = (iy > 0) ? 0 : (1 - mm) * iy;
        for (int i = 0; i < mm; i++) {
            y[ky] = be * fabs(y[ky]);
            ky += iy;
        }
    } else {
        int ky = (iy > 0) ? 0 : (1 - mm) * iy;
        for (int i = 0; i < mm; i++) {
            y[ky] = fabs(y[ky]);
            ky += iy;
        }
    }

    if (al == 0.0)
        return;

    if (tr == 0) {
        int jx = (ix > 0) ? 0 : (1 - nn) * ix;
        for (int j = 0; j < nn; j++) {
            double absx = cabs(x[jx]) * al;
            int istart = (j - kuu > 0) ? (j - kuu) : 0;
            int iend = (j + kll < mm) ? (j + kll) : (mm - 1);
            int ky = istart * iy;
            for (int i = istart; i <= iend; i++) {
                y[ky] += absx * cabs(ab[(kuu + i - j) + j * lda]);
                ky += iy;
            }
            jx += ix;
        }
    } else {
        int kx = (ix > 0) ? 0 : (1 - mm) * ix;
        for (int i = 0; i < mm; i++) {
            double absx = cabs(x[kx]) * al;
            int jstart = (i - kll > 0) ? (i - kll) : 0;
            int jend = (i + kuu < nn) ? (i + kuu) : (nn - 1);
            int ky = jstart * iy;
            for (int j = jstart; j <= jend; j++) {
                y[ky] += absx * cabs(ab[(kuu + i - j) + j * lda]);
                ky += iy;
            }
            kx += ix;
        }
    }
}

/* zla_gbamv: no-underscore C alias for Fortran-convention zla_gbamv_ */
FBR_EXPORT void zla_gbamv(int *trans, int *m, int *n, int *kl, int *ku, double *alpha, double _Complex *ab, int *ldab,
                           double _Complex *x, int *incx, double *beta, double *y, int *incy) {
    zla_gbamv_(trans, m, n, kl, ku, alpha, ab, ldab, x, incx, beta, y, incy);
}
