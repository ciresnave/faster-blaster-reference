/*
 * SLA_GBAMV - Extended precision band matrix-vector multiply (absolute values)
 * Computes: y := alpha * |op(A)| * |x| + beta * |y|
 * where A is a general band matrix and |.| is componentwise absolute value.
 * Used internally by LAPACK for extended precision residual computation.
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void sla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *ab, int *ldab, float *x,
                           int *incx, float *beta, float *y, int *incy) {
    int mm = *m, nn = *n, kll = *kl, kuu = *ku;
    int lda = *ldab;
    float al = *alpha, be = *beta;
    int ix = *incx, iy = *incy;
    int tr = *trans;

    if (mm <= 0 || nn <= 0)
        return;
    if (al == 0.0f && be == 1.0f)
        return;

    /* Scale y by beta */
    if (be == 0.0f) {
        int ky = (iy > 0) ? 0 : (1 - mm) * iy;
        for (int i = 0; i < mm; i++) {
            y[ky] = 0.0f;
            ky += iy;
        }
    } else if (be != 1.0f) {
        int ky = (iy > 0) ? 0 : (1 - mm) * iy;
        for (int i = 0; i < mm; i++) {
            y[ky] = be * fabsf(y[ky]);
            ky += iy;
        }
    } else {
        int ky = (iy > 0) ? 0 : (1 - mm) * iy;
        for (int i = 0; i < mm; i++) {
            y[ky] = fabsf(y[ky]);
            ky += iy;
        }
    }

    if (al == 0.0f)
        return;

    if (tr == 0) {
        /* No transpose: y += al * |A| * |x| */
        int jx = (ix > 0) ? 0 : (1 - nn) * ix;
        for (int j = 0; j < nn; j++) {
            float absx = fabsf(x[jx]) * al;
            int istart = (j - kuu > 0) ? (j - kuu) : 0;
            int iend = (j + kll < mm) ? (j + kll) : (mm - 1);
            int ky = (iy > 0) ? istart * iy : (1 - istart - 1) * iy;
            for (int i = istart; i <= iend; i++) {
                /* Band storage: column j, row i stored at ab[(kuu+i-j) + j*lda] */
                float aij = fabsf(ab[(kuu + i - j) + j * lda]);
                y[ky] += absx * aij;
                ky += iy;
            }
            jx += ix;
        }
    } else {
        /* Transpose: y += al * |A^T| * |x| */
        int kx = (ix > 0) ? 0 : (1 - mm) * ix;
        for (int i = 0; i < mm; i++) {
            float absx = fabsf(x[kx]) * al;
            int jstart = (i - kll > 0) ? (i - kll) : 0;
            int jend = (i + kuu < nn) ? (i + kuu) : (nn - 1);
            int ky = (iy > 0) ? jstart * iy : (1 - jstart - 1) * iy;
            for (int j = jstart; j <= jend; j++) {
                float aij = fabsf(ab[(kuu + i - j) + j * lda]);
                y[ky] += absx * aij;
                ky += iy;
            }
            kx += ix;
        }
    }
}

/* sla_gbamv: no-underscore C alias for Fortran-convention sla_gbamv_ */
FBR_EXPORT void sla_gbamv(int *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *ab, int *ldab, float *x,
                           int *incx, float *beta, float *y, int *incy) {
    sla_gbamv_(trans, m, n, kl, ku, alpha, ab, ldab, x, incx, beta, y, incy);
}
