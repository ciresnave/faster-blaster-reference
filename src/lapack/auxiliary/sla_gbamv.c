/*
 * SLA_GBAMV - Extended precision band matrix-vector multiply (absolute values)
 * Computes: y := alpha * |op(A)| * |x| + beta * |y|
 * where A is a general band matrix and |.| is componentwise absolute value.
 * Used internally by LAPACK for extended precision residual computation.
 */
#include <blas_reference.h>
#include <math.h>

extern float slamch_(char *cmach);
extern void xerbla_(char *srname, int *info);

enum {
    FB_ILATRANS_NO_TRANS = 111,
    FB_ILATRANS_TRANS = 112,
    FB_ILATRANS_CONJ_TRANS = 113,
};

static int fb_is_valid_trans(int trans_code) {
    return trans_code == FB_ILATRANS_NO_TRANS || trans_code == FB_ILATRANS_TRANS ||
           trans_code == FB_ILATRANS_CONJ_TRANS;
}

LAPACK_AUX FBR_EXPORT void sla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *ab, int *ldab,
                                      float *x, int *incx, float *beta, float *y, int *incy) {
    int info = 0;
    int lenx;
    int leny;
    int kx;
    int ky;
    int kd;
    int ke;
    int iy;
    float safe1;

    if (!fb_is_valid_trans(*trans)) {
        info = 1;
    } else if (*m < 0) {
        info = 2;
    } else if (*n < 0) {
        info = 3;
    } else if (*kl < 0 || *kl > *m - 1) {
        info = 4;
    } else if (*ku < 0 || *ku > *n - 1) {
        info = 5;
    } else if (*ldab < *kl + *ku + 1) {
        info = 6;
    } else if (*incx == 0) {
        info = 8;
    } else if (*incy == 0) {
        info = 11;
    }

    if (info != 0) {
        xerbla_("SLA_GBAMV ", &info);
        return;
    }

    if (*m == 0 || *n == 0 || (*alpha == 0.0F && *beta == 1.0F)) {
        return;
    }

    if (*trans == FB_ILATRANS_NO_TRANS) {
        lenx = *n;
        leny = *m;
    } else {
        lenx = *m;
        leny = *n;
    }

    kx = (*incx > 0) ? 0 : (1 - lenx) * *incx;
    ky = (*incy > 0) ? 0 : (1 - leny) * *incy;
    safe1 = (float)(*n + 1) * slamch_("Safe minimum");
    kd = *ku;
    ke = *kl;
    iy = ky;

    for (int i = 0; i < leny; ++i) {
        int symb_zero;

        if (*beta == 0.0F) {
            symb_zero = 1;
            y[iy] = 0.0F;
        } else if (y[iy] == 0.0F) {
            symb_zero = 1;
        } else {
            symb_zero = 0;
            y[iy] = *beta * fabsf(y[iy]);
        }

        if (*alpha != 0.0F) {
            int j_start = i - *kl;
            int j_end = i + *ku;
            int jx;

            if (j_start < 0) {
                j_start = 0;
            }
            if (j_end >= lenx) {
                j_end = lenx - 1;
            }

            jx = kx + (j_start * *incx);
            for (int j = j_start; j <= j_end; ++j) {
                float temp = (*trans == FB_ILATRANS_NO_TRANS) ? fabsf(ab[kd + i - j + (j * *ldab)])
                                                              : fabsf(ab[ke - i + j + (i * *ldab)]);

                symb_zero = symb_zero && (x[jx] == 0.0F || temp == 0.0F);
                y[iy] += *alpha * fabsf(x[jx]) * temp;
                jx += *incx;
            }
        }

        if (!symb_zero) {
            y[iy] += copysignf(safe1, y[iy]);
        }

        iy += *incy;
    }
}
