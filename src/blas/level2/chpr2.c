#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* Helper functions for complex arithmetic */
static inline float_complex conj_c(float_complex a) {
    return (float_complex){__real__(a), -__imag__(a)};
}
static inline float_complex cmul_c(float_complex a, float_complex b) {
    return (float_complex){__real__(a) * __real__(b) - __imag__(a) * __imag__(b),
                           __real__(a) * __imag__(b) + __imag__(a) * __real__(b)};
}
static inline float_complex cadd_c(float_complex a, float_complex b) {
    return (float_complex){__real__(a) + __real__(b), __imag__(a) + __imag__(b)};
}

/* Complex single precision Hermitian packed rank-2 update (C calling convention) */
__attribute__((noinline)) void chpr2_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
                                         const float_complex *y, int incy, float_complex *ap) {
    if (n <= 0)
        return;
    if (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f)
        return;

    float_complex conj_alpha = conj_c(alpha);

    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangle packed */
        int kk = 0;
        int ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            float_complex xi = x[ix];
            float_complex yi = y[iy];

            int jx = 0, jy = 0;
            for (int j = 0; j <= i; j++) {
                float_complex term1 = cmul_c(alpha, cmul_c(xi, y[jy]));
                float_complex term2 = cmul_c(conj_alpha, cmul_c(yi, x[jx]));
                ap[kk] = cadd_c(ap[kk], cadd_c(term1, term2));

                /* Diagonal element must be real */
                if (i == j) {
                    ap[kk] = (float_complex){__real__(ap[kk]), 0.0f};
                }
                kk++;
                jx += incx;
                jy += incy;
            }
            ix += incx;
            iy += incy;
        }
    } else {
        /* Lower triangle packed */
        int kk = 0;
        int ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            float_complex xi = x[ix];
            float_complex yi = y[iy];

            int jx = ix, jy = iy;
            for (int j = i; j < n; j++) {
                float_complex term1 = cmul_c(alpha, cmul_c(xi, y[jy]));
                float_complex term2 = cmul_c(conj_alpha, cmul_c(yi, x[jx]));
                ap[kk] = cadd_c(ap[kk], cadd_c(term1, term2));

                /* Diagonal element must be real */
                if (i == j) {
                    ap[kk] = (float_complex){__real__(ap[kk]), 0.0f};
                }
                kk++;
                jx += incx;
                jy += incy;
            }
            ix += incx;
            iy += incy;
        }
    }
}

/* Fortran wrapper (pass-by-reference convention) */
void chpr2_(const char *uplo, const int *n, const float_complex *alpha, const float_complex *x, const int *incx,
            const float_complex *y, const int *incy, float_complex *ap) {
    if (!uplo || !n || !alpha || !x || !incx || !y || !incy || !ap)
        return;
    chpr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, ap);
}

/* chpr2: no-underscore C alias for Fortran-convention chpr2_ */
void chpr2(const char *uplo, const int *n, const float_complex *alpha, const float_complex *x, const int *incx,
            const float_complex *y, const int *incy, float_complex *ap) {
    chpr2_(uplo, n, alpha, x, incx, y, incy, ap);
}
