#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* Helper functions for complex arithmetic */
static inline double_complex conj_z(double_complex a) {
    return (double_complex){__real__(a), -__imag__(a)};
}
static inline double_complex cmul_z(double_complex a, double_complex b) {
    return (double_complex){__real__(a) * __real__(b) - __imag__(a) * __imag__(b),
                            __real__(a) * __imag__(b) + __imag__(a) * __real__(b)};
}
static inline double_complex cadd_z(double_complex a, double_complex b) {
    return (double_complex){__real__(a) + __real__(b), __imag__(a) + __imag__(b)};
}

/* Complex double precision Hermitian packed rank-2 update (C calling convention) */
__attribute__((noinline)) void zhpr2_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
                                         const double_complex *y, int incy, double_complex *ap) {
    if (n <= 0)
        return;
    if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0)
        return;

    double_complex conj_alpha = conj_z(alpha);

    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangle packed */
        int kk = 0;
        int ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            double_complex xi = x[ix];
            double_complex yi = y[iy];

            int jx = 0, jy = 0;
            for (int j = 0; j <= i; j++) {
                double_complex term1 = cmul_z(alpha, cmul_z(xi, y[jy]));
                double_complex term2 = cmul_z(conj_alpha, cmul_z(yi, x[jx]));
                ap[kk] = cadd_z(ap[kk], cadd_z(term1, term2));

                /* Diagonal element must be real */
                if (i == j) {
                    ap[kk] = (double_complex){__real__(ap[kk]), 0.0};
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
            double_complex xi = x[ix];
            double_complex yi = y[iy];

            int jx = ix, jy = iy;
            for (int j = i; j < n; j++) {
                double_complex term1 = cmul_z(alpha, cmul_z(xi, y[jy]));
                double_complex term2 = cmul_z(conj_alpha, cmul_z(yi, x[jx]));
                ap[kk] = cadd_z(ap[kk], cadd_z(term1, term2));

                /* Diagonal element must be real */
                if (i == j) {
                    ap[kk] = (double_complex){__real__(ap[kk]), 0.0};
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
void zhpr2_(const char *uplo, const int *n, const double_complex *alpha, const double_complex *x, const int *incx,
            const double_complex *y, const int *incy, double_complex *ap) {
    if (!uplo || !n || !alpha || !x || !incx || !y || !incy || !ap)
        return;
    zhpr2_ref(*uplo, *n, *alpha, x, *incx, y, *incy, ap);
}

/* zhpr2: no-underscore C alias for Fortran-convention zhpr2_ */
void zhpr2(const char *uplo, const int *n, const double_complex *alpha, const double_complex *x, const int *incx,
            const double_complex *y, const int *incy, double_complex *ap) {
    zhpr2_(uplo, n, alpha, x, incx, y, incy, ap);
}
