#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* ZVEC_OP - Apply function to vector pairs (complex double) */

BLAS_L1_KERNEL
static inline void zvec_op_ref(int n, const double _Complex *x, int incx, const double _Complex *y, int incy, double _Complex *z, int incz,
                                double _Complex (*op)(double _Complex, double _Complex)) {
    if (incx == 1 && incy == 1 && incz == 1) {
        for (int i = 0; i < n; i++) {
            z[i] = op(x[i], y[i]);
        }
    } else {
        int ix = (incx > 0) ? 0 : (1 - n) * incx;
        int iy = (incy > 0) ? 0 : (1 - n) * incy;
        int iz = (incz > 0) ? 0 : (1 - n) * incz;
        for (int i = 0; i < n; i++) {
            z[iz] = op(x[ix], y[iy]);
            ix += incx;
            iy += incy;
            iz += incz;
        }
    }
}

/* CBLAS interface: cblas_zvec_op(N, X, INCX, Y, INCY, Z, INCZ, OP) */
FBR_EXPORT void cblas_zvec_op(int n, const double _Complex *x, int incx, const double _Complex *y, int incy, double _Complex *z, int incz,
                    double _Complex (*op)(double _Complex, double _Complex)) {
    zvec_op_ref(n, x, incx, y, incy, z, incz, op);
}

FBR_EXPORT void zvec_op_(const int *n, const double _Complex *x, const int *incx, const double _Complex *y,
                         const int *incy, double _Complex *z, const int *incz,
                         double _Complex (*op)(double _Complex, double _Complex)) {
    zvec_op_ref(*n, x, *incx, y, *incy, z, *incz, op);
}
