#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* DVEC_OP - Apply function to vector pairs (double precision) */

BLAS_L1_KERNEL
static inline void dvec_op_ref(int n, const double *x, int incx, const double *y, int incy, double *z, int incz,
                                double (*op)(double, double)) {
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

/* CBLAS interface: cblas_dvec_op(N, X, INCX, Y, INCY, Z, INCZ, OP) */
FBR_EXPORT void cblas_dvec_op(int n, const double *x, int incx, const double *y, int incy, double *z, int incz,
                    double (*op)(double, double)) {
    dvec_op_ref(n, x, incx, y, incy, z, incz, op);
}

FBR_EXPORT void dvec_op_(const int *n, const double *x, const int *incx, const double *y, const int *incy, double *z,
                         const int *incz, double (*op)(double, double)) {
    dvec_op_ref(*n, x, *incx, y, *incy, z, *incz, op);
}
