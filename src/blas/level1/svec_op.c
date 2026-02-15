#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* SVEC_OP - Apply function to vector pairs (single precision) */

BLAS_L1_KERNEL
static inline void svec_op_ref(int n, const float *x, int incx, const float *y, int incy, float *z, int incz,
                                float (*op)(float, float)) {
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

/* Fortran interface: SVEC_OP_(N, X, INCX, Y, INCY, Z, INCZ, OP) */
void svec_op_(const int *n_ptr, const float *x, const int *incx_ptr, const float *y, const int *incy_ptr, float *z, const int *incz_ptr,
               float (*op)(float, float)) {
    svec_op_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr, z, *incz_ptr, op);
}

/* CBLAS interface: cblas_svec_op(N, X, INCX, Y, INCY, Z, INCZ, OP) */
void cblas_svec_op(int n, const float *x, int incx, const float *y, int incy, float *z, int incz,
                    float (*op)(float, float)) {
    svec_op_ref(n, x, incx, y, incy, z, incz, op);
}
