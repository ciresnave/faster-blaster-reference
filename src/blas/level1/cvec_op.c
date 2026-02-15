#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* CVEC_OP - Apply function to vector pairs (complex single) */

BLAS_L1_KERNEL
static inline void cvec_op_ref(int n, const float _Complex *x, int incx, const float _Complex *y, int incy, float _Complex *z, int incz,
                                float _Complex (*op)(float _Complex, float _Complex)) {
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

/* Fortran interface: CVEC_OP_(N, X, INCX, Y, INCY, Z, INCZ, OP) */
void cvec_op_(const int *n_ptr, const float _Complex *x, const int *incx_ptr, const float _Complex *y, const int *incy_ptr, float _Complex *z, const int *incz_ptr,
               float _Complex (*op)(float _Complex, float _Complex)) {
    cvec_op_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr, z, *incz_ptr, op);
}

/* CBLAS interface: cblas_cvec_op(N, X, INCX, Y, INCY, Z, INCZ, OP) */
void cblas_cvec_op(int n, const float _Complex *x, int incx, const float _Complex *y, int incy, float _Complex *z, int incz,
                    float _Complex (*op)(float _Complex, float _Complex)) {
    cvec_op_ref(n, x, incx, y, incy, z, incz, op);
}
