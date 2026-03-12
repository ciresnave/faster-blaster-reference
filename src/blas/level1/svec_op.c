#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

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

/* CBLAS interface: cblas_svec_op(N, X, INCX, Y, INCY, Z, INCZ, OP) */
FBR_EXPORT void cblas_svec_op(int n, const float *x, int incx, const float *y, int incy, float *z, int incz,
                    float (*op)(float, float)) {
    svec_op_ref(n, x, incx, y, incy, z, incz, op);
}

FBR_EXPORT void svec_op_(const int *n, const float *x, const int *incx, const float *y, const int *incy, float *z,
                         const int *incz, float (*op)(float, float)) {
    svec_op_ref(*n, x, *incx, y, *incy, z, *incz, op);
}
