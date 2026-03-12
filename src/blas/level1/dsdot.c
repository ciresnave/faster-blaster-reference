#include <fbr_export.h>
/* dsdot - Double precision dot with single inputs */

static inline double dsdot_ref(int n, const float *sx, int incx, const float *sy, int incy) {
    int i, ix, iy;
    double sum = 0.0;
    
    if (n <= 0) return 0.0;
    
    if (incx == 1 && incy == 1) {
        for (i = 0; i < n; i++) {
            sum += (double)sx[i] * (double)sy[i];
        }
    } else {
        ix = (incx > 0) ? 0 : (1 - n) * incx;
        iy = (incy > 0) ? 0 : (1 - n) * incy;
        for (i = 0; i < n; i++) {
            sum += (double)sx[ix] * (double)sy[iy];
            ix += incx;
            iy += incy;
        }
    }
    return sum;
}

/* Fortran wrapper: trailing underscore, pass-by-reference */
FBR_EXPORT double dsdot_(const int *n_ptr, const float *sx, const int *incx_ptr, const float *sy, const int *incy_ptr) {
    return dsdot_ref(*n_ptr, sx, *incx_ptr, sy, *incy_ptr);
}

/* CBLAS wrapper: modern pass-by-value convention */
FBR_EXPORT double cblas_dsdot(int n, const float *sx, int incx, const float *sy, int incy) {
    return dsdot_ref(n, sx, incx, sy, incy);
}

