#include <fbr_export.h>
/* sdsdot - Single precision dot with double accumulation */

static inline double sdsdot_ref(int n, float sb, const float *sx, int incx, const float *sy, int incy) {
    int i, ix, iy;
    double sum = (double)sb;
    
    if (n <= 0) return sum;
    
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
FBR_EXPORT double sdsdot_(const int *n_ptr, const float *sb_ptr, const float *sx, const int *incx_ptr, const float *sy, const int *incy_ptr) {
    return sdsdot_ref(*n_ptr, *sb_ptr, sx, *incx_ptr, sy, *incy_ptr);
}

/* CBLAS wrapper: modern pass-by-value convention */
FBR_EXPORT double cblas_sdsdot(int n, float sb, const float *sx, int incx, const float *sy, int incy) {
    return sdsdot_ref(n, sb, sx, incx, sy, incy);
}

