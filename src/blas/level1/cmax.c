#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* CBLAS interface: cblas_cmax(N, X, INCX) */
FBR_EXPORT float cblas_cmax(int n, const float _Complex *x, int incx);

/* CMAX - Maximum magnitude element (complex single) */

/* Fortran interface: CMAX_(N, X, INCX) */
FBR_EXPORT float cmax_(const int *n_ptr, const float _Complex *x, const int *incx_ptr) {
    return cblas_cmax(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_cmax(N, X, INCX) */
FBR_EXPORT float cblas_cmax(int n, const float _Complex *x, int incx) {
    if (n <= 0)
        return 0.0F;
    
    float max_mag = cabsf(x[0]);
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            float mag = cabsf(x[i]);
            if (mag > max_mag)
                max_mag = mag;
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            float mag = cabsf(x[ix]);
            if (mag > max_mag)
                max_mag = mag;
            ix += incx;
        }
    }
    return max_mag;
}

