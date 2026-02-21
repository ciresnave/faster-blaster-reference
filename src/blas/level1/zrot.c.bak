#include "blas_complex.h"
/* zrot - Apply plane rotation (complex double) */ #include                    \
    "blas_complex.h" void                                                      \
    zrot_(int *n, double_complex *zx, int *incx, double_complex *zy,           \
          int *incy, double *c, double_complex *s){                            \
        int i, ix, iy; double_complex temp; if (*n <= 0) return;               \
        if (*incx == 1 && *incy == 1){for (i = 0; i < *n; i++){                \
            temp = (*c) * zx[i] + (*s) * zy[i];                                \
            zy[i] = (*c) * zy[i] - conj(*s) * zx[i]; zx[i] = temp;}} else {    \
            ix = (*incx > 0) ? 0 : (1 - *n) * (*incx);                         \
            iy = (*incy > 0) ? 0 : (1 - *n) * (*incy);                         \
            for (i = 0; i < *n;                                                \
                 i++){temp = (*c) * zx[ix] + (*s) * zy[iy];                    \
                      zy[iy] = (*c) * zy[iy] - conj(*s) * zx[ix];              \
                      zx[ix] = temp; ix += *incx; iy += *incy;}}}

