#include <blas_reference.h>
LAPACK_AUX void csrscl_(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc) {
}

/* csrscl: no-underscore C alias for Fortran-convention csrscl_ */
void csrscl(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc) {
    csrscl_(n, x, incx, y, incy, c, s, incc);
}
