#include <blas_reference.h>
LAPACK_AUX void slar2v_(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc) {
}

/* slar2v: no-underscore C alias for Fortran-convention slar2v_ */
void slar2v(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc) {
    slar2v_(n, x, incx, y, incy, c, s, incc);
}
