#include <blas_reference.h>
LAPACK_AUX void dlar2v_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc) {
}

/* dlar2v: no-underscore C alias for Fortran-convention dlar2v_ */
void dlar2v(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc) {
    dlar2v_(n, x, incx, y, incy, c, s, incc);
}
