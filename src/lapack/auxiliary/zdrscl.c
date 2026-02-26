#include <blas_reference.h>
LAPACK_AUX void zdrscl_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc) {
}

/* zdrscl: no-underscore C alias for Fortran-convention zdrscl_ */
void zdrscl(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc) {
    zdrscl_(n, x, incx, y, incy, c, s, incc);
}
