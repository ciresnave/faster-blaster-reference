#include <blas_reference.h>
LAPACK_AUX void dlarra_(int *n, double *d, double *e, double *e2, int *spltpnt, double *rtol1, double *rtol2) {
    *spltpnt = *n / 2 + 1;
}

