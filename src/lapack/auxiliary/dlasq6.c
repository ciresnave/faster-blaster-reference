#include <blas_reference.h>
FBR_EXPORT int dlasq6_(int *i0, int *n0, double *z, int *pp) {
    return 0;
}

/* dlasq6: no-underscore C alias for Fortran-convention dlasq6_ */
FBR_EXPORT int dlasq6(int *i0, int *n0, double *z, int *pp) {
    return dlasq6_(i0, n0, z, pp);
}
