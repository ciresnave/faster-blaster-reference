#include <blas_reference.h>
FBR_EXPORT int slasq6_(int *i0, int *n0, float *z, int *pp) {
    return 0;
}

/* slasq6: no-underscore C alias for Fortran-convention slasq6_ */
FBR_EXPORT int slasq6(int *i0, int *n0, float *z, int *pp) {
    return slasq6_(i0, n0, z, pp);
}
