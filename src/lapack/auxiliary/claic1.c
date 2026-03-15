#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void claic1_(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    *info = 0;
}

/* claic1: no-underscore C alias for Fortran-convention claic1_ */
FBR_EXPORT void claic1(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    claic1_(n, x, y, z, info);
}
