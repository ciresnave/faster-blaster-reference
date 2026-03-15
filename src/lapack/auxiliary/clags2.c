#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clags2_(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    *info = 0;
}

/* clags2: no-underscore C alias for Fortran-convention clags2_ */
FBR_EXPORT void clags2(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    clags2_(n, x, y, z, info);
}
