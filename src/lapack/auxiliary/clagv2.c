#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clagv2_(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    *info = 0;
}

/* clagv2: no-underscore C alias for Fortran-convention clagv2_ */
FBR_EXPORT void clagv2(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    clagv2_(n, x, y, z, info);
}
