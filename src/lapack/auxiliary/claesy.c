#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void claesy_(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    *info = 0;
}

/* claesy: no-underscore C alias for Fortran-convention claesy_ */
FBR_EXPORT void claesy(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    claesy_(n, x, y, z, info);
}
