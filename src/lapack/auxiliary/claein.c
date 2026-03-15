#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void claein_(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    *info = 0;
}

/* claein: no-underscore C alias for Fortran-convention claein_ */
FBR_EXPORT void claein(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    claein_(n, x, y, z, info);
}
