#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void claexc_(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    *info = 0;
}

/* claexc: no-underscore C alias for Fortran-convention claexc_ */
FBR_EXPORT void claexc(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    claexc_(n, x, y, z, info);
}
