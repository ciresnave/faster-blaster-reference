#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlaic1_(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    *info = 0;
}

/* zlaic1: no-underscore C alias for Fortran-convention zlaic1_ */
FBR_EXPORT void zlaic1(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    zlaic1_(n, x, y, z, info);
}
