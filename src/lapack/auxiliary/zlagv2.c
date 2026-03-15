#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlagv2_(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    *info = 0;
}

/* zlagv2: no-underscore C alias for Fortran-convention zlagv2_ */
FBR_EXPORT void zlagv2(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    zlagv2_(n, x, y, z, info);
}
