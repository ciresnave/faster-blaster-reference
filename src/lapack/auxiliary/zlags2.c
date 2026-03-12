#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlags2_(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    *info = 0;
}

/* zlags2: no-underscore C alias for Fortran-convention zlags2_ */
FBR_EXPORT void zlags2(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    zlags2_(n, x, y, z, info);
}
