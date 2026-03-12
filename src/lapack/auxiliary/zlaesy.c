#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlaesy_(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    *info = 0;
}

/* zlaesy: no-underscore C alias for Fortran-convention zlaesy_ */
FBR_EXPORT void zlaesy(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    zlaesy_(n, x, y, z, info);
}
