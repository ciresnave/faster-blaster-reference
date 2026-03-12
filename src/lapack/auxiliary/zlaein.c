#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlaein_(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    *info = 0;
}

/* zlaein: no-underscore C alias for Fortran-convention zlaein_ */
FBR_EXPORT void zlaein(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    zlaein_(n, x, y, z, info);
}
