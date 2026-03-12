#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlaexc_(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    *info = 0;
}

/* zlaexc: no-underscore C alias for Fortran-convention zlaexc_ */
FBR_EXPORT void zlaexc(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    zlaexc_(n, x, y, z, info);
}
