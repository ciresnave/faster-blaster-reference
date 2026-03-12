#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
FBR_EXPORT void zlacrt_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy) {
}

/* zlacrt: no-underscore C alias for Fortran-convention zlacrt_ */
FBR_EXPORT void zlacrt(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy) {
    zlacrt_(n, x, incx, y, incy);
}
