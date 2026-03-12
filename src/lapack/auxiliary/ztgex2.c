#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void ztgex2_(int *wantq, int *wantz, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                        double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *j1, int *info) {
    *info = 0;
}

/* ztgex2: no-underscore C alias for Fortran-convention ztgex2_ */
FBR_EXPORT void ztgex2(int *wantq, int *wantz, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                        double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *j1, int *info) {
    ztgex2_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, j1, info);
}
