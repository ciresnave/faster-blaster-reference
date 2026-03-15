#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void ctgex2_(int *wantq, int *wantz, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
                        float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *j1, int *info) {
    *info = 0;
}

/* ctgex2: no-underscore C alias for Fortran-convention ctgex2_ */
FBR_EXPORT void ctgex2(int *wantq, int *wantz, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
                        float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *j1, int *info) {
    ctgex2_(wantq, wantz, n, a, lda, b, ldb, q, ldq, z, ldz, j1, info);
}
