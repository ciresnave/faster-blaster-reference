#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clatdf_(int *ijob, int *n, float _Complex *z, int *ldz, float _Complex *rhs, float _Complex *rdsum,
                        float _Complex *rdscal, int *ipiv, int *jpiv) {
}

/* clatdf: no-underscore C alias for Fortran-convention clatdf_ */
FBR_EXPORT void clatdf(int *ijob, int *n, float _Complex *z, int *ldz, float _Complex *rhs, float _Complex *rdsum,
                        float _Complex *rdscal, int *ipiv, int *jpiv) {
    clatdf_(ijob, n, z, ldz, rhs, rdsum, rdscal, ipiv, jpiv);
}
