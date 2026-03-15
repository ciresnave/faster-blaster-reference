#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlatdf_(int *ijob, int *n, double _Complex *z, int *ldz, double _Complex *rhs, double _Complex *rdsum,
                        double _Complex *rdscal, int *ipiv, int *jpiv) {
}

/* zlatdf: no-underscore C alias for Fortran-convention zlatdf_ */
FBR_EXPORT void zlatdf(int *ijob, int *n, double _Complex *z, int *ldz, double _Complex *rhs, double _Complex *rdsum,
                        double _Complex *rdscal, int *ipiv, int *jpiv) {
    zlatdf_(ijob, n, z, ldz, rhs, rdsum, rdscal, ipiv, jpiv);
}
