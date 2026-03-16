#include <blas_reference.h>
/* General eigenvalues (expert) */
FBR_EXPORT void dgeevx_() { }

/* dgeevx: no-underscore C alias for Fortran-convention dgeevx_ */
FBR_EXPORT void dgeevx() {
    dgeevx_();
}
