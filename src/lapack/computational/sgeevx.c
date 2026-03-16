#include <blas_reference.h>
/* General eigenvalues (expert) */
FBR_EXPORT void sgeevx_() { }

/* sgeevx: no-underscore C alias for Fortran-convention sgeevx_ */
FBR_EXPORT void sgeevx() {
    sgeevx_();
}
