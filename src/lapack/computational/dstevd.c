#include <blas_reference.h>
/* Tridiagonal D&C */
FBR_EXPORT void dstevd_() { }

/* dstevd: no-underscore C alias for Fortran-convention dstevd_ */
FBR_EXPORT void dstevd() {
    dstevd_();
}
