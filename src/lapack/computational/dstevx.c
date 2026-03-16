#include <blas_reference.h>
/* Tridiagonal subset */
FBR_EXPORT void dstevx_() { }

/* dstevx: no-underscore C alias for Fortran-convention dstevx_ */
FBR_EXPORT void dstevx() {
    dstevx_();
}
