#include <blas_reference.h>
/* Tridiagonal subset */
FBR_EXPORT void sstevx_() { }

/* sstevx: no-underscore C alias for Fortran-convention sstevx_ */
FBR_EXPORT void sstevx() {
    sstevx_();
}
