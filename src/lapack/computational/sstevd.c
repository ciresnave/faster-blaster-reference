#include <fbr_export.h>
/* Tridiagonal D&C */
FBR_EXPORT void sstevd_() { }

/* sstevd: no-underscore C alias for Fortran-convention sstevd_ */
FBR_EXPORT void sstevd() {
    sstevd_();
}
