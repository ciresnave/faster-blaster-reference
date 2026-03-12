#include <fbr_export.h>
/* QR for tridiagonal */
FBR_EXPORT void dsteqr_() { }

/* dsteqr: no-underscore C alias for Fortran-convention dsteqr_ */
FBR_EXPORT void dsteqr() {
    dsteqr_();
}
