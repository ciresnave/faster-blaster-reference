#include <fbr_export.h>
/* QR for tridiagonal */
FBR_EXPORT void ssteqr_() { }

/* ssteqr: no-underscore C alias for Fortran-convention ssteqr_ */
FBR_EXPORT void ssteqr() {
    ssteqr_();
}
