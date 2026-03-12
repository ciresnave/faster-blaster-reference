#include <blas_reference.h>
/* General banded extra */
FBR_EXPORT void cgbmvx_() { }

/* cgbmvx: no-underscore C alias for Fortran-convention cgbmvx_ */
FBR_EXPORT void cgbmvx() {
    cgbmvx_();
}
