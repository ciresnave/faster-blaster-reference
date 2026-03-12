/* DTGEXC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dtgexc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtgexc: no-underscore C alias for Fortran-convention dtgexc_ */
FBR_EXPORT void dtgexc(int *info) {
    dtgexc_(info);
}
