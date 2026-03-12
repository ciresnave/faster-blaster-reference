/* SPTEQR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void spteqr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* spteqr: no-underscore C alias for Fortran-convention spteqr_ */
FBR_EXPORT void spteqr(int *info) {
    spteqr_(info);
}
