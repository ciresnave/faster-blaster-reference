/* CSPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void csptrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csptrf: no-underscore C alias for Fortran-convention csptrf_ */
FBR_EXPORT void csptrf(int *info) {
    csptrf_(info);
}
