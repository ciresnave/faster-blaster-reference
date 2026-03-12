/* CSYTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void csytrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csytrf: no-underscore C alias for Fortran-convention csytrf_ */
FBR_EXPORT void csytrf(int *info) {
    csytrf_(info);
}
