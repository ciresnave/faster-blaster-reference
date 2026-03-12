/* CSYTRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void csytrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csytrd: no-underscore C alias for Fortran-convention csytrd_ */
FBR_EXPORT void csytrd(int *info) {
    csytrd_(info);
}
