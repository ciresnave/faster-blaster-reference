/* CGEHRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgehrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgehrd: no-underscore C alias for Fortran-convention cgehrd_ */
FBR_EXPORT void cgehrd(int *info) {
    cgehrd_(info);
}
