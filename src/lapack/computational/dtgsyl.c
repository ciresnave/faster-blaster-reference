/* DTGSYL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dtgsyl_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtgsyl: no-underscore C alias for Fortran-convention dtgsyl_ */
FBR_EXPORT void dtgsyl(int *info) {
    dtgsyl_(info);
}
