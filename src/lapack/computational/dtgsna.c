/* DTGSNA: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dtgsna_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtgsna: no-underscore C alias for Fortran-convention dtgsna_ */
FBR_EXPORT void dtgsna(int *info) {
    dtgsna_(info);
}
