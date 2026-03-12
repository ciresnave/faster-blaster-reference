/* DTGEVC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dtgevc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtgevc: no-underscore C alias for Fortran-convention dtgevc_ */
FBR_EXPORT void dtgevc(int *info) {
    dtgevc_(info);
}
