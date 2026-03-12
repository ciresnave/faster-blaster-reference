/* CTGEVC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctgevc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctgevc: no-underscore C alias for Fortran-convention ctgevc_ */
FBR_EXPORT void ctgevc(int *info) {
    ctgevc_(info);
}
