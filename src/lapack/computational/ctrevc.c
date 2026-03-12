/* CTREVC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctrevc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctrevc: no-underscore C alias for Fortran-convention ctrevc_ */
FBR_EXPORT void ctrevc(int *info) {
    ctrevc_(info);
}
