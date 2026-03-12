/* DTREVC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dtrevc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtrevc: no-underscore C alias for Fortran-convention dtrevc_ */
FBR_EXPORT void dtrevc(int *info) {
    dtrevc_(info);
}
