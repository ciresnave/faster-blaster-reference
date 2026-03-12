/* CSYCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void csycon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csycon: no-underscore C alias for Fortran-convention csycon_ */
FBR_EXPORT void csycon(int *info) {
    csycon_(info);
}
