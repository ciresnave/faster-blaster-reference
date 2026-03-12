/* ZPTTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zpttrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpttrf: no-underscore C alias for Fortran-convention zpttrf_ */
FBR_EXPORT void zpttrf(int *info) {
    zpttrf_(info);
}
