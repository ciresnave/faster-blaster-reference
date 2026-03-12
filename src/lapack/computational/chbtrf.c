/* CHBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void chbtrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chbtrf: no-underscore C alias for Fortran-convention chbtrf_ */
FBR_EXPORT void chbtrf(int *info) {
    chbtrf_(info);
}
