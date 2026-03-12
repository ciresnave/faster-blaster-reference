/* CHPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void chptrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chptrf: no-underscore C alias for Fortran-convention chptrf_ */
FBR_EXPORT void chptrf(int *info) {
    chptrf_(info);
}
