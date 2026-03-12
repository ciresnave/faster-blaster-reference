/* CHPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void chpcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chpcon: no-underscore C alias for Fortran-convention chpcon_ */
FBR_EXPORT void chpcon(int *info) {
    chpcon_(info);
}
