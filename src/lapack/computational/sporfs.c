/* SPORFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sporfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sporfs: no-underscore C alias for Fortran-convention sporfs_ */
FBR_EXPORT void sporfs(int *info) {
    sporfs_(info);
}
