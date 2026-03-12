/* ZGTRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgtrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgtrfs: no-underscore C alias for Fortran-convention zgtrfs_ */
FBR_EXPORT void zgtrfs(int *info) {
    zgtrfs_(info);
}
